/*! \file Project.cpp
*   \brief Read a project YAML file into an attribute model.
*/

#include "femem/project/Project.hpp"

#include <yaml-cpp/yaml.h>

#include <cmath>
#include <filesystem>
#include <stdexcept>

namespace femem::project
{

namespace
{

/*****************************************************************************/

[[noreturn]] void Invalid(const std::string &message)
{
	throw std::runtime_error(message);
}

/*****************************************************************************/

YAML::Node Need(const YAML::Node &node, const std::string &key)
{
	if (!node[key])
	{
		Invalid("project is missing '" + key + "'");
	}
	return node[key];
}

/*****************************************************************************/

model::BoundaryKind KindOf(const std::string &name)
{
	if (name == "pec") return model::BoundaryKind::pec;
	if (name == "pmc") return model::BoundaryKind::pmc;
	if (name == "port") return model::BoundaryKind::port;
	if (name == "impedance") return model::BoundaryKind::impedance;
	if (name == "open") return model::BoundaryKind::open_boundary;
	Invalid("unknown boundary kind '" + name + "'");
}

/*****************************************************************************/

model::Polyline PolylineOf(const YAML::Node &node, const std::string &what)
{
	if (!node.IsSequence() || node.size() < 2)
	{
		Invalid(what + " needs at least two points");
	}
	model::Polyline line;
	for (const auto &point : node)
	{
		if (!point.IsSequence() || point.size() < 2)
		{
			Invalid(what + " points are [x, y] or [x, y, z]");
		}
		std::array<double, 3> coordinates{
			point[0].as<double>(),
			point[1].as<double>(),
			point.size() > 2 ? point[2].as<double>() : 0.0};
		line.points.push_back(coordinates);
	}
	return line;
}

/*****************************************************************************/

void ReadScattering(const YAML::Node &node, ScatteringCheck &check)
{
	auto take = [&](const char *key, bool &set, double &value)
	{
		if (node[key])
		{
			set = true;
			value = node[key].as<double>();
		}
	};
	take("s11_max", check.s11_max_set, check.s11_max);
	take("s22_max", check.s22_max_set, check.s22_max);
	take("s21_min", check.s21_min_set, check.s21_min);
	take("s21_max", check.s21_max_set, check.s21_max);
	take("s12_min", check.s12_min_set, check.s12_min);
	take("s12_max", check.s12_max_set, check.s12_max);
	take("power_abs_tol", check.power_abs_tol_set, check.power_abs_tol);
	take("row_power_abs_tol", check.row_power_abs_tol_set, check.row_power_abs_tol);
	take("reciprocity_tol", check.reciprocity_tol_set, check.reciprocity_tol);
	take("power_max", check.power_max_set, check.power_max);
	take("phase_tol", check.phase_tol_set, check.phase_tol);
	take("phase_tol_separated", check.phase_tol_separated_set,
		check.phase_tol_separated);
	if (node["sheet_separation"])
	{
		check.sheet_separation = node["sheet_separation"].as<double>();
	}
	if (node["above_hz"])
	{
		check.above_hz = node["above_hz"].as<double>();
	}
	if (node["below_cutoff"])
	{
		const auto &below = node["below_cutoff"];
		take("s21_decay_tol", check.below_s21_decay_tol_set,
			check.below_s21_decay_tol);
		// The keys live under below_cutoff, so read that node directly.
		if (below["s21_decay_tol"])
		{
			check.below_s21_decay_tol_set = true;
			check.below_s21_decay_tol = below["s21_decay_tol"].as<double>();
		}
		if (below["s11_max"])
		{
			check.below_s11_max_set = true;
			check.below_s11_max = below["s11_max"].as<double>();
		}
	}
}

/*****************************************************************************/

} // namespace

/*****************************************************************************/

Project::Project(const std::string &path)
{
	YAML::Node root;
	try
	{
		root = YAML::LoadFile(path);
	}
	catch (const YAML::Exception &error)
	{
		Invalid(std::string("cannot read project: ") + error.what());
	}
	if (!root.IsMap())
	{
		Invalid("project file must be a mapping");
	}

	directory = std::filesystem::path(path).parent_path().string();
	name = Need(root, "name").as<std::string>();
	order = Need(root, "order").as<int>();
	if (order < 1)
	{
		Invalid("order must be at least 1");
	}
	if (root["volume_order"])
	{
		volume_order = root["volume_order"].as<int>();
		if (volume_order < 1)
		{
			Invalid("volume_order must be at least 1");
		}
	}

	const auto mesh_name = Need(root, "mesh").as<std::string>();
	const auto mesh_path = (std::filesystem::path(directory) / mesh_name).string();
	if (!std::filesystem::exists(mesh_path))
	{
		Invalid("mesh file does not exist: " + mesh_path);
	}
	mesh = std::make_unique<mfem::Mesh>(mesh_path.c_str(), 1, 1, true);
	model = std::make_unique<model::AttributeModel>(*mesh);

	for (const auto &entry : Need(root, "materials"))
	{
		model->SetMaterial(
			Need(entry, "attribute").as<int>(),
			Need(entry, "name").as<std::string>(),
			Need(entry, "epsilon_r").as<double>(),
			entry["mu_r"] ? entry["mu_r"].as<double>() : 1.0,
			entry["tan_delta"] ? entry["tan_delta"].as<double>() : 0.0);
	}
	for (const auto &entry : Need(root, "boundaries"))
	{
		model->SetBoundary(
			Need(entry, "attribute").as<int>(),
			Need(entry, "name").as<std::string>(),
			KindOf(Need(entry, "kind").as<std::string>()));
	}
	if (root["conductors"])
	{
		for (const auto &entry : root["conductors"])
		{
			model::Conductor conductor;
			conductor.name = Need(entry, "name").as<std::string>();
			conductor.reference = entry["reference"]
				? entry["reference"].as<std::string>() : std::string{};
			for (const auto &attribute : Need(entry, "boundary_attributes"))
			{
				conductor.boundary_attributes.push_back(attribute.as<int>());
			}
			model->AddConductor(std::move(conductor));
		}
	}
	if (root["terminals"])
	{
		for (const auto &entry : root["terminals"])
		{
			model::Terminal terminal;
			terminal.name = Need(entry, "name").as<std::string>();
			terminal.conductor = Need(entry, "conductor").as<std::string>();
			if (entry["voltage_path"])
			{
				terminal.voltage_path = PolylineOf(
					entry["voltage_path"], terminal.name + " voltage_path");
			}
			if (entry["current_loop"])
			{
				terminal.current_loop = PolylineOf(
					entry["current_loop"], terminal.name + " current_loop");
			}
			model->AddTerminal(std::move(terminal));
		}
	}
	if (root["paths"])
	{
		for (const auto &entry : root["paths"])
		{
			model::IntegrationPath path_value;
			path_value.name = Need(entry, "name").as<std::string>();
			path_value.path = PolylineOf(Need(entry, "points"), path_value.name);
			model->AddPath(std::move(path_value));
		}
	}
	for (const auto &entry : Need(root, "ports"))
	{
		model::PortFace face;
		face.name = Need(entry, "name").as<std::string>();
		face.boundary_attribute = Need(entry, "boundary_attribute").as<int>();
		face.length_to_reference_m = entry["length_to_reference_m"]
			? entry["length_to_reference_m"].as<double>() : 0.0;
		model->AddPort(std::move(face));
	}

	const auto frequency = Need(root, "frequency");
	if (frequency["hz"])
	{
		frequencies.push_back({frequency["hz"].as<double>()});
	}
	else if (frequency["list_hz"])
	{
		for (const auto &value : frequency["list_hz"])
		{
			frequencies.push_back({value.as<double>()});
		}
	}
	else if (frequency["start_hz"])
	{
		const double start = frequency["start_hz"].as<double>();
		const double stop = Need(frequency, "stop_hz").as<double>();
		const double step = Need(frequency, "step_hz").as<double>();
		if (!(step > 0.0))
		{
			Invalid("frequency step must be positive");
		}
		for (double value = start; value <= stop + 1.0e-6; value += step)
		{
			frequencies.push_back({value});
		}
	}
	else
	{
		Invalid("frequency needs hz, list_hz, or start_hz/stop_hz/step_hz");
	}
	if (frequencies.empty())
	{
		Invalid("frequency list is empty");
	}
	if (root["fullwave_hz"])
	{
		for (const auto &value : root["fullwave_hz"])
		{
			fullwave_hz.push_back(value.as<double>());
		}
	}

	if (root["solver"])
	{
		const auto &node = root["solver"];
		if (node["formulation"]) solver.formulation = node["formulation"].as<std::string>();
		if (node["modes"]) solver.modes = node["modes"].as<int>();
		if (node["buffer"]) solver.buffer = node["buffer"].as<int>();
		if (node["target"]) solver.target = node["target"].as<double>();
		if (node["beta_guess"]) solver.beta_guess = node["beta_guess"].as<double>();
		if (node["normalization"])
		{
			solver.normalization = node["normalization"].as<std::string>();
		}
		if (node["legacy_scale"]) solver.legacy_scale = node["legacy_scale"].as<bool>();
		if (solver.formulation != "cutoff" && solver.formulation != "mixed")
		{
			Invalid("solver.formulation must be cutoff or mixed");
		}
	}

	if (root["checks"])
	{
		const auto &checks = root["checks"];
		if (checks["scattering"])
		{
			ReadScattering(checks["scattering"], scattering);
		}
		if (checks["ports"])
		{
			for (const auto &entry : checks["ports"])
			{
				PortCheck check;
				if (entry["port"]) check.port = entry["port"].as<std::string>();
				if (entry["mode"]) check.mode = entry["mode"].as<int>();
				if (entry["kc2"])
				{
					check.kc2_set = true;
					check.kc2 = entry["kc2"].as<double>();
					check.kc2_rel_tol = entry["kc2_rel_tol"].as<double>();
				}
				if (entry["rectangular"])
				{
					check.rectangular_set = true;
					check.width = Need(entry["rectangular"], "a").as<double>();
					check.height = Need(entry["rectangular"], "b").as<double>();
					check.rectangular_count = entry["rectangular"]["count"]
						? entry["rectangular"]["count"].as<int>() : 5;
					if (entry["rectangular"]["kc2_rel_tol"])
					{
						check.rectangular_kc2_rel_tol =
							entry["rectangular"]["kc2_rel_tol"].as<double>();
					}
					if (entry["rectangular"]["zpv_rel_tol"])
					{
						check.zpv_rel_tol_set = true;
						check.zpv_rel_tol = entry["rectangular"]["zpv_rel_tol"].as<double>();
						if (entry["rectangular"]["zpv_im_abs_tol"])
						{
							check.zpv_im_abs_tol =
								entry["rectangular"]["zpv_im_abs_tol"].as<double>();
						}
					}
				}
				if (entry["eps_eff"])
				{
					check.eps_eff_set = true;
					check.eps_eff = entry["eps_eff"].as<double>();
					check.eps_eff_rel_tol = entry["eps_eff_rel_tol"].as<double>();
				}
				if (entry["zpi"])
				{
					check.zpi_set = true;
					check.zpi = entry["zpi"].as<double>();
					check.zpi_rel_tol = entry["zpi_rel_tol"].as<double>();
					check.zpi_im_rel_tol = entry["zpi_im_rel_tol"]
						? entry["zpi_im_rel_tol"].as<double>() : check.zpi_rel_tol;
				}
				if (entry["coax"])
				{
					check.tem_coax_set = true;
					check.inner_radius = Need(entry["coax"], "inner_radius").as<double>();
					check.outer_radius = Need(entry["coax"], "outer_radius").as<double>();
					check.z_rel_tol = Need(entry["coax"], "z_rel_tol").as<double>();
					check.beta_rel_tol = entry["coax"]["beta_rel_tol"]
						? entry["coax"]["beta_rel_tol"].as<double>() : 1.0e-3;
				}
				if (entry["alpha_over_beta_max"])
				{
					check.alpha_over_beta_set = true;
					check.alpha_over_beta_max = entry["alpha_over_beta_max"].as<double>();
				}
				if (entry["alpha_abs_max"])
				{
					check.alpha_abs_set = true;
					check.alpha_abs_max = entry["alpha_abs_max"].as<double>();
				}
				if (entry["field_ratio"])
				{
					check.field_ratio_set = true;
					check.field_ratio = entry["field_ratio"].as<double>();
					check.field_ratio_tol = entry["field_ratio_tol"].as<double>();
					const auto &a = Need(entry, "field_a");
					const auto &b = Need(entry, "field_b");
					check.field_a = {a[0].as<double>(), a[1].as<double>(), a[2].as<double>()};
					check.field_b = {b[0].as<double>(), b[1].as<double>(), b[2].as<double>()};
				}
				if (entry["require_materials"])
				{
					for (const auto &attribute : entry["require_materials"])
					{
						check.required_materials.push_back(attribute.as<int>());
					}
				}
				port_checks.push_back(check);
			}
		}
		if (checks["tm11"])
		{
			const auto &node = checks["tm11"];
			tm11.set = true;
			tm11.width = Need(node, "a").as<double>();
			tm11.height = Need(node, "b").as<double>();
			if (node["residual_tol"]) tm11.residual_tol = node["residual_tol"].as<double>();
			if (node["beta_rel_tol"]) tm11.beta_rel_tol = node["beta_rel_tol"].as<double>();
			if (node["kc2_rel_tol"]) tm11.kc2_rel_tol = node["kc2_rel_tol"].as<double>();
			if (node["samples"]) tm11.samples = node["samples"].as<int>();
		}
		if (checks["frequencies"])
		{
			for (const auto &entry : checks["frequencies"])
			{
				FrequencyCheck check;
				check.hz = Need(entry, "hz").as<double>();
				if (entry["beta_over_k0"])
				{
					check.beta_over_k0_set = true;
					check.beta_over_k0 = entry["beta_over_k0"].as<double>();
					check.beta_over_k0_tol = entry["beta_over_k0_tol"].as<double>();
				}
				if (entry["s21_deg"])
				{
					check.s21_deg_set = true;
					check.s21_deg = entry["s21_deg"].as<double>();
					check.s21_deg_tol = entry["s21_deg_tol"].as<double>();
				}
				if (entry["s11_max"])
				{
					check.s11_max_set = true;
					check.s11_max = entry["s11_max"].as<double>();
				}
				if (entry["s21_abs_tol"])
				{
					check.s21_abs_tol_set = true;
					check.s21_abs_tol = entry["s21_abs_tol"].as<double>();
				}
				if (entry["beta_guess"])
				{
					check.beta_guess = entry["beta_guess"].as<double>();
				}
				frequency_checks.push_back(check);
			}
		}
	}

	try
	{
		model->Validate();
	}
	catch (const std::exception &error)
	{
		Invalid(std::string("project markup: ") + error.what());
	}
}

/*****************************************************************************/

const std::string &Project::Name() const { return name; }
const std::string &Project::Directory() const { return directory; }
const mfem::Mesh &Project::Mesh() const { return *mesh; }
model::AttributeModel &Project::Model() { return *model; }
int Project::Order() const { return order; }
int Project::VolumeOrder() const { return volume_order > 0 ? volume_order : order; }
const std::vector<model::Frequency> &Project::Frequencies() const { return frequencies; }
const std::vector<double> &Project::FullwaveHz() const { return fullwave_hz; }
const SolverOptions &Project::Solver() const { return solver; }
const ScatteringCheck &Project::Scattering() const { return scattering; }
const std::vector<PortCheck> &Project::PortChecks() const { return port_checks; }
const std::vector<FrequencyCheck> &Project::FrequencyChecks() const
{
	return frequency_checks;
}
const Tm11Check &Project::Tm11() const { return tm11; }

/*****************************************************************************/

} // namespace femem::project
