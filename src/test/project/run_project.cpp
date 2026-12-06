/*! \file run_project.cpp
*   \brief Load one project, solve its ports, drive the volume, check references.
*/

#include "femem/constants/Constants.hpp"
#include "femem/discretization/Discretization.hpp"
#include "femem/formulation/impl/PortCutoffFormulation.hpp"
#include "femem/formulation/impl/PortMixedFormulation.hpp"
#include "femem/post/impl/FieldRecovery.hpp"
#include "femem/post/impl/Impedance.hpp"
#include "femem/post/impl/ModeFilter.hpp"
#include "femem/post/impl/ModeTracker.hpp"
#include "femem/post/impl/Normalization.hpp"
#include "femem/project/Project.hpp"
#include "femem/result/Gamma.hpp"
#include "femem/solver/impl/FullwaveSolver.hpp"
#include "femem/solver/impl/PortSolver.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <vector>

using femem::project::FrequencyCheck;
using femem::project::PortCheck;
using femem::project::Project;
using femem::project::ScatteringCheck;

namespace
{

int failures = 0;

void Fail(const std::string &message)
{
	std::cerr << "FAIL " << message << "\n";
	++failures;
}

double MeshLength(const mfem::Mesh &mesh, double &z_min)
{
	z_min = 1.0e300;
	double z_max = -1.0e300;
	for (int vertex = 0; vertex < mesh.GetNV(); ++vertex)
	{
		const double z = mesh.GetVertex(vertex)[2];
		z_min = std::min(z_min, z);
		z_max = std::max(z_max, z);
	}
	return z_max - z_min;
}

bool OnPlane(const femem::model::Polyline &line, double plane)
{
	if (line.points.size() < 2)
	{
		return false;
	}
	for (const auto &point : line.points)
	{
		if (std::abs(point[2] - plane) > 1.0e-8)
		{
			return false;
		}
	}
	return true;
}

double PlaneOf(const mfem::ParMesh &mesh)
{
	double z = 0.0;
	for (int vertex = 0; vertex < mesh.GetNV(); ++vertex)
	{
		z += mesh.GetVertex(vertex)[2];
	}
	return z / std::max(mesh.GetNV(), 1);
}

struct PortSlot
{
	std::unique_ptr<mfem::ParSubMesh> submesh;
	std::unique_ptr<femem::discretization::Discretization> space;
	std::unique_ptr<femem::model::AttributeModel> model;
	std::unique_ptr<femem::formulation::Formulation> form;
	std::unique_ptr<femem::solver::PortSolver> solver;
	int attribute = 0;
	std::string name;
};

std::vector<std::unique_ptr<femem::post::PostProcessor>> Chain
(
	const femem::model::Model &model,
	femem::discretization::Discretization &space,
	const femem::project::SolverOptions &options
)
{
	using femem::result::NormalizationKind;
	const auto kind = options.normalization == "power"
		? NormalizationKind::power : NormalizationKind::field_l2;
	std::vector<std::unique_ptr<femem::post::PostProcessor>> steps;
	steps.push_back(std::make_unique<femem::post::FieldRecovery>(
		model, space, options.legacy_scale));
	steps.push_back(std::make_unique<femem::post::ModeFilter>(model));
	steps.push_back(std::make_unique<femem::post::ModeTracker>());
	steps.push_back(std::make_unique<femem::post::Normalization>(model, kind));
	steps.push_back(std::make_unique<femem::post::Impedance>(model));
	return steps;
}

PortSlot MakePort(Project &project, mfem::ParMesh &volume, int attribute, const std::string &name)
{
	PortSlot slot;
	slot.attribute = attribute;
	slot.name = name;
	mfem::Array<int> marker(1);
	marker[0] = attribute;
	slot.submesh = std::make_unique<mfem::ParSubMesh>(
		mfem::ParSubMesh::CreateFromBoundary(volume, marker));
	// Boundary submeshes inherit the port's boundary attribute. The port
	// eigenproblem needs the adjacent volume material on each face.
	const auto &parent_boundaries = slot.submesh->GetParentElementIDMap();
	for (int element = 0; element < slot.submesh->GetNE(); ++element)
	{
		int volume_element = 0;
		int info = 0;
		volume.GetBdrElementAdjacentElement(
			parent_boundaries[element], volume_element, info);
		slot.submesh->SetAttribute(
			element, volume.GetAttribute(volume_element));
	}
	// MFEM labels an unmatched outline edge with max(boundary attribute)+1.
	// Copy the wall attribute from the parent edge instead.
	std::map<int, int> wall_of_edge;
	for (int boundary = 0; boundary < volume.GetNBE(); ++boundary)
	{
		if (volume.GetBdrAttribute(boundary) == attribute)
		{
			continue;
		}
		mfem::Array<int> edges;
		mfem::Array<int> orientations;
		volume.GetBdrElementEdges(boundary, edges, orientations);
		for (int edge = 0; edge < edges.Size(); ++edge)
		{
			wall_of_edge[edges[edge]] = volume.GetBdrAttribute(boundary);
		}
	}
	const auto &parent_edges = slot.submesh->GetParentEdgeIDMap();
	for (int boundary = 0; boundary < slot.submesh->GetNBE(); ++boundary)
	{
		const int local_edge = slot.submesh->GetBdrElementFaceIndex(boundary);
		const auto found = wall_of_edge.find(parent_edges[local_edge]);
		if (found == wall_of_edge.end())
		{
			throw std::runtime_error(
				"port " + name + " outline edge has no wall attribute");
		}
		slot.submesh->SetBdrAttribute(boundary, found->second);
	}
	slot.submesh->SetAttributes();
	const double plane = PlaneOf(*slot.submesh);
	slot.model = std::make_unique<femem::model::AttributeModel>(*slot.submesh);
	std::set<int> materials;
	for (int element = 0; element < slot.submesh->GetNE(); ++element)
	{
		materials.insert(slot.submesh->GetAttribute(element));
	}
	for (const auto &check : project.PortChecks())
	{
		if (check.port != name)
		{
			continue;
		}
		for (int required : check.required_materials)
		{
			if (!materials.count(required))
			{
				throw std::runtime_error(
					"port " + name + " is missing material attribute " +
					std::to_string(required));
			}
		}
	}
	for (int material : materials)
	{
		const auto &law = project.Model().Material(material);
		const auto epsilon = law.EpsilonRelative(0.0);
		const auto mu = law.MuRelative(0.0);
		slot.model->SetMaterial(
			material, std::string(law.Name()) + "_port_" + name,
			epsilon.real(), mu.real(),
			epsilon.real() == 0.0 ? 0.0 : -epsilon.imag() / epsilon.real());
	}
	std::set<int> boundaries;
	for (int element = 0; element < slot.submesh->GetNBE(); ++element)
	{
		boundaries.insert(slot.submesh->GetBdrAttribute(element));
	}
	for (int boundary : boundaries)
	{
		const auto kind = project.Model().Boundary(boundary);
		if (kind != femem::model::BoundaryKind::pec &&
			kind != femem::model::BoundaryKind::pmc)
		{
			throw std::runtime_error(
				"port outline attribute " + std::to_string(boundary) +
				" is not pec or pmc");
		}
		slot.model->SetBoundary(
			boundary,
			project.Model().BoundaryName(boundary) + "_" + name,
			kind);
	}
	for (const auto &conductor : project.Model().Conductors())
	{
		femem::model::Conductor copy;
		copy.name = conductor.name;
		copy.reference = conductor.reference;
		for (int boundary : conductor.boundary_attributes)
		{
			if (boundaries.count(boundary))
			{
				copy.boundary_attributes.push_back(boundary);
			}
		}
		if (!copy.boundary_attributes.empty())
		{
			slot.model->AddConductor(std::move(copy));
		}
	}
	for (const auto &terminal : project.Model().Terminals())
	{
		if (!OnPlane(terminal.current_loop, plane) &&
			!OnPlane(terminal.voltage_path, plane))
		{
			continue;
		}
		auto copy = terminal;
		if (!OnPlane(copy.current_loop, plane)) copy.current_loop.points.clear();
		if (!OnPlane(copy.voltage_path, plane)) copy.voltage_path.points.clear();
		slot.model->AddTerminal(std::move(copy));
	}
	for (const auto &path : project.Model().Paths())
	{
		if (OnPlane(path.path, plane))
		{
			slot.model->AddPath(path);
		}
	}
	slot.model->Validate();

	const auto kind = project.Solver().formulation == "cutoff"
		? femem::discretization::SpaceKind::nedelec
		: femem::discretization::SpaceKind::product_nedelec_h1;
	slot.space = std::make_unique<femem::discretization::Discretization>(
		*slot.submesh, project.Order(), kind);
	if (project.Solver().formulation == "cutoff")
	{
		slot.form = std::make_unique<femem::formulation::PortCutoffFormulation>(
			*slot.model, *slot.space);
	}
	else
	{
		slot.form = std::make_unique<femem::formulation::PortMixedFormulation>(
			*slot.model, *slot.space);
	}
	femem::solver::EigenRequest request;
	request.modes = project.Solver().modes;
	request.buffer = project.Solver().buffer;
	request.smallest_real = false;
	request.target = project.Solver().target;
	if (project.Solver().formulation == "mixed")
	{
		const double beta = project.Solver().beta_guess;
		if (beta > 0.0)
		{
			request.smallest_real = false;
			request.target = -beta * beta;
		}
		else if (beta < 0.0)
		{
			request.smallest_real = false;
			request.target = beta * beta;
		}
		else if (request.target == 0.0)
		{
			request.smallest_real = true;
		}
		else
		{
			request.smallest_real = false;
		}
	}
	slot.solver = std::make_unique<femem::solver::PortSolver>(
		*slot.model, *slot.space, std::move(slot.form),
		std::make_unique<femem::solver::SlepcShiftInvert>(),
		Chain(*slot.model, *slot.space, project.Solver()),
		request);
	return slot;
}

const femem::result::PortMode &ModeOf(
	const femem::result::PortSpectrum &spectrum, int index)
{
	if (index < 0 || index >= static_cast<int>(spectrum.modes.size()))
	{
		throw std::runtime_error(
			"port spectrum has no mode " + std::to_string(index) +
			" (" + std::to_string(spectrum.modes.size()) + " kept)");
	}
	return spectrum.modes[static_cast<std::size_t>(index)];
}

double FieldMagnitude(const femem::result::PortMode &mode, const std::array<double, 3> &point)
{
	auto &mesh = *mode.electric_t.real->ParFESpace()->GetParMesh();
	mfem::DenseMatrix points(mesh.SpaceDimension(), 1);
	for (int axis = 0; axis < mesh.SpaceDimension(); ++axis)
	{
		points(axis, 0) = point[static_cast<std::size_t>(axis)];
	}
	mfem::Array<int> elements;
	mfem::Array<mfem::IntegrationPoint> integrations;
	mesh.FindPoints(points, elements, integrations, false);
	if (elements.Size() == 0 || elements[0] < 0)
	{
		return 0.0;
	}
	mfem::Vector real;
	mfem::Vector imag;
	mode.electric_t.real->GetVectorValue(elements[0], integrations[0], real);
	mode.electric_t.imag->GetVectorValue(elements[0], integrations[0], imag);
	double magnitude = 0.0;
	for (int component = 0; component < real.Size(); ++component)
	{
		magnitude += real(component) * real(component);
		magnitude += imag(component) * imag(component);
	}
	if (mode.electric_z.real)
	{
		const double ez_r = mode.electric_z.real->GetValue(elements[0], integrations[0]);
		const double ez_i = mode.electric_z.imag->GetValue(elements[0], integrations[0]);
		magnitude += ez_r * ez_r + ez_i * ez_i;
	}
	return std::sqrt(magnitude);
}

std::complex<double> SampleMode
(
	const femem::result::ComplexField &field,
	double x,
	double y,
	double z,
	bool scalar,
	int component
)
{
	if (!field.real)
	{
		return {};
	}
	auto &mesh = *field.real->ParFESpace()->GetParMesh();
	auto points = mfem::DenseMatrix(mesh.SpaceDimension(), 1);
	points(0, 0) = x;
	points(1, 0) = y;
	if (mesh.SpaceDimension() > 2)
	{
		points(2, 0) = z;
	}
	mfem::Array<int> elements;
	mfem::Array<mfem::IntegrationPoint> integrations;
	mesh.FindPoints(points, elements, integrations, false);
	if (elements.Size() == 0 || elements[0] < 0)
	{
		return {};
	}
	if (scalar)
	{
		return {
			field.real->GetValue(elements[0], integrations[0]),
			field.imag->GetValue(elements[0], integrations[0])
		};
	}
	mfem::Vector real;
	mfem::Vector imag;
	field.real->GetVectorValue(elements[0], integrations[0], real);
	field.imag->GetVectorValue(elements[0], integrations[0], imag);
	if (component >= real.Size())
	{
		return {};
	}
	return {real(component), imag(component)};
}

void CheckTm11
(
	const femem::project::Tm11Check &check,
	const femem::result::PortSpectrum &spectrum,
	double frequency
)
{
	const double k0 = femem::constants::Wavenumber(frequency);
	const double kc2 =
		std::pow(M_PI / check.width, 2) + std::pow(M_PI / check.height, 2);
	const auto gamma = femem::result::OutgoingFromCutoff(k0, kc2);
	double beta_error = 1.0e300;
	std::vector<const femem::result::PortMode *> nearby;
	for (const auto &mode : spectrum.modes)
	{
		const double numeric = k0 * k0 + mode.lambda.real();
		std::cout << "  tm11 gamma " << mode.gamma << " kc2 " << numeric << "\n";
		if (std::abs(numeric - kc2) / kc2 < check.kc2_rel_tol)
		{
			nearby.push_back(&mode);
			beta_error = std::min(
				beta_error, std::abs(mode.gamma - gamma) / std::abs(gamma));
		}
	}
	if (nearby.empty())
	{
		Fail("tm11 pair");
		return;
	}
	if (beta_error >= check.beta_rel_tol)
	{
		Fail("tm11 beta");
	}
	const double plane = PlaneOf(
		*nearby.front()->electric_t.real->ParFESpace()->GetParMesh());
	struct Point
	{
		double x;
		double y;
		double ez;
		std::complex<double> tx;
		std::complex<double> ty;
	};
	std::vector<Point> points;
	for (int ix = 1; ix <= check.samples; ++ix)
	{
		for (int iy = 1; iy <= check.samples; ++iy)
		{
			const double x = -0.5 * check.width +
				check.width * ix / (check.samples + 1.0);
			const double y = -0.5 * check.height +
				check.height * iy / (check.samples + 1.0);
			const double u = M_PI * (x + 0.5 * check.width) / check.width;
			const double v = M_PI * (y + 0.5 * check.height) / check.height;
			const double ez = std::sin(u) * std::sin(v);
			const double dez_dx = (M_PI / check.width) * std::cos(u) * std::sin(v);
			const double dez_dy = (M_PI / check.height) * std::sin(u) * std::cos(v);
			points.push_back({
				x, y, ez, -gamma / kc2 * dez_dx, -gamma / kc2 * dez_dy});
		}
	}
	const int columns = std::min(2, static_cast<int>(nearby.size()));
	auto gram = std::vector<std::complex<double>>(
		static_cast<std::size_t>(columns * columns));
	auto rhs = std::vector<std::complex<double>>(static_cast<std::size_t>(columns));
	auto sample = [&](const femem::result::PortMode *mode, const Point &point)
	{
		return std::array<std::complex<double>, 3>{
			SampleMode(mode->electric_z, point.x, point.y, plane, true, 0),
			SampleMode(mode->electric_t, point.x, point.y, plane, false, 0),
			SampleMode(mode->electric_t, point.x, point.y, plane, false, 1)
		};
	};
	for (const auto &point : points)
	{
		const std::array<std::complex<double>, 3> analytic = {
			point.ez, point.tx, point.ty};
		std::vector<std::array<std::complex<double>, 3>> numeric(
			static_cast<std::size_t>(columns));
		for (int column = 0; column < columns; ++column)
		{
			numeric[static_cast<std::size_t>(column)] = sample(
				nearby[static_cast<std::size_t>(column)], point);
		}
		for (int row = 0; row < columns; ++row)
		{
			for (int component = 0; component < 3; ++component)
			{
				rhs[static_cast<std::size_t>(row)] += std::conj(
					numeric[static_cast<std::size_t>(row)][
						static_cast<std::size_t>(component)]) *
					analytic[static_cast<std::size_t>(component)];
			}
			for (int column = 0; column < columns; ++column)
			{
				std::complex<double> product = 0.0;
				for (int component = 0; component < 3; ++component)
				{
					product += std::conj(
						numeric[static_cast<std::size_t>(row)][
							static_cast<std::size_t>(component)]) *
						numeric[static_cast<std::size_t>(column)][
							static_cast<std::size_t>(component)];
				}
				gram[static_cast<std::size_t>(row + columns * column)] += product;
			}
		}
	}
	std::complex<double> c0 = 0.0;
	std::complex<double> c1 = 0.0;
	if (columns == 1)
	{
		c0 = rhs[0] / gram[0];
	}
	else
	{
		const auto determinant = gram[0] * gram[3] - gram[1] * gram[2];
		if (std::abs(determinant) <= 1.0e-30)
		{
			Fail("tm11 gram");
			return;
		}
		c0 = (gram[3] * rhs[0] - gram[2] * rhs[1]) / determinant;
		c1 = (-gram[1] * rhs[0] + gram[0] * rhs[1]) / determinant;
	}
	double residual = 0.0;
	double reference = 0.0;
	for (const auto &point : points)
	{
		const auto first = sample(nearby[0], point);
		auto combined = std::array<std::complex<double>, 3>{
			c0 * first[0], c0 * first[1], c0 * first[2]};
		if (columns == 2)
		{
			const auto second = sample(nearby[1], point);
			for (int component = 0; component < 3; ++component)
			{
				combined[static_cast<std::size_t>(component)] +=
					c1 * second[static_cast<std::size_t>(component)];
			}
		}
		const std::array<std::complex<double>, 3> analytic = {
			point.ez, point.tx, point.ty};
		for (int component = 0; component < 3; ++component)
		{
			residual += std::norm(
				combined[static_cast<std::size_t>(component)] -
				analytic[static_cast<std::size_t>(component)]);
			reference += std::norm(analytic[static_cast<std::size_t>(component)]);
		}
	}
	const double relative = std::sqrt(residual / reference);
	std::cout << "  tm11 subspace " << relative << "\n";
	if (relative >= check.residual_tol)
	{
		Fail("tm11 subspace");
	}
}

void CheckPort
(
	const PortCheck &check,
	const femem::result::PortSpectrum &spectrum,
	double frequency
)
{
	const double k0 = femem::constants::Wavenumber(frequency);
	if (check.rectangular_set)
	{
		struct Cutoff { double kc2; int m; int n; };
		std::vector<Cutoff> analytical;
		for (int m = 0; m <= 5; ++m)
		{
			for (int n = 0; n <= 5; ++n)
			{
				if (m == 0 && n == 0) continue;
				analytical.push_back({
					std::pow(m * M_PI / check.width, 2) +
					std::pow(n * M_PI / check.height, 2), m, n});
			}
		}
		std::sort(analytical.begin(), analytical.end(),
			[](const Cutoff &left, const Cutoff &right) { return left.kc2 < right.kc2; });
		for (int index = 0; index < check.rectangular_count; ++index)
		{
			const auto &mode = ModeOf(spectrum, index);
			const double expected = analytical[static_cast<std::size_t>(index)].kc2;
			const double error = std::abs(mode.kc2 - expected) / expected;
			std::cout << "  kc2[" << index << "] " << mode.kc2
				<< " vs " << expected << " rel " << error << "\n";
			if (error > check.rectangular_kc2_rel_tol)
			{
				Fail("kc2 mode " + std::to_string(index));
			}
		}
		if (check.zpv_rel_tol_set)
		{
			const double fc = femem::constants::SpeedOfLight / (2.0 * check.width);
			if (frequency > fc)
			{
				const auto &mode = ModeOf(spectrum, 0);
				const double wave = femem::constants::Eta0 /
					std::sqrt(1.0 - std::pow(fc / frequency, 2));
				const double expected = wave * (2.0 * check.height / check.width);
				const double error = std::abs(mode.impedance.pv.real() - expected) / expected;
				std::cout << "  Zpv " << mode.impedance.pv << " vs " << expected
					<< " rel " << error << "\n";
				if (!mode.impedance.has_pv || error > check.zpv_rel_tol)
				{
					Fail("Zpv");
				}
				if (std::abs(mode.impedance.pv.imag()) > check.zpv_im_abs_tol)
				{
					Fail("Im Zpv");
				}
			}
		}
	}
	if (check.kc2_set)
	{
		const auto &mode = ModeOf(spectrum, check.mode);
		const double error = std::abs(mode.kc2 - check.kc2) / check.kc2;
		std::cout << "  kc2 " << mode.kc2 << " rel " << error << "\n";
		if (error > check.kc2_rel_tol) Fail("kc2");
	}
	const auto &mode = ModeOf(spectrum, check.mode);
	std::cout << "  gamma " << mode.gamma
		<< " beta/k0 " << (k0 > 0.0 ? mode.gamma.imag() / k0 : 0.0)
		<< " Zpi " << mode.impedance.pi
		<< " Zpv " << mode.impedance.pv
		<< " Zvi " << mode.impedance.vi << "\n";
	if (check.alpha_over_beta_set && std::abs(mode.gamma.imag()) > 0.0)
	{
		if (std::abs(mode.gamma.real()) >
			check.alpha_over_beta_max * std::abs(mode.gamma.imag()))
		{
			Fail("alpha");
		}
	}
	if (check.alpha_abs_set && std::abs(mode.gamma.real()) > check.alpha_abs_max)
	{
		Fail("alpha");
	}
	if (check.eps_eff_set)
	{
		const double value = std::pow(mode.gamma.imag() / k0, 2);
		const double error = std::abs(value - check.eps_eff) / check.eps_eff;
		std::cout << "  eps_eff " << value << " rel " << error << "\n";
		if (error > check.eps_eff_rel_tol) Fail("eps_eff");
	}
	if (check.zpi_set)
	{
		const double error = std::abs(mode.impedance.pi.real() - check.zpi) / check.zpi;
		std::cout << "  Zpi rel " << error << "\n";
		if (!mode.impedance.has_pi || error > check.zpi_rel_tol) Fail("Zpi");
		if (std::abs(mode.impedance.pi.imag()) > check.zpi_im_rel_tol * check.zpi)
		{
			Fail("Im Zpi");
		}
	}
	if (check.tem_coax_set)
	{
		const double expected = femem::constants::Eta0 / (2.0 * M_PI) *
			std::log(check.outer_radius / check.inner_radius);
		const double beta_error = std::abs(mode.gamma.imag() - k0) / k0;
		std::cout << "  coax Z " << expected << " beta rel " << beta_error << "\n";
		if (beta_error > check.beta_rel_tol) Fail("coax beta");
		for (const auto value : {mode.impedance.pi, mode.impedance.pv, mode.impedance.vi})
		{
			if (std::abs(value.real() - expected) / expected > check.z_rel_tol)
			{
				Fail("coax Z");
			}
		}
		if (!mode.impedance.has_pi || !mode.impedance.has_pv || !mode.impedance.has_vi)
		{
			Fail("coax impedance missing");
		}
	}
	if (check.field_ratio_set)
	{
		const double first = FieldMagnitude(mode, check.field_a);
		const double second = FieldMagnitude(mode, check.field_b);
		const double ratio = first > 0.0 ? second / first : 0.0;
		std::cout << "  field ratio " << ratio << " vs " << check.field_ratio << "\n";
		if (std::abs(ratio - check.field_ratio) > check.field_ratio_tol)
		{
			Fail("field ratio");
		}
	}
}

void CheckScattering
(
	const ScatteringCheck &check,
	const femem::result::Scattering &matrix,
	const femem::result::PortMode &mode,
	double length,
	double frequency
)
{
	const auto at = [&](int row, int column)
	{
		return matrix.matrix[static_cast<std::size_t>(row * 2 + column)];
	};
	const auto s11 = at(0, 0);
	const auto s21 = at(1, 0);
	const auto s12 = at(0, 1);
	const auto s22 = at(1, 1);
	const double beta = mode.gamma.imag();
	const double alpha = mode.gamma.real();
	std::cout << "  S11 " << s11 << " |S11| " << std::abs(s11)
		<< "  S21 " << s21 << " |S21| " << std::abs(s21) << "\n";
	const double column1 = std::norm(s11) + std::norm(s21);
	const double column2 = std::norm(s22) + std::norm(s12);
	if (beta > 0.0)
	{
		const bool strict = check.above_hz <= 0.0 || frequency >= check.above_hz;
		if (strict && check.s11_max_set && std::abs(s11) >= check.s11_max) Fail("|S11|");
		if (strict && check.s22_max_set && std::abs(s22) >= check.s22_max) Fail("|S22|");
		if (strict && check.s21_min_set && std::abs(s21) <= check.s21_min) Fail("|S21| min");
		if (strict && check.s21_max_set && std::abs(s21) >= check.s21_max) Fail("|S21| max");
		if (strict && check.s12_min_set && std::abs(s12) <= check.s12_min) Fail("|S12| min");
		if (strict && check.s12_max_set && std::abs(s12) >= check.s12_max) Fail("|S12| max");
		if (strict && check.power_abs_tol_set)
		{
			if (std::abs(column1 - 1.0) > check.power_abs_tol) Fail("power column 1");
			if (std::abs(column2 - 1.0) > check.power_abs_tol) Fail("power column 2");
		}
		if (strict && check.row_power_abs_tol_set)
		{
			const double row1 = std::norm(s11) + std::norm(s12);
			const double row2 = std::norm(s21) + std::norm(s22);
			if (std::abs(row1 - 1.0) > check.row_power_abs_tol) Fail("power row 1");
			if (std::abs(row2 - 1.0) > check.row_power_abs_tol) Fail("power row 2");
		}
		if (strict && check.reciprocity_tol_set)
		{
			if (std::abs(std::abs(s21) - std::abs(s12)) > check.reciprocity_tol)
			{
				Fail("reciprocity");
			}
		}
		const double phase = std::remainder(std::arg(s21) + beta * length, 2.0 * M_PI);
		std::cout << "  phase err " << phase << " power " << column1 << "\n";
		const double sheet = std::abs(std::remainder(2.0 * beta * length, 2.0 * M_PI));
		if (check.phase_tol_separated_set && sheet > check.sheet_separation)
		{
			if (std::abs(phase) > check.phase_tol_separated) Fail("phase");
		}
		else if (check.phase_tol_set && std::abs(phase) > check.phase_tol)
		{
			Fail("phase");
		}
	}
	else if (check.below_s21_decay_tol_set)
	{
		const double decay = std::exp(-alpha * length);
		std::cout << "  evanescent |S21| " << std::abs(s21) << " decay " << decay << "\n";
		if (std::abs(std::abs(s21) - decay) > check.below_s21_decay_tol) Fail("evanescent |S21|");
		if (std::abs(std::abs(s12) - decay) > check.below_s21_decay_tol) Fail("evanescent |S12|");
		if (check.below_s11_max_set && std::abs(s11) >= check.below_s11_max)
		{
			Fail("evanescent |S11|");
		}
	}
	if (check.power_max_set)
	{
		if (column1 > check.power_max || column2 > check.power_max) Fail("passivity");
	}
}

const FrequencyCheck *FindFrequency(const Project &project, double hz)
{
	for (const auto &check : project.FrequencyChecks())
	{
		if (std::abs(check.hz - hz) <= 1.0)
		{
			return &check;
		}
	}
	return nullptr;
}

int SelectMode(const femem::result::PortSpectrum &spectrum, double beta_guess)
{
	if (beta_guess == 0.0 || spectrum.modes.size() < 2)
	{
		return 0;
	}
	const double target = beta_guess > 0.0
		? -beta_guess * beta_guess
		: beta_guess * beta_guess;
	int best = 0;
	double best_distance = 1.0e300;
	for (int index = 0; index < static_cast<int>(spectrum.modes.size()); ++index)
	{
		const double distance = std::abs(
			spectrum.modes[static_cast<std::size_t>(index)].lambda - target);
		if (distance < best_distance)
		{
			best_distance = distance;
			best = index;
		}
	}
	return best;
}

bool RunFullwave(const Project &project, double hz)
{
	if (project.FullwaveHz().empty())
	{
		return true;
	}
	for (double listed : project.FullwaveHz())
	{
		if (std::abs(listed - hz) <= 1.0) return true;
	}
	return false;
}

} // namespace

int main(int argc, char **argv)
{
	if (argc < 2)
	{
		std::cerr << "usage: run_project <project.yaml>\n";
		return 2;
	}
	MPI_Init(&argc, &argv);
	mfem::Hypre::Init();
	mfem::MFEMInitializeSlepc();
	try
	{
		Project project(argv[1]);
		std::cout << "Project " << project.Name()
			<< " order " << project.Order()
			<< " elements " << project.Mesh().GetNE() << "\n";
		auto serial = mfem::Mesh(project.Mesh());
		auto volume = mfem::ParMesh(MPI_COMM_WORLD, serial);
		double z_min = 0.0;
		const double length = MeshLength(project.Mesh(), z_min);
		std::vector<PortSlot> ports;
		for (const auto &face : project.Model().Ports())
		{
			ports.push_back(MakePort(
				project, volume, face.boundary_attribute, face.name));
		}
		if (ports.size() != 2)
		{
			throw std::runtime_error("a project has two ports");
		}
		auto volume_space = femem::discretization::Discretization(
			volume, project.VolumeOrder(), femem::discretization::SpaceKind::nedelec);
		auto linear = femem::solver::MumpsComplex();

		for (const auto &frequency : project.Frequencies())
		{
			std::cout << "f " << frequency.hz / 1.0e9 << " GHz\n";
			const auto *extra = FindFrequency(project, frequency.hz);
			std::vector<femem::solver::PortCoupling> couplings;
			const femem::result::PortMode *driven_mode = nullptr;
			for (auto &port : ports)
			{
				if (project.Solver().formulation == "mixed" && extra &&
					extra->beta_guess != 0.0)
				{
					femem::solver::EigenRequest request;
					request.modes = project.Solver().modes;
					request.buffer = project.Solver().buffer;
					request.smallest_real = false;
					const double beta = extra->beta_guess;
					request.target = beta > 0.0 ? -beta * beta : beta * beta;
					port.solver->SetRequest(request);
				}
				port.solver->Solve(frequency);
				const auto &spectrum = port.solver->Spectrum();
				double guess = 0.0;
				if (project.Solver().formulation == "mixed")
				{
					guess = project.Solver().beta_guess;
					if (extra && extra->beta_guess != 0.0)
					{
						guess = extra->beta_guess;
					}
				}
				const int selected = SelectMode(spectrum, guess);
				std::cout << " port " << port.name
					<< " modes " << spectrum.modes.size()
					<< " using " << selected << "\n";
				for (const auto &check : project.PortChecks())
				{
					if (check.port == port.name)
					{
						auto applied = check;
						if (guess != 0.0)
						{
							applied.mode = selected;
						}
						CheckPort(applied, spectrum, frequency.hz);
					}
				}
				if (project.Tm11().set && port.name == "port1")
				{
					CheckTm11(project.Tm11(), spectrum, frequency.hz);
				}
				if (extra && extra->beta_over_k0_set && port.name == "port1")
				{
					const double ratio = spectrum.modes.at(
						static_cast<std::size_t>(selected)).gamma.imag() /
						femem::constants::Wavenumber(frequency.hz);
					std::cout << "  beta/k0 " << ratio << " vs " << extra->beta_over_k0 << "\n";
					if (std::abs(ratio - extra->beta_over_k0) > extra->beta_over_k0_tol)
					{
						Fail("beta/k0");
					}
				}
				femem::solver::PortCoupling coupling;
				coupling.name = port.name;
				coupling.boundary_attribute = port.attribute;
				coupling.submesh = port.submesh.get();
				coupling.port_space = &port.space->Nedelec();
				coupling.mode = &spectrum.modes.at(static_cast<std::size_t>(selected));
				couplings.push_back(coupling);
				if (driven_mode == nullptr)
				{
					driven_mode = coupling.mode;
				}
			}
			if (!RunFullwave(project, frequency.hz))
			{
				continue;
			}
			auto driven = femem::solver::FullwaveSolver(
				project.Model(), volume_space, couplings, linear);
			driven.Solve(frequency);
			const auto &matrix = *driven.Result().S();
			CheckScattering(
				project.Scattering(), matrix, *driven_mode, length, frequency.hz);
			if (extra && extra->s11_max_set)
			{
				const double magnitude = std::abs(matrix.matrix[0]);
				if (magnitude >= extra->s11_max) Fail("frequency |S11|");
			}
			if (extra && extra->s21_abs_tol_set)
			{
				const double magnitude = std::abs(matrix.matrix[2]);
				std::cout << "  |S21|-1 " << magnitude - 1.0 << "\n";
				if (std::abs(magnitude - 1.0) > extra->s21_abs_tol) Fail("frequency |S21|");
			}
			if (extra && extra->s21_deg_set)
			{
				const double degrees = std::arg(matrix.matrix[2]) * 180.0 / M_PI;
				double error = std::abs(degrees - extra->s21_deg);
				if (error > 180.0) error = std::abs(error - 360.0);
				std::cout << "  arg(S21) deg " << degrees << " vs " << extra->s21_deg << "\n";
				if (error > extra->s21_deg_tol) Fail("S21 degrees");
			}
		}
	}
	catch (const std::exception &error)
	{
		std::cerr << "ERROR " << error.what() << "\n";
		failures = std::max(failures, 1);
	}
	mfem::MFEMFinalizeSlepc();
	MPI_Finalize();
	if (failures == 0)
	{
		std::cout << "PASS\n";
	}
	return failures == 0 ? 0 : 1;
}
