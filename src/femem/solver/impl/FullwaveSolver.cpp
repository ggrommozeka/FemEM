/*! \file FullwaveSolver.cpp
*   \brief Modal source and outgoing port mass, solved with MUMPS.
*/

#include "femem/solver/impl/FullwaveSolver.hpp"

#include "femem/constants/Constants.hpp"

#include <algorithm>
#include <complex>
#include <stdexcept>
#include <vector>

namespace femem::solver
{

namespace
{

/*****************************************************************************/

std::complex<double> ConjugateProduct
(
	const mfem::ParGridFunction &left_real,
	const mfem::ParGridFunction &left_imag,
	const mfem::ParGridFunction &right_real,
	const mfem::ParGridFunction &right_imag
)
{
	auto &mesh = *left_real.ParFESpace()->GetParMesh();
	auto &space = *left_real.ParFESpace();
	auto local = std::complex<double>{};
	for (int element = 0; element < mesh.GetNE(); ++element)
	{
		auto *transformation = mesh.GetElementTransformation(element);
		const auto &finite = *space.GetFE(element);
		const int order = 2 * finite.GetOrder() + 3;
		const auto &rule = mfem::IntRules.Get(
			transformation->GetGeometryType(), order);
		for (int point = 0; point < rule.GetNPoints(); ++point)
		{
			const auto &integration = rule.IntPoint(point);
			transformation->SetIntPoint(&integration);
			auto left_r = mfem::Vector{};
			auto left_i = mfem::Vector{};
			auto right_r = mfem::Vector{};
			auto right_i = mfem::Vector{};
			left_real.GetVectorValue(element, integration, left_r);
			left_imag.GetVectorValue(element, integration, left_i);
			right_real.GetVectorValue(element, integration, right_r);
			right_imag.GetVectorValue(element, integration, right_i);
			double real = 0.0;
			double imag = 0.0;
			const int components = std::min(left_r.Size(), right_r.Size());
			for (int component = 0; component < components; ++component)
			{
				real += left_r(component) * right_r(component);
				real += left_i(component) * right_i(component);
				imag += left_i(component) * right_r(component);
				imag -= left_r(component) * right_i(component);
			}
			const double weight = integration.weight * transformation->Weight();
			local += std::complex<double>{real, imag} * weight;
		}
	}
	double buffer[2] = {local.real(), local.imag()};
	MPI_Allreduce(MPI_IN_PLACE, buffer, 2, MPI_DOUBLE, MPI_SUM, mesh.GetComm());
	return {buffer[0], buffer[1]};
}

/*****************************************************************************/

void LiftMode
(
	const result::PortMode &mode,
	mfem::ParGridFunction &real_field,
	mfem::ParGridFunction &imag_field
)
{
	real_field = 0.0;
	imag_field = 0.0;
	mfem::ParSubMesh::Transfer(*mode.electric_t.real, real_field);
	mfem::ParSubMesh::Transfer(*mode.electric_t.imag, imag_field);
}

/*****************************************************************************/

void RestrictToPort
(
	const mfem::ParGridFunction &volume_real,
	const mfem::ParGridFunction &volume_imag,
	mfem::ParGridFunction &port_real,
	mfem::ParGridFunction &port_imag
)
{
	mfem::ParSubMesh::Transfer(volume_real, port_real);
	mfem::ParSubMesh::Transfer(volume_imag, port_imag);
}

/*****************************************************************************/

} // namespace

/*****************************************************************************/

FullwaveSolver::FullwaveSolver
(
	const model::Model &model_,
	discretization::Discretization &space_,
	const std::vector<PortCoupling> &couplings_,
	MumpsComplex &linear_
)
:
model(&model_),
space(&space_),
couplings(&couplings_),
linear(&linear_)
{
	if (couplings->size() < 2)
	{
		throw std::invalid_argument("the driven solver needs two ports");
	}
	for (const auto &coupling : *couplings)
	{
		if (coupling.mode == nullptr || coupling.submesh == nullptr ||
			coupling.port_space == nullptr)
		{
			throw std::invalid_argument("a port coupling is incomplete");
		}
	}
}

/*****************************************************************************/

const result::Result &FullwaveSolver::Result() const
{
	return result;
}

/*****************************************************************************/

void FullwaveSolver::Solve(model::Frequency frequency)
{
	if (!(frequency.hz > 0.0))
	{
		throw std::invalid_argument("frequency must be positive");
	}
	auto &volume_space = space->Nedelec();
	auto &volume = space->Mesh();
	const double k0 = constants::Wavenumber(frequency.hz);

	mfem::Vector epsilon_values(volume.attributes.Max());
	mfem::Vector inv_mu_values(volume.attributes.Max());
	epsilon_values = 1.0;
	inv_mu_values = 1.0;
	for (int index = 0; index < volume.attributes.Size(); ++index)
	{
		const int attribute = volume.attributes[index];
		const auto &law = model->Material(attribute);
		const auto epsilon = law.EpsilonRelative(frequency.hz);
		const auto mu = law.MuRelative(frequency.hz);
		if (epsilon.imag() != 0.0 || mu.imag() != 0.0)
		{
			throw std::invalid_argument(
				"lossy materials are not assembled in the driven solver yet");
		}
		epsilon_values(attribute - 1) = epsilon.real();
		inv_mu_values(attribute - 1) = 1.0 / mu.real();
	}
	mfem::Array<int> essential(volume.bdr_attributes.Max());
	essential = 0;
	for (int index = 0; index < volume.bdr_attributes.Size(); ++index)
	{
		const int attribute = volume.bdr_attributes[index];
		if (model->Boundary(attribute) == model::BoundaryKind::pec)
		{
			essential[attribute - 1] = 1;
		}
	}
	mfem::Array<int> essential_dofs;
	volume_space.GetEssentialTrueDofs(essential, essential_dofs);
	const int width = volume_space.GetVSize();

	result::Scattering scattering;
	scattering.frequency = frequency;
	scattering.length_to_reference_m = 0.0;
	for (const auto &coupling : *couplings)
	{
		scattering.ports.push_back(coupling.name);
		scattering.modes.push_back(coupling.name);
	}
	const int ports = static_cast<int>(couplings->size());
	scattering.matrix.assign(
		static_cast<std::size_t>(ports * ports), {0.0, 0.0});

	for (int column = 0; column < ports; ++column)
	{
		// A fresh form per column. FormLinearSystem eliminates essential
		// rows in place, so the matrix is not reused across right-hand sides.
		auto epsilon = mfem::PWConstCoefficient(epsilon_values);
		auto inv_mu = mfem::PWConstCoefficient(inv_mu_values);
		auto neg_k0 = mfem::ConstantCoefficient(-k0 * k0);
		auto neg_k0_eps = mfem::ProductCoefficient(neg_k0, epsilon);
		auto form = mfem::ParSesquilinearForm(
			&volume_space, mfem::ComplexOperator::HERMITIAN);
		form.AddDomainIntegrator(new mfem::CurlCurlIntegrator(inv_mu), nullptr);
		form.AddDomainIntegrator(
			new mfem::VectorFEMassIntegrator(neg_k0_eps), nullptr);

		std::vector<mfem::ConstantCoefficient> gamma_real;
		std::vector<mfem::ConstantCoefficient> gamma_imag;
		std::vector<mfem::Array<int>> port_markers;
		gamma_real.reserve(couplings->size());
		gamma_imag.reserve(couplings->size());
		port_markers.reserve(couplings->size());
		for (const auto &coupling : *couplings)
		{
			gamma_real.emplace_back(coupling.mode->gamma.real());
			gamma_imag.emplace_back(coupling.mode->gamma.imag());
			port_markers.emplace_back(volume.bdr_attributes.Max());
			port_markers.back() = 0;
			port_markers.back()[coupling.boundary_attribute - 1] = 1;
			form.AddBoundaryIntegrator(
				new mfem::VectorFEMassIntegrator(gamma_real.back()),
				new mfem::VectorFEMassIntegrator(gamma_imag.back()),
				port_markers.back());
		}
		form.Assemble();
		form.Finalize();

		const auto &drive = (*couplings)[static_cast<std::size_t>(column)];
		auto incident_real = mfem::ParGridFunction(&volume_space);
		auto incident_imag = mfem::ParGridFunction(&volume_space);
		LiftMode(*drive.mode, incident_real, incident_imag);

		const auto gamma = drive.mode->gamma;
		auto one = mfem::ConstantCoefficient(1.0);
		mfem::Array<int> drive_marker(volume.bdr_attributes.Max());
		drive_marker = 0;
		drive_marker[drive.boundary_attribute - 1] = 1;
		auto boundary_mass = mfem::ParBilinearForm(&volume_space);
		boundary_mass.AddBoundaryIntegrator(
			new mfem::VectorFEMassIntegrator(one), drive_marker);
		boundary_mass.Assemble();
		boundary_mass.Finalize();
		auto mass = std::unique_ptr<mfem::HypreParMatrix>(
			boundary_mass.ParallelAssemble());
		auto incident_real_true = std::unique_ptr<mfem::HypreParVector>(
			incident_real.GetTrueDofs());
		auto incident_imag_true = std::unique_ptr<mfem::HypreParVector>(
			incident_imag.GetTrueDofs());
		auto mass_real = mfem::Vector(incident_real_true->Size());
		auto mass_imag = mfem::Vector(incident_imag_true->Size());
		mass->Mult(*incident_real_true, mass_real);
		mass->Mult(*incident_imag_true, mass_imag);
		auto source_real = mfem::Vector(mass_real.Size());
		auto source_imag = mfem::Vector(mass_imag.Size());
		for (int dof = 0; dof < mass_real.Size(); ++dof)
		{
			source_real(dof) = 2.0 * (
				gamma.real() * mass_real(dof) - gamma.imag() * mass_imag(dof));
			source_imag(dof) = 2.0 * (
				gamma.real() * mass_imag(dof) + gamma.imag() * mass_real(dof));
		}

		auto right_hand = mfem::ParComplexLinearForm(&volume_space);
		right_hand = 0.0;
		right_hand.Assemble();
		auto essential_values = mfem::Vector(2 * width);
		essential_values = 0.0;
		mfem::OperatorHandle handle;
		mfem::Vector unknown;
		mfem::Vector system_rhs;
		form.FormLinearSystem(
			essential_dofs, essential_values, right_hand,
			handle, unknown, system_rhs, 0);
		auto essential_flag = std::vector<char>(
			static_cast<std::size_t>(source_real.Size()), 0);
		for (int index = 0; index < essential_dofs.Size(); ++index)
		{
			essential_flag[static_cast<std::size_t>(essential_dofs[index])] = 1;
		}
		if (system_rhs.Size() != 2 * source_real.Size())
		{
			throw std::runtime_error(
				"driven right-hand side is not laid out as real then imaginary true dofs");
		}
		for (int dof = 0; dof < source_real.Size(); ++dof)
		{
			if (essential_flag[static_cast<std::size_t>(dof)])
			{
				continue;
			}
			system_rhs(dof) += source_real(dof);
			system_rhs(source_real.Size() + dof) += source_imag(dof);
		}
		mfem::ComplexHypreParMatrix *blocked = nullptr;
		handle.Get(blocked);
		if (blocked == nullptr)
		{
			throw std::runtime_error("the driven system has no matrix");
		}
		mfem::HypreParMatrix *system = blocked->GetSystemMatrix();
		linear->SolveBlocked(*system, system_rhs, unknown);
		delete system;

		auto solution = mfem::Vector(2 * width);
		form.RecoverFEMSolution(unknown, right_hand, solution);
		auto electric_real = mfem::ParGridFunction(&volume_space);
		auto electric_imag = mfem::ParGridFunction(&volume_space);
		electric_real = 0.0;
		electric_imag = 0.0;
		for (int dof = 0; dof < width; ++dof)
		{
			electric_real(dof) = solution(dof);
			electric_imag(dof) = solution(width + dof);
		}

		for (int row = 0; row < ports; ++row)
		{
			const auto &observed = (*couplings)[static_cast<std::size_t>(row)];
			auto trace_real = mfem::ParGridFunction(observed.port_space);
			auto trace_imag = mfem::ParGridFunction(observed.port_space);
			RestrictToPort(
				electric_real, electric_imag, trace_real, trace_imag);
			const auto numerator = ConjugateProduct(
				trace_real, trace_imag,
				*observed.mode->electric_t.real,
				*observed.mode->electric_t.imag);
			const auto denominator = ConjugateProduct(
				*observed.mode->electric_t.real,
				*observed.mode->electric_t.imag,
				*observed.mode->electric_t.real,
				*observed.mode->electric_t.imag);
			auto amplitude = std::abs(denominator) > 0.0
				? numerator / denominator
				: std::complex<double>{};
			if (row == column)
			{
				// Total field on the driven face is the incident mode plus
				// the reflected mode. The incident amplitude is 1.
				amplitude -= 1.0;
			}
			scattering.matrix[static_cast<std::size_t>(row * ports + column)] =
				amplitude;
		}

		if (column == 0)
		{
			result::DrivenSolution driven;
			driven.frequency = frequency;
			driven.excited_port = drive.name;
			driven.excited_mode = drive.name;
			driven.electric.real = std::make_unique<mfem::ParGridFunction>(
				&volume_space);
			driven.electric.imag = std::make_unique<mfem::ParGridFunction>(
				&volume_space);
			*driven.electric.real = electric_real;
			*driven.electric.imag = electric_imag;
			result.SetDriven(std::move(driven));
		}
	}

	result.SetScattering(std::move(scattering));
}

/*****************************************************************************/

} // namespace femem::solver
