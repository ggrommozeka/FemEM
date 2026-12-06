/*! \file FieldRecovery.cpp
*   \brief Faraday reconstruction of Ht, shared by every port mode.
*/

#include "femem/post/impl/FieldRecovery.hpp"

#include "femem/constants/Constants.hpp"
#include "femem/post/Auxiliary.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>

namespace femem::post
{

namespace
{

/*****************************************************************************/

void SolveMass
(
	mfem::HypreParMatrix &matrix,
	const mfem::Vector &right_hand,
	mfem::Vector &solution
)
{
	auto smoother = mfem::HypreSmoother(matrix, mfem::HypreSmoother::Jacobi);
	auto solver = mfem::CGSolver(matrix.GetComm());
	solver.SetRelTol(1.0e-12);
	solver.SetAbsTol(0.0);
	solver.SetMaxIter(2000);
	solver.SetPrintLevel(0);
	solver.SetPreconditioner(smoother);
	solver.SetOperator(matrix);
	solution = 0.0;
	solver.Mult(right_hand, solution);
	if (!solver.GetConverged())
	{
		throw std::runtime_error("magnetic-field mass solve did not converge");
	}
}

/*****************************************************************************/

void ReconstructTransverseMagnetic
(
	mfem::HypreParMatrix &mass,
	mfem::HypreParMatrix *gradient,
	mfem::HypreParMatrix &rotation,
	std::complex<double> gamma,
	mfem::ParGridFunction &electric_t_real,
	mfem::ParGridFunction &electric_t_imag,
	mfem::ParGridFunction *electric_z_real,
	mfem::ParGridFunction *electric_z_imag,
	mfem::ParGridFunction &magnetic_t_real,
	mfem::ParGridFunction &magnetic_t_imag
)
{
	auto &nd = *electric_t_real.ParFESpace();
	const int size = nd.GetTrueVSize();
	auto electric_t_real_true =
		std::unique_ptr<mfem::HypreParVector>(electric_t_real.GetTrueDofs());
	auto electric_t_imag_true =
		std::unique_ptr<mfem::HypreParVector>(electric_t_imag.GetTrueDofs());
	auto rotated_real = mfem::Vector(size);
	auto rotated_imag = mfem::Vector(size);
	rotation.Mult(*electric_t_real_true, rotated_real);
	rotation.Mult(*electric_t_imag_true, rotated_imag);

	auto right_real = mfem::Vector(size);
	auto right_imag = mfem::Vector(size);
	right_real = 0.0;
	right_imag = 0.0;
	if (gradient != nullptr && electric_z_real != nullptr &&
		electric_z_imag != nullptr)
	{
		auto electric_z_real_true =
			std::unique_ptr<mfem::HypreParVector>(electric_z_real->GetTrueDofs());
		auto electric_z_imag_true =
			std::unique_ptr<mfem::HypreParVector>(electric_z_imag->GetTrueDofs());
		gradient->Mult(*electric_z_real_true, right_real);
		gradient->Mult(*electric_z_imag_true, right_imag);
	}

	// j omega mu Ht = z-hat x grad Ez + gamma z-hat x Et.
	right_real.Add(gamma.real(), rotated_real);
	right_real.Add(-gamma.imag(), rotated_imag);
	right_imag.Add(gamma.real(), rotated_imag);
	right_imag.Add(gamma.imag(), rotated_real);

	auto solution_real = mfem::Vector(size);
	auto solution_imag = mfem::Vector(size);
	SolveMass(mass, right_real, solution_real);
	SolveMass(mass, right_imag, solution_imag);

	// Ht = -j * mass^{-1} * rhs.
	solution_real *= -1.0;
	magnetic_t_real.SetFromTrueDofs(solution_imag);
	magnetic_t_imag.SetFromTrueDofs(solution_real);
}

/*****************************************************************************/

} // namespace

/*****************************************************************************/

FieldRecovery::FieldRecovery
(
	const model::Model &model_,
	discretization::Discretization &space_,
	bool legacy_scale_
)
:
model(&model_),
space(&space_),
legacy_scale(legacy_scale_)
{
}

/*****************************************************************************/

void FieldRecovery::Apply(result::PortSpectrum &spectrum) const
{
	if (spectrum.modes.empty() || !space->HasNedelec())
	{
		return;
	}
	auto &nd = space->Nedelec();
	auto &mesh = space->Mesh();
	double fill_epsilon = 1.0;
	double fill_mu = 1.0;
	const bool piecewise = !SameLosslessFill(*model, fill_epsilon, fill_mu);
	bool current_loop = false;
	for (const auto &terminal : model->Terminals())
	{
		if (terminal.current_loop.points.size() >= 2)
		{
			current_loop = true;
		}
	}
	// Homogeneous TE without a current loop keeps the |Et| power identity.
	// Piecewise fills and power-current impedance need Ht.
	if (mesh.Dimension() != 2 || (!piecewise && !current_loop))
	{
		for (auto &mode : spectrum.modes)
		{
			if (legacy_scale)
			{
				if (std::norm(mode.gamma) > 0.0 && mode.electric_t.real)
				{
					ScaleField(mode.electric_t, 1.0 / mode.gamma);
				}
			}
			else if (mode.electric_z.real)
			{
				ScaleField(mode.electric_z, mode.gamma);
			}
		}
		return;
	}

	const int attributes = std::max(1, space->Mesh().attributes.Max());
	auto mu_values = mfem::Vector(attributes);
	mu_values = 1.0;
	for (int index = 0; index < space->Mesh().attributes.Size(); ++index)
	{
		const int attribute = space->Mesh().attributes[index];
		mu_values(attribute - 1) =
			model->Material(attribute).MuRelative(spectrum.frequency.hz).real();
	}
	mu_values *= constants::AngularFrequency(spectrum.frequency.hz) *
		constants::Mu0;
	auto mu = mfem::PWConstCoefficient(mu_values);

	auto mass_form = mfem::ParBilinearForm(&nd);
	mass_form.AddDomainIntegrator(new mfem::VectorFEMassIntegrator(mu));
	mass_form.Assemble();
	mass_form.Finalize();
	auto mass = std::unique_ptr<mfem::HypreParMatrix>(mass_form.ParallelAssemble());

	const int space_dimension = mesh.SpaceDimension();
	if (space_dimension == 3)
	{
		const double z = mesh.GetVertex(0)[2];
		for (int vertex = 1; vertex < mesh.GetNV(); ++vertex)
		{
			if (std::abs(mesh.GetVertex(vertex)[2] - z) > 1.0e-8)
			{
				throw std::runtime_error(
					"magnetic reconstruction expects a port face at constant z");
			}
		}
	}
	auto rotation = mfem::DenseMatrix(space_dimension);
	rotation = 0.0;
	rotation(0, 1) = -1.0;
	rotation(1, 0) = 1.0;
	auto rotation_coeff = mfem::MatrixConstantCoefficient(rotation);
	auto rotation_form = mfem::ParBilinearForm(&nd);
	rotation_form.AddDomainIntegrator(
		new mfem::VectorFEMassIntegrator(rotation_coeff));
	rotation_form.Assemble();
	rotation_form.Finalize();
	auto rotated = std::unique_ptr<mfem::HypreParMatrix>(
		rotation_form.ParallelAssemble());

	std::unique_ptr<mfem::HypreParMatrix> gradient;
	if (space->HasH1())
	{
		auto &h1 = space->H1();
		auto gradient_form = mfem::ParMixedBilinearForm(&h1, &nd);
		gradient_form.AddDomainIntegrator(
			new mfem::MixedVectorGradientIntegrator(rotation_coeff));
		gradient_form.Assemble();
		gradient_form.Finalize();
		gradient.reset(gradient_form.ParallelAssemble());
	}

	for (auto &mode : spectrum.modes)
	{
		if (!mode.electric_t.real)
		{
			continue;
		}
		if (legacy_scale)
		{
			if (std::norm(mode.gamma) > 0.0)
			{
				ScaleField(mode.electric_t, 1.0 / mode.gamma);
			}
		}
		else if (mode.electric_z.real)
		{
			ScaleField(mode.electric_z, mode.gamma);
		}

		mode.magnetic_t.real = std::make_unique<mfem::ParGridFunction>(&nd);
		mode.magnetic_t.imag = std::make_unique<mfem::ParGridFunction>(&nd);
		*mode.magnetic_t.real = 0.0;
		*mode.magnetic_t.imag = 0.0;
		ReconstructTransverseMagnetic(
			*mass,
			gradient.get(),
			*rotated,
			mode.gamma,
			*mode.electric_t.real,
			*mode.electric_t.imag,
			mode.electric_z.real.get(),
			mode.electric_z.imag.get(),
			*mode.magnetic_t.real,
			*mode.magnetic_t.imag);
	}
}

/*****************************************************************************/

} // namespace femem::post
