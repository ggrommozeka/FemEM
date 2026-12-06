/*! \file PortMixedFormulation.cpp
*   \brief Mixed Nedelec + H1 blocks, combined at each frequency.
*
*   Nest is converted to AIJ before MatZeroRowsColumns. That conversion is
*   the working exception to the "do not MatConvert a nest onto itself"
*   rule: the zeroing has to see G and G^T.
*/

#include "femem/formulation/impl/PortMixedFormulation.hpp"
#include "femem/formulation/impl/PortForm.hpp"
#include "femem/constants/Constants.hpp"

#include <petscmat.h>

#include <algorithm>
#include <stdexcept>
#include <vector>

namespace femem::formulation
{

namespace
{

/*****************************************************************************/

/*! \brief Zero essential rows and columns of an already assembled AIJ matrix.
*   \param matrix PETSc AIJ matrix, collective
*   \param nd Nedelec space
*   \param h1 H1 space, required when include_h1 is set
*   \param essential PEC marker
*   \param diagonal value written on the eliminated diagonal
*   \param include_h1 also zero the H1 unknowns
*/
void ZeroEssential
(
	Mat matrix,
	mfem::ParFiniteElementSpace &nd,
	mfem::ParFiniteElementSpace &h1,
	const mfem::Array<int> &essential,
	double diagonal,
	bool include_h1
)
{
	MPI_Comm comm = nd.GetParMesh()->GetComm();
	int rank = 0;
	int ranks = 1;
	MPI_Comm_rank(comm, &rank);
	MPI_Comm_size(comm, &ranks);

	auto essential_nd = mfem::Array<int>{};
	auto essential_h1 = mfem::Array<int>{};
	if (essential.Size() > 0)
	{
		nd.GetEssentialTrueDofs(essential, essential_nd);
		if (include_h1)
		{
			h1.GetEssentialTrueDofs(essential, essential_h1);
		}
	}

	const auto *nd_offsets = nd.GetTrueDofOffsets();
	auto indices = std::vector<PetscInt>{};
	indices.reserve(
		static_cast<std::size_t>(essential_nd.Size() + essential_h1.Size()));
	for (int index = 0; index < essential_nd.Size(); ++index)
	{
		indices.push_back(static_cast<PetscInt>(
			nd_offsets[rank] + essential_nd[index]));
	}
	if (include_h1)
	{
		const auto *h1_offsets = h1.GetTrueDofOffsets();
		const PetscInt global_nd = static_cast<PetscInt>(nd_offsets[ranks]);
		for (int index = 0; index < essential_h1.Size(); ++index)
		{
			indices.push_back(
				global_nd + static_cast<PetscInt>(
					h1_offsets[rank] + essential_h1[index]));
		}
	}
	std::sort(indices.begin(), indices.end());
	indices.erase(std::unique(indices.begin(), indices.end()), indices.end());

	const PetscErrorCode error = MatZeroRowsColumns(
		matrix,
		static_cast<PetscInt>(indices.size()),
		indices.empty() ? nullptr : indices.data(),
		diagonal,
		nullptr,
		nullptr);
	if (error)
	{
		throw std::runtime_error("MatZeroRowsColumns failed");
	}
}

/*****************************************************************************/

/*! \brief Turn a 2 by 2 nest into an owned AIJ matrix.
*   \param blocks four PETSc blocks, column-major is not used; row-major
*   \param comm communicator
*   \return owned AIJ matrix
*/
std::unique_ptr<mfem::PetscParMatrix> NestToAij(Mat blocks[4], MPI_Comm comm)
{
	Mat nest = nullptr;
	Mat aij = nullptr;
	PetscErrorCode error = MatCreateNest(
		comm, 2, nullptr, 2, nullptr, blocks, &nest);
	if (error)
	{
		throw std::runtime_error("MatCreateNest failed for the mixed operator");
	}
	error = MatConvert(nest, MATAIJ, MAT_INITIAL_MATRIX, &aij);
	MatDestroy(&nest);
	if (error)
	{
		throw std::runtime_error("MatConvert nest to AIJ failed");
	}
	return std::make_unique<mfem::PetscParMatrix>(aij);
}

/*****************************************************************************/

} // namespace

/*****************************************************************************/

PortMixedFormulation::PortMixedFormulation
(
	const model::Model &model_,
	discretization::Discretization &space_
)
:
model(&model_),
space(&space_)
{
	if (!space->HasNedelec() || !space->HasH1())
	{
		throw std::invalid_argument(
			"the mixed formulation needs Nedelec and H1 spaces");
	}
}

/*****************************************************************************/

void PortMixedFormulation::AssembleConstant()
{
	bool electric_loss = false;
	bool magnetic_loss = false;
	FillRealCoefficient(
		*model, space->Mesh(), 0.0, false, epsilon_values, electric_loss);
	FillRealCoefficient(
		*model, space->Mesh(), 0.0, true, inv_mu_values, magnetic_loss);
	if (electric_loss || magnetic_loss)
	{
		throw std::invalid_argument(
			"a nonzero loss tangent needs the complex block assembly, "
			"which is not in this version");
	}
	for (int index = 0; index < inv_mu_values.Size(); ++index)
	{
		if (inv_mu_values(index) > 0.0)
		{
			inv_mu_values(index) = 1.0 / inv_mu_values(index);
		}
	}

	MarkElectricWalls(*model, space->Mesh(), essential);

	auto &nd = space->Nedelec();
	auto &h1 = space->H1();
	auto epsilon_coeff = mfem::PWConstCoefficient(epsilon_values);
	auto inv_mu_coeff = mfem::PWConstCoefficient(inv_mu_values);

	auto stiffness_form = mfem::ParBilinearForm(&nd);
	stiffness_form.AddDomainIntegrator(
		new mfem::CurlCurlIntegrator(inv_mu_coeff));
	stiffness_form.Assemble();
	stiffness_form.Finalize();
	stiffness.reset(stiffness_form.ParallelAssemble());

	auto epsilon_form = mfem::ParBilinearForm(&nd);
	epsilon_form.AddDomainIntegrator(
		new mfem::VectorFEMassIntegrator(epsilon_coeff));
	epsilon_form.Assemble();
	epsilon_form.Finalize();
	mass_epsilon.reset(epsilon_form.ParallelAssemble());

	auto mu_form = mfem::ParBilinearForm(&nd);
	mu_form.AddDomainIntegrator(new mfem::VectorFEMassIntegrator(inv_mu_coeff));
	mu_form.Assemble();
	mu_form.Finalize();
	mass_mu.reset(mu_form.ParallelAssemble());

	auto diffusion_form = mfem::ParBilinearForm(&h1);
	diffusion_form.AddDomainIntegrator(
		new mfem::DiffusionIntegrator(inv_mu_coeff));
	diffusion_form.Assemble();
	diffusion_form.Finalize();
	scalar_stiffness.reset(diffusion_form.ParallelAssemble());

	auto scalar_mass_form = mfem::ParBilinearForm(&h1);
	scalar_mass_form.AddDomainIntegrator(new mfem::MassIntegrator(epsilon_coeff));
	scalar_mass_form.Assemble();
	scalar_mass_form.Finalize();
	scalar_mass.reset(scalar_mass_form.ParallelAssemble());

	auto coupling_form = mfem::ParMixedBilinearForm(&h1, &nd);
	coupling_form.AddDomainIntegrator(
		new mfem::MixedVectorGradientIntegrator(inv_mu_coeff));
	coupling_form.Assemble();
	coupling_form.Finalize();
	gradient.reset(coupling_form.ParallelAssemble());
	gradient_transpose.reset(gradient->Transpose());

	auto zero = mfem::ConstantCoefficient(0.0);
	auto zero_form = mfem::ParBilinearForm(&h1);
	zero_form.AddDomainIntegrator(new mfem::MassIntegrator(zero));
	zero_form.Assemble();
	zero_form.Finalize();
	scalar_zero.reset(zero_form.ParallelAssemble());

	cache.Reset(
		stiffness.get(),
		mass_epsilon.get(),
		mass_mu.get(),
		gradient.get(),
		scalar_stiffness.get(),
		scalar_mass.get(),
		true);
	matrix_a.reset();
	matrix_b.reset();
}

/*****************************************************************************/

void PortMixedFormulation::Combine(double k0)
{
	auto transverse = std::unique_ptr<mfem::HypreParMatrix>(
		mfem::Add(1.0, *stiffness, -k0 * k0, *mass_epsilon));
	auto longitudinal = std::unique_ptr<mfem::HypreParMatrix>(
		mfem::Add(1.0, *scalar_stiffness, -k0 * k0, *scalar_mass));

	auto left_tt = mfem::PetscParMatrix(transverse.get());
	auto left_zz = mfem::PetscParMatrix(scalar_zero.get());
	auto right_tt = mfem::PetscParMatrix(mass_mu.get());
	auto right_tz = mfem::PetscParMatrix(gradient.get());
	auto right_zt = mfem::PetscParMatrix(gradient_transpose.get());
	auto right_zz = mfem::PetscParMatrix(longitudinal.get());

	Mat left_blocks[4] = {left_tt, nullptr, nullptr, left_zz};
	Mat right_blocks[4] = {right_tt, right_tz, right_zt, right_zz};
	const MPI_Comm comm = space->Mesh().GetComm();
	matrix_a = NestToAij(left_blocks, comm);
	matrix_b = NestToAij(right_blocks, comm);

	Mat raw_a = *matrix_a;
	Mat raw_b = *matrix_b;
	ZeroEssential(
		raw_a, space->Nedelec(), space->H1(), essential, 0.0, false);
	ZeroEssential(
		raw_b,
		space->Nedelec(),
		space->H1(),
		essential,
		1.0 / (k0 * k0),
		true);
}

/*****************************************************************************/

void PortMixedFormulation::Assemble(model::Frequency frequency)
{
	if (!(frequency.hz > 0.0))
	{
		throw std::invalid_argument("frequency must be positive");
	}
	if (!cache.Ready())
	{
		AssembleConstant();
	}
	Combine(constants::Wavenumber(frequency.hz));
}

/*****************************************************************************/

bool PortMixedFormulation::DependsOnFrequency() const
{
	return true;
}

/*****************************************************************************/

const OperatorCache &PortMixedFormulation::Cache() const
{
	return cache;
}

/*****************************************************************************/

std::string_view PortMixedFormulation::Name() const
{
	return "mixed";
}

/*****************************************************************************/

OperatorLayout PortMixedFormulation::Layout() const
{
	OperatorLayout layout;
	layout.transverse = space->Nedelec().GetTrueVSize();
	layout.longitudinal = space->H1().GetTrueVSize();
	layout.packed_complex = false;
	return layout;
}

/*****************************************************************************/

const mfem::PetscParMatrix *PortMixedFormulation::MatrixA() const
{
	return matrix_a.get();
}

/*****************************************************************************/

const mfem::PetscParMatrix *PortMixedFormulation::MatrixB() const
{
	return matrix_b.get();
}

/*****************************************************************************/

} // namespace femem::formulation
