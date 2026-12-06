/*! \file PortCutoffFormulation.cpp
*   \brief Geometric curl-curl operator, one real matrix pair.
*/

#include "femem/formulation/impl/PortCutoffFormulation.hpp"
#include "femem/formulation/impl/PortForm.hpp"

#include <stdexcept>

namespace femem::formulation
{

/*****************************************************************************/

PortCutoffFormulation::PortCutoffFormulation
(
	const model::Model &model_,
	discretization::Discretization &space_
)
:
model(&model_),
space(&space_)
{
	if (!space->HasNedelec())
	{
		throw std::invalid_argument("cutoff formulation needs a Nedelec space");
	}
}

/*****************************************************************************/

void PortCutoffFormulation::AssembleConstant()
{
	if (!HomogeneousLossless(*model, epsilon_r, mu_r))
	{
		throw std::invalid_argument(
			"the cutoff formulation needs one lossless homogeneous fill; "
			"a piecewise cross-section uses the mixed formulation");
	}

	auto &finite = space->Nedelec();
	auto essential = mfem::Array<int>{};
	MarkElectricWalls(*model, space->Mesh(), essential);

	auto one = mfem::ConstantCoefficient(1.0);
	auto stiffness_form = mfem::ParBilinearForm(&finite);
	stiffness_form.AddDomainIntegrator(new mfem::CurlCurlIntegrator(one));
	stiffness_form.Assemble();
	if (essential.Size() > 0)
	{
		stiffness_form.EliminateEssentialBCDiag(essential, 1.0);
	}
	stiffness_form.Finalize();
	stiffness.reset(stiffness_form.ParallelAssemble());

	auto mass_form = mfem::ParBilinearForm(&finite);
	mass_form.AddDomainIntegrator(new mfem::VectorFEMassIntegrator(one));
	mass_form.Assemble();
	if (essential.Size() > 0)
	{
		mass_form.EliminateEssentialBCDiag(essential, 0.0);
	}
	mass_form.Finalize();
	mass.reset(mass_form.ParallelAssemble());

	cache.Reset(
		stiffness.get(), nullptr, nullptr, nullptr, nullptr, nullptr, true);
	combined = false;
	matrix_a.reset();
	matrix_b.reset();
}

/*****************************************************************************/

void PortCutoffFormulation::Assemble(model::Frequency)
{
	if (!cache.Ready())
	{
		AssembleConstant();
	}
	if (combined)
	{
		return;
	}

	// Real generalized problem. Doubling into [K 0; 0 K] duplicates every
	// eigenpair and makes the nest own the same Mat twice, which PETSc then
	// frees twice. One real matrix is the cutoff operator.
	matrix_a = std::make_unique<mfem::PetscParMatrix>(stiffness.get());
	matrix_b = std::make_unique<mfem::PetscParMatrix>(mass.get());
	combined = true;
}

/*****************************************************************************/

bool PortCutoffFormulation::DependsOnFrequency() const
{
	return false;
}

/*****************************************************************************/

const OperatorCache &PortCutoffFormulation::Cache() const
{
	return cache;
}

/*****************************************************************************/

std::string_view PortCutoffFormulation::Name() const
{
	return "cutoff";
}

/*****************************************************************************/

OperatorLayout PortCutoffFormulation::Layout() const
{
	OperatorLayout layout;
	layout.transverse = space->Nedelec().GetTrueVSize();
	layout.longitudinal = 0;
	layout.packed_complex = false;
	return layout;
}

/*****************************************************************************/

const mfem::PetscParMatrix *PortCutoffFormulation::MatrixA() const
{
	return matrix_a.get();
}

/*****************************************************************************/

const mfem::PetscParMatrix *PortCutoffFormulation::MatrixB() const
{
	return matrix_b.get();
}

/*****************************************************************************/

double PortCutoffFormulation::HomogeneousEpsilon() const
{
	return epsilon_r;
}

/*****************************************************************************/

double PortCutoffFormulation::HomogeneousMu() const
{
	return mu_r;
}

/*****************************************************************************/

} // namespace femem::formulation
