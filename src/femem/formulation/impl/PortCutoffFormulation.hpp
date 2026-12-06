/*! \file PortCutoffFormulation.hpp
*   \brief Geometric curl-curl eigenproblem on a homogeneous port.
*
*   rot rot Et = kc^2 Et. The mass coefficient is 1. Homogeneous
*   permittivity and permeability stay out of the matrix and enter only
*   the algebraic map gamma(f). One factorization then covers a sweep.
*   A piecewise material is rejected.
*/

#pragma once

#include "femem/discretization/Discretization.hpp"
#include "femem/formulation/Formulation.hpp"
#include "femem/model/Model.hpp"

#include <memory>
#include <string_view>

namespace femem::formulation
{

/*****************************************************************************/

/*! \class PortCutoffFormulation
*   \brief Cutoff eigenproblem for a hollow, homogeneously filled port.
*/
class PortCutoffFormulation final : public Formulation
{
	public:

	using Parent = Formulation;

	/*! \brief Constructor.
	*   \param model markup, not owned
	*   \param space Nedelec space, not owned
	*/
	PortCutoffFormulation
	(
		const model::Model &model,
		discretization::Discretization &space
	);

	void AssembleConstant() override;

	void Assemble(model::Frequency frequency) override;

	bool DependsOnFrequency() const override;

	const OperatorCache &Cache() const override;

	std::string_view Name() const override;

	OperatorLayout Layout() const override;

	const mfem::PetscParMatrix *MatrixA() const override;

	const mfem::PetscParMatrix *MatrixB() const override;

	double HomogeneousEpsilon() const override;

	double HomogeneousMu() const override;

	private:

	const model::Model *model; //!< not owned
	discretization::Discretization *space; //!< not owned
	double epsilon_r = 1.0; //!< homogeneous fill
	double mu_r = 1.0; //!< homogeneous fill
	OperatorCache cache; //!< non-owning view
	std::unique_ptr<mfem::HypreParMatrix> stiffness;
	std::unique_ptr<mfem::HypreParMatrix> mass;
	std::unique_ptr<mfem::PetscParMatrix> matrix_a;
	std::unique_ptr<mfem::PetscParMatrix> matrix_b;
	bool combined = false; //!< petsc pair has been built
};

/*****************************************************************************/

} // namespace femem::formulation
