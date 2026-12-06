/*! \file PortMixedFormulation.hpp
*   \brief Mixed Nedelec + H1 port eigenproblem, lambda = gamma^2.
*
*   The block form matches the working PatternAnalysisMixed path:
*
*     A = [ St - k0^2 Teps , 0 ]
*         [ 0              , 0 ]
*     B = [ Tmu , G ]
*         [ G^T , Sz - k0^2 Tz ]
*
*   PEC rows are zeroed after the blocks are summed, including the
*   couplings G and G^T. The diagonal of an eliminated B row is 1/k0^2,
*   so the artificial eigenvalue is zero and the filter drops it.
*   A lossless problem stays on the real fast path. A nonzero loss
*   tangent is rejected in this version: the complex block path is the
*   documented next step and is not guessed here.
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

/*! \class PortMixedFormulation
*   \brief Universal port eigenproblem for homogeneous and piecewise fills.
*/
class PortMixedFormulation final : public Formulation
{
	public:

	using Parent = Formulation;

	/*! \brief Constructor.
	*   \param model markup, not owned
	*   \param space product Nedelec + H1 space, not owned
	*/
	PortMixedFormulation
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

	private:

	void Combine(double k0);

	const model::Model *model; //!< not owned
	discretization::Discretization *space; //!< not owned
	OperatorCache cache; //!< non-owning view
	mfem::Vector epsilon_values; //!< attribute-indexed epsilon_r
	mfem::Vector inv_mu_values; //!< attribute-indexed 1/mu_r
	std::unique_ptr<mfem::HypreParMatrix> stiffness;
	std::unique_ptr<mfem::HypreParMatrix> mass_epsilon;
	std::unique_ptr<mfem::HypreParMatrix> mass_mu;
	std::unique_ptr<mfem::HypreParMatrix> gradient;
	std::unique_ptr<mfem::HypreParMatrix> gradient_transpose;
	std::unique_ptr<mfem::HypreParMatrix> scalar_stiffness;
	std::unique_ptr<mfem::HypreParMatrix> scalar_mass;
	std::unique_ptr<mfem::HypreParMatrix> scalar_zero;
	std::unique_ptr<mfem::PetscParMatrix> matrix_a;
	std::unique_ptr<mfem::PetscParMatrix> matrix_b;
	mfem::Array<int> essential; //!< PEC marker
};

/*****************************************************************************/

} // namespace femem::formulation
