/*! \file Formulation.hpp
*   \brief Discrete operators of one electromagnetic problem.
*
*   AssembleConstant builds the blocks that do not depend on frequency.
*   Assemble combines them with k0(f)^2. The generalized pair that SLEPc
*   sees is exposed here so one strategy serves every formulation. Those
*   accessors are the working extension of the architecture sketch: the
*   cache holds only the constant blocks, and the strategy must not
*   re-implement each combination.
*/

#pragma once

#include "femem/formulation/OperatorCache.hpp"
#include "femem/model/Model.hpp"

#include "mfem.hpp"

#include <string_view>

namespace femem::formulation
{

/*****************************************************************************/

/*! \struct OperatorLayout
*   \brief Local true-dof layout of one eigenpair.
*/
struct OperatorLayout
{
	int transverse = 0; //!< local Nedelec true dofs
	int longitudinal = 0; //!< local H1 true dofs, zero for cutoff
	bool packed_complex = false; //!< hermitian embedding [real | imag]
};

/*****************************************************************************/

/*! \class Formulation
*   \brief Assembles a generalized eigenproblem or a driven system.
*/
class Formulation
{
	public:

	/*! \brief Destructor. */
	virtual ~Formulation() = default;

	/*! \brief Assemble frequency-independent blocks once. */
	virtual void AssembleConstant() = 0;

	/*! \brief Combine the cached blocks at one frequency.
	*   \param frequency operating frequency
	*/
	virtual void Assemble(model::Frequency frequency) = 0;

	/*! \brief True when the eigenproblem itself changes with frequency.
	*
	*   The cutoff curl-curl problem does not. The mixed problem does,
	*   through k0^2, even when the material is constant.
	*/
	virtual bool DependsOnFrequency() const = 0;

	/*! \brief Constant blocks. */
	virtual const OperatorCache &Cache() const = 0;

	/*! \brief Short name stored on the spectrum: "cutoff" or "mixed". */
	virtual std::string_view Name() const = 0;

	/*! \brief How to split an eigenvector into Et and Ez. */
	virtual OperatorLayout Layout() const = 0;

	/*! \brief Left-hand operator of A x = lambda B x. Not owned by the caller. */
	virtual const mfem::PetscParMatrix *MatrixA() const = 0;

	/*! \brief Right-hand operator of A x = lambda B x. Not owned by the caller. */
	virtual const mfem::PetscParMatrix *MatrixB() const = 0;

	/*! \brief Relative permittivity of a homogeneous cutoff fill.
	*
	*   The mixed formulation leaves the default. Gamma(f) of the cutoff
	*   problem reads this value; it is not baked into the matrix.
	*/
	virtual double HomogeneousEpsilon() const
	{
		return 1.0;
	}

	/*! \brief Relative permeability of a homogeneous cutoff fill. */
	virtual double HomogeneousMu() const
	{
		return 1.0;
	}
};

/*****************************************************************************/

} // namespace femem::formulation
