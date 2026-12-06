/*! \file SlepcShiftInvert.hpp
*   \brief Shift-invert SLEPc solve of a generalized eigenproblem.
*
*   Rules carried here so they are not only in the repository notes:
*   - MPI_Init, Hypre::Init, MFEMInitializeSlepc and MFEMFinalizeSlepc
*     belong to main, once. This class does not initialize PETSc.
*   - The complex operator is the hermitian 2 by 2 block
*     [Ar, -Ai; Ai, Ar]. A lossless problem may pass a real matrix twice
*     (imaginary blocks null) or, for the mixed system, one real AIJ matrix.
*   - Nest matrices are built with MatCreateNest. MatConvert(MATSAME) from
*     nest onto nest is not used. Nest to AIJ, so that MatZeroRowsColumns
*     can see the off-diagonal couplings, is the mixed-form path.
*   - ParallelAssemble happens inside the formulation, after Finalize.
*   - MFEM 4.9 GetEigenvector with two vectors corrupts memory through
*     PlaceArray. This class reads one real vector. For a lossless real
*     matrix the imaginary part is zero. For the doubled hermitian layout
*     the imaginary part is the second half of that vector.
*/

#pragma once

#include "femem/formulation/Formulation.hpp"

#include <complex>
#include <vector>

namespace femem::solver
{

/*****************************************************************************/

/*! \struct EigenRequest
*   \brief How many modes, and where shift-invert looks.
*/
struct EigenRequest
{
	int modes = 1; //!< modes the caller wants kept after filtering
	int buffer = 5; //!< extra pairs requested from SLEPc
	double target = 0.0; //!< shift-invert target sigma
	bool smallest_real = false; //!< dominant mixed mode when beta is unknown
};

/*****************************************************************************/

/*! \struct EigenPair
*   \brief One raw eigenpair. The vector is owned here, not by SLEPc.
*/
struct EigenPair
{
	std::complex<double> lambda; //!< eigenvalue
	std::vector<double> real; //!< true dofs, or [real | imag] when packed
	std::vector<double> imag; //!< imaginary true dofs; empty when packed
	double residual = 0.0; //!< relative residual from SLEPc
};

/*****************************************************************************/

/*! \class SlepcShiftInvert
*   \brief SLEPc shift-invert on the formulation's assembled pair.
*/
class SlepcShiftInvert final
{
	public:

	/*! \brief Solve A x = lambda B x.
	*   \param form formulation after Assemble
	*   \param request mode count and target
	*   \return converged pairs, at most modes + buffer
	*/
	std::vector<EigenPair> Solve
	(
		const formulation::Formulation &form,
		const EigenRequest &request
	) const;
};

/*****************************************************************************/

} // namespace femem::solver
