/*! \file MumpsComplex.hpp
*   \brief One complex direct solve: PETSc preonly, PCLU, MUMPS.
*
*   The matrix is the hermitian block [Ar, -Ai; Ai, Ar]. This is the
*   linear strategy the driven solver will use. The iterative strategy
*   is a different class and is not in this version.
*/

#pragma once

#include "mfem.hpp"

namespace femem::solver
{

/*****************************************************************************/

/*! \struct LinearSystem
*   \brief Real and imaginary blocks of one complex system.
*
*   The matrices and vectors are not owned.
*/
struct LinearSystem
{
	mfem::HypreParMatrix *real = nullptr; //!< Ar
	mfem::HypreParMatrix *imag = nullptr; //!< Ai
	const mfem::HypreParVector *right_real = nullptr; //!< real right-hand side
	const mfem::HypreParVector *right_imag = nullptr; //!< imaginary right-hand side
};

/*****************************************************************************/

/*! \class MumpsComplex
*   \brief Factor and solve one complex system with MUMPS.
*/
class MumpsComplex final
{
	public:

	/*! \brief Solve the system.
	*   \param system blocks and right-hand side, not owned
	*   \param real real part of the solution, true dofs
	*   \param imag imaginary part of the solution, true dofs
	*/
	void Solve
	(
		const LinearSystem &system,
		mfem::Vector &real,
		mfem::Vector &imag
	) const;

	/*! \brief Solve a matrix that is already the hermitian 2N block.
	*   \param blocked system matrix, not owned
	*   \param right_hand right-hand side in the same layout
	*   \param solution solution in the same layout
	*/
	void SolveBlocked
	(
		mfem::HypreParMatrix &blocked,
		const mfem::Vector &right_hand,
		mfem::Vector &solution
	) const;
};

/*****************************************************************************/

} // namespace femem::solver
