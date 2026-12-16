/*! \file SlepcShiftInvert.cpp
*   \brief Shift-invert SLEPc, one real eigenvector per pair.
*/

#include "femem/solver/impl/SlepcShiftInvert.hpp"

#include <slepceps.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace femem::solver
{

namespace
{

/*****************************************************************************/

/*! \brief Replace SLEPc's random start with a vector of the global index.
*   \param solver solver whose operators are already set
*   \param matrix operator that owns the unknown layout
*
*   The default start is a PETSc random draw. That draw is not part of the
*   discrete problem: it changes the sign of a real eigenvector and, near
*   the convergence tolerance, how many pairs come back. A fixed vector
*   makes one port repeatable. It does not align the two ports, because
*   their dof numberings differ; the phase moment does that.
*/
void UseFixedStart
(
	mfem::SlepcEigenSolver &solver,
	const mfem::PetscParMatrix &matrix
)
{
	auto initial = mfem::PetscParVector(matrix, false, true);
	initial = 0.0;
	Vec raw = static_cast<Vec>(initial);
	PetscInt start = 0;
	PetscInt end = 0;
	if (VecGetOwnershipRange(raw, &start, &end))
	{
		throw std::runtime_error("SLEPc start vector has no ownership range");
	}
	for (PetscInt index = start; index < end; ++index)
	{
		const double angle = 0.17 * static_cast<double>(index + 1);
		initial(static_cast<int>(index - start)) = std::sin(angle);
	}
	if (EPSSetInitialSpace(static_cast<mfem::slepc::EPS>(solver), 1, &raw))
	{
		throw std::runtime_error("SLEPc rejected the fixed initial space");
	}
}

/*****************************************************************************/

} // namespace

/*****************************************************************************/

std::vector<EigenPair> SlepcShiftInvert::Solve
(
	const formulation::Formulation &form,
	const EigenRequest &request
) const
{
	const auto *matrix_a = form.MatrixA();
	const auto *matrix_b = form.MatrixB();
	if (matrix_a == nullptr || matrix_b == nullptr)
	{
		throw std::logic_error("the formulation has no assembled eigenproblem");
	}
	if (request.modes < 1)
	{
		throw std::invalid_argument("the eigen request needs at least one mode");
	}

	const int total = request.modes + std::max(request.buffer, 0);
	auto solver = mfem::SlepcEigenSolver(MPI_COMM_WORLD);
	solver.SetNumModes(total);
	solver.SetTol(1.0e-10);
	if (request.smallest_real)
	{
		solver.SetWhichEigenpairs(mfem::SlepcEigenSolver::SMALLEST_REAL);
	}
	else
	{
		solver.SetWhichEigenpairs(mfem::SlepcEigenSolver::TARGET_REAL);
		solver.SetTarget(request.target);
		solver.SetSpectralTransformation(
			mfem::SlepcEigenSolver::SHIFT_INVERT);
	}
	solver.SetOperators(*matrix_a, *matrix_b);
	UseFixedStart(solver, *matrix_a);
	solver.Solve();

	const int converged = std::min(total, solver.GetNumConverged());
	const int height = matrix_a->Height();
	auto pairs = std::vector<EigenPair>{};
	pairs.reserve(static_cast<std::size_t>(converged));
	for (int index = 0; index < converged; ++index)
	{
		double real_eigenvalue = 0.0;
		double imag_eigenvalue = 0.0;
		solver.GetEigenvalue(
			static_cast<unsigned int>(index),
			real_eigenvalue,
			imag_eigenvalue);

		auto vector = mfem::Vector(height);
		// One vector. The two-argument GetEigenvector is unsafe on MFEM 4.9.
		solver.GetEigenvector(static_cast<unsigned int>(index), vector);

		EigenPair pair;
		pair.lambda = {real_eigenvalue, imag_eigenvalue};
		pair.real.assign(vector.GetData(), vector.GetData() + height);
		pair.imag.assign(static_cast<std::size_t>(height), 0.0);

		auto relative = PetscReal{0.0};
		const PetscErrorCode error = EPSComputeError(
			static_cast<mfem::slepc::EPS>(solver),
			index,
			EPS_ERROR_RELATIVE,
			&relative);
		pair.residual = error ? 0.0 : static_cast<double>(relative);
		pairs.push_back(std::move(pair));
	}
	return pairs;
}

/*****************************************************************************/

} // namespace femem::solver
