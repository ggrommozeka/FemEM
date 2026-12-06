/*! \file MumpsComplex.cpp
*   \brief PETSc PCLU + MUMPS on the hermitian complex block.
*/

#include "femem/solver/impl/MumpsComplex.hpp"

#include <petscksp.h>

#include <stdexcept>

namespace femem::solver
{

/*****************************************************************************/

void MumpsComplex::Solve
(
	const LinearSystem &system,
	mfem::Vector &real,
	mfem::Vector &imag
) const
{
	if (system.real == nullptr || system.imag == nullptr ||
		system.right_real == nullptr || system.right_imag == nullptr)
	{
		throw std::invalid_argument("the complex system is incomplete");
	}

	const int local = system.real->GetNumRows();
	const HYPRE_BigInt global = system.real->GetGlobalNumRows();
	const MPI_Comm comm = system.real->GetComm();

	auto complex = mfem::ComplexHypreParMatrix(
		system.real,
		system.imag,
		false,
		false,
		mfem::ComplexOperator::HERMITIAN);
	mfem::HypreParMatrix *blocked = complex.GetSystemMatrix();
	auto petsc = mfem::PetscParMatrix(blocked);

	Vec right = nullptr;
	Vec solution = nullptr;
	VecCreateMPI(comm, 2 * local, 2 * global, &right);
	{
		PetscScalar *values = nullptr;
		VecGetArray(right, &values);
		const double *right_real = system.right_real->GetData();
		const double *right_imag = system.right_imag->GetData();
		for (int index = 0; index < local; ++index)
		{
			values[index] = right_real[index];
			values[local + index] = right_imag[index];
		}
		VecRestoreArray(right, &values);
	}
	VecCreateMPI(comm, 2 * local, 2 * global, &solution);
	VecSet(solution, 0.0);

	KSP ksp = nullptr;
	KSPCreate(comm, &ksp);
	KSPSetOperators(ksp, petsc, petsc);
	KSPSetType(ksp, KSPPREONLY);
	PC preconditioner = nullptr;
	KSPGetPC(ksp, &preconditioner);
	PCSetType(preconditioner, PCLU);
	PCFactorSetMatSolverType(preconditioner, MATSOLVERMUMPS);
	KSPSetFromOptions(ksp);

	KSPSolve(ksp, right, solution);
	KSPConvergedReason reason = KSP_CONVERGED_ITERATING;
	KSPGetConvergedReason(ksp, &reason);
	if (reason < 0)
	{
		KSPDestroy(&ksp);
		VecDestroy(&solution);
		VecDestroy(&right);
		delete blocked;
		throw std::runtime_error("MUMPS did not factor the complex system");
	}

	{
		PetscScalar *values = nullptr;
		VecGetArray(solution, &values);
		real.SetSize(local);
		imag.SetSize(local);
		for (int index = 0; index < local; ++index)
		{
			real(index) = PetscRealPart(values[index]);
			imag(index) = PetscRealPart(values[local + index]);
		}
		VecRestoreArray(solution, &values);
	}

	KSPDestroy(&ksp);
	VecDestroy(&solution);
	VecDestroy(&right);
	delete blocked;
}

/*****************************************************************************/

void MumpsComplex::SolveBlocked
(
	mfem::HypreParMatrix &blocked,
	const mfem::Vector &right_hand,
	mfem::Vector &solution
) const
{
	const int local = blocked.GetNumRows();
	const MPI_Comm comm = blocked.GetComm();
	auto petsc = mfem::PetscParMatrix(&blocked);

	Vec right = nullptr;
	Vec answer = nullptr;
	VecCreateMPI(comm, local, PETSC_DECIDE, &right);
	VecCreateMPI(comm, local, PETSC_DECIDE, &answer);
	VecSet(answer, 0.0);
	{
		PetscScalar *values = nullptr;
		VecGetArray(right, &values);
		const double *data = right_hand.GetData();
		for (int index = 0; index < local; ++index)
		{
			values[index] = data[index];
		}
		VecRestoreArray(right, &values);
	}

	KSP ksp = nullptr;
	KSPCreate(comm, &ksp);
	KSPSetOperators(ksp, petsc, petsc);
	KSPSetType(ksp, KSPPREONLY);
	PC preconditioner = nullptr;
	KSPGetPC(ksp, &preconditioner);
	PCSetType(preconditioner, PCLU);
	PCFactorSetMatSolverType(preconditioner, MATSOLVERMUMPS);
	KSPSetFromOptions(ksp);
	KSPSolve(ksp, right, answer);

	KSPConvergedReason reason = KSP_CONVERGED_ITERATING;
	KSPGetConvergedReason(ksp, &reason);
	{
		PetscScalar *values = nullptr;
		VecGetArray(answer, &values);
		solution.SetSize(local);
		for (int index = 0; index < local; ++index)
		{
			solution(index) = PetscRealPart(values[index]);
		}
		VecRestoreArray(answer, &values);
	}
	KSPDestroy(&ksp);
	VecDestroy(&answer);
	VecDestroy(&right);
	if (reason < 0)
	{
		throw std::runtime_error("MUMPS did not factor the driven system");
	}
}

/*****************************************************************************/

/*****************************************************************************/

} // namespace femem::solver
