/*! \file Auxiliary.hpp
*   \brief S-parameter computation utilities for rectangular waveguide.
*
*   Implements the 3D FEM assembly (curl-curl + port ABC), excitation RHS,
*   block 2x2 PETSc solve, and mode projection for S-parameter extraction.
*   Uses power-wave normalization: S_ij = ⟨E_port_j, E_mode_j⟩/⟨E_mode_j, E_mode_j⟩.
*/

#pragma once

#include "mfem.hpp"

#include <complex>
#include <iostream>
#include <vector>

#include <petscksp.h>

/*****************************************************************************/

/*****************************************************************************/

/*! \brief Build complex 3D FEM matrix for waveguide simulation.
*
*  Total-field formulation: solves for E_total with ABC only at the
*  NON-DRIVING port. The driving port uses essential BC (E_total = E_inc).
*
*  Assembles the sesquilinear form:
*    Re: CurlCurl(1/μᵣ) − k₀²·VectorFEMass(εᵣ) (volume only)
*    Im: β·Mass_boundary on ABC_PORT only
*        (OpenParEM-style: ABC absorbs outgoing total field)
*
*  PEC walls and driving port have essential BC via FormLinearSystem.
*
*  \param[out] a          Assembled sesquilinear form (not BC-eliminated)
*  \param fespace         3D finite element space
*  \param k0              Free-space wavenumber
*  \param epsilonr        Relative permittivity
*  \param beta            Propagation constant of the dominant mode
*  \param abc_attr        Boundary attribute of the ABC port (non-driving)
*/
inline void Build3DSystem
(
    mfem::ParSesquilinearForm &a,
    mfem::ParFiniteElementSpace &fespace,
    double k0,
    double epsilonr,
    double beta,
    int abc_attr
)
{
    mfem::ConstantCoefficient inv_mur(1.0);
    a.AddDomainIntegrator(
        new mfem::CurlCurlIntegrator(inv_mur), NULL);

    mfem::ConstantCoefficient neg_k0sq_epsr(-k0 * k0 * epsilonr);
    a.AddDomainIntegrator(
        new mfem::VectorFEMassIntegrator(neg_k0sq_epsr), NULL);

    // ABC only on the non-driving port (absorbs outgoing total field)
    mfem::ConstantCoefficient abc_coeff(beta);
    mfem::Array<int> abc_attr_arr(1);
    abc_attr_arr[0] = abc_attr;

    a.AddBoundaryIntegrator(
        NULL,
        new mfem::VectorFEMassIntegrator(abc_coeff),
        abc_attr_arr);

    a.Assemble();
    a.real().Finalize();
    a.imag().Finalize();
}

/*****************************************************************************/

/*! \brief Solve the 2×2 block system with PETSc + MUMPS direct solver.
*
*  System (block real representation):
*    [Ar  -Ai] [Er]   [b_r]
*    [Ai   Ar] [Ei] = [b_i]
*
*  \param[out] sol_r      Real part of solution (true DOFs)
*  \param[out] sol_i      Imaginary part of solution (true DOFs)
*  \param A_re            Real part matrix (essential BC pre-applied)
*  \param A_im            Imaginary part matrix
*  \param rhs_r           Real part of RHS (true DOFs)
*  \param rhs_i           Imaginary part of RHS (true DOFs)
*  \param comm            MPI communicator
*/
inline void SolveBlockSystem
(
    mfem::Vector &sol_r,
    mfem::Vector &sol_i,
    mfem::HypreParMatrix &A_re,
    mfem::HypreParMatrix &A_im,
    const mfem::HypreParVector &rhs_r,
    const mfem::HypreParVector &rhs_i,
    MPI_Comm comm
)
{
    int nlocal = A_re.GetNumRows();
    HYPRE_BigInt nglobal = A_re.GetGlobalNumRows();

    // Build combined 2N×2N system matrix via ComplexHypreParMatrix
    mfem::ComplexHypreParMatrix A_complex(
        &A_re, &A_im, false, false,
        mfem::ComplexOperator::HERMITIAN);

    mfem::HypreParMatrix *A_sys = A_complex.GetSystemMatrix();

    // Convert to PETSc and solve with MUMPS
    mfem::PetscParMatrix pA_sys(A_sys);

    // Combined RHS vector [br; bi]
    Vec b;
    VecCreateMPI(comm, 2 * nlocal, 2 * nglobal, &b);
    {
        PetscScalar *b_arr;
        VecGetArray(b, &b_arr);
        const double *rr = rhs_r.GetData();
        const double *ri = rhs_i.GetData();
        for (int i = 0; i < nlocal; i++)
        {
            b_arr[i] = rr[i];
            b_arr[nlocal + i] = ri[i];
        }
        VecRestoreArray(b, &b_arr);
    }

    // Solution vector
    Vec x;
    VecCreateMPI(comm, 2 * nlocal, 2 * nglobal, &x);
    VecSet(x, 0.0);

    // Solve with MUMPS direct solver
    KSP ksp;
    KSPCreate(comm, &ksp);
    KSPSetOperators(ksp, pA_sys, pA_sys);
    KSPSetType(ksp, KSPPREONLY);
    PC pc;
    KSPGetPC(ksp, &pc);
    PCSetType(pc, PCLU);
    PCFactorSetMatSolverType(pc, MATSOLVERMUMPS);
    KSPSetFromOptions(ksp);

    KSPConvergedReason reason = KSP_CONVERGED_ITERATING;
    KSPSolve(ksp, b, x);
    KSPGetConvergedReason(ksp, &reason);
    if (reason < 0)
    {
        mfem::out << "WARNING: KSP did not converge, reason = "
                  << reason << std::endl;
    }

    // Extract real and imaginary parts
    {
        PetscScalar *x_arr;
        VecGetArray(x, &x_arr);
        sol_r.SetSize(nlocal);
        sol_i.SetSize(nlocal);
        for (int i = 0; i < nlocal; i++)
        {
            sol_r[i] = PetscRealPart(x_arr[i]);
            sol_i[i] = PetscRealPart(x_arr[nlocal + i]);
        }
        VecRestoreArray(x, &x_arr);
    }

    KSPDestroy(&ksp);
    VecDestroy(&x);
    VecDestroy(&b);
    delete A_sys;
}

/*****************************************************************************/

/*! \brief Project total field onto a port mode.
*
*  Computes: amp = ⟨E, E_mode⟩ / ⟨E_mode, E_mode⟩
*  where ⟨a, b⟩ = ∫ a·conj(b) dS on the port surface.
*
*  Uses quadrature integration on the port submesh.
*
*  \param er           Real part of total field on port submesh
*  \param ei           Imaginary part of total field on port submesh
*  \param mode_r       Real part of mode field on port submesh
*  \param mode_i       Imaginary part of mode field on port submesh
*  \param fespace      FE space on port submesh
*  \param port_mesh    Port submesh
*  \return Complex amplitude of total field along the mode
*/
inline std::complex<double> ProjectOnPortMode
(
    const mfem::ParGridFunction &er,
    const mfem::ParGridFunction &ei,
    const mfem::ParGridFunction &mode_r,
    const mfem::ParGridFunction &mode_i,
    mfem::ParFiniteElementSpace &fespace,
    mfem::ParMesh &port_mesh
)
{
    std::complex<double> numerator(0.0, 0.0);
    double denominator = 0.0;

    for (int e = 0; e < port_mesh.GetNE(); e++)
    {
        mfem::ElementTransformation *tr =
            port_mesh.GetElementTransformation(e);
        const mfem::FiniteElement &fe = *fespace.GetFE(e);
        int int_order = 2 * fe.GetOrder() + 3;
        const mfem::IntegrationRule &ir =
            mfem::IntRules.Get(tr->GetGeometryType(), int_order);

        for (int q = 0; q < ir.GetNPoints(); q++)
        {
            const mfem::IntegrationPoint &ip = ir.IntPoint(q);
            tr->SetIntPoint(&ip);

            mfem::Vector Er, Ei, Emr, Emi;
            er.GetVectorValue(e, ip, Er);
            ei.GetVectorValue(e, ip, Ei);
            mode_r.GetVectorValue(e, ip, Emr);
            mode_i.GetVectorValue(e, ip, Emi);

            int vdim = Er.Size();
            double w = ip.weight * tr->Weight();

            double n_re = 0.0, n_im = 0.0;
            double den = 0.0;
            for (int d = 0; d < vdim; d++)
            {
                n_re += Er[d] * Emr[d] + Ei[d] * Emi[d];
                n_im += Ei[d] * Emr[d] - Er[d] * Emi[d];
                den += Emr[d] * Emr[d] + Emi[d] * Emi[d];
            }
            numerator += std::complex<double>(n_re, n_im) * w;
            denominator += den * w;
        }
    }

    double num_re = numerator.real();
    double num_im = numerator.imag();
    double den = denominator;

    MPI_Comm comm = port_mesh.GetComm();
    MPI_Allreduce(MPI_IN_PLACE, &num_re, 1, MPI_DOUBLE,
                  MPI_SUM, comm);
    MPI_Allreduce(MPI_IN_PLACE, &num_im, 1, MPI_DOUBLE,
                  MPI_SUM, comm);
    MPI_Allreduce(MPI_IN_PLACE, &den, 1, MPI_DOUBLE,
                  MPI_SUM, comm);

    if (den > 0.0)
    {
        return std::complex<double>(num_re / den, num_im / den);
    }
    return std::complex<double>(0.0, 0.0);
}

/*****************************************************************************/

/*! \brief Compute TE10 propagation constant.
*
*  γ = j·√(k₀² − kc²) for k₀ > kc (propagating)
*  γ = √(kc² − k₀²) for k₀ < kc (evanescent)
*/
inline std::complex<double> TE10_gamma(double k0, double kc2)
{
    double val = k0 * k0 - kc2;
    if (val >= 0.0)
    {
        return std::complex<double>(0.0, std::sqrt(val));
    }
    return std::complex<double>(std::sqrt(-val), 0.0);
}

/*****************************************************************************/
