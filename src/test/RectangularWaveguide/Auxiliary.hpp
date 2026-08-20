/*! \file Auxiliary.hpp
*   \brief Auxiliary helper functions for rectangular waveguide tests.
*
*   Mesh construction and boundary markup, port eigenmode analysis
*   (block 2x2 real formulation, SLEPc) and S-parameter computation
*   (3D FEM with port ABC and mode projection).
*/

#pragma once

#include "mfem.hpp"

#include <array>
#include <complex>
#include <iostream>
#include <vector>

#include <petscksp.h>
#include <slepceps.h>

/*****************************************************************************/

/*! \brief Generate a rectangular waveguide mesh (tets).
*
*  Creates a uniform tetrahedral mesh centered at the origin.
*  \param size   {Lx, Ly, Lz}
*  \param step   {hx, hy, hz}
*/
inline mfem::Mesh WaveguideMeshTet
(
    std::array<double, 3> size,
    std::array<double, 3> step
)
{
    double Lx = size[0], Ly = size[1], Lz = size[2];
    double hx = step[0], hy = step[1], hz = step[2];
    int nx = std::max(1, (int)(Lx / hx));
    int ny = std::max(1, (int)(Ly / hy));
    int nz = std::max(1, (int)(Lz / hz));

    mfem::Mesh mesh = mfem::Mesh::MakeCartesian3D
    (
        nx, ny, nz, mfem::Element::TETRAHEDRON, Lx, Ly, Lz
    );

    // Shift to center at origin
    for (int i = 0; i < mesh.GetNV(); i++)
    {
        double *v = mesh.GetVertex(i);
        v[0] -= Lx / 2;
        v[1] -= Ly / 2;
        v[2] -= Lz / 2;
    }

    return mesh;
}

/*****************************************************************************/

/*! \brief Set boundary attributes for waveguide.
*
*  Attributes: 1 = port1 (z = −Lz/2), 2 = port2 (z = +Lz/2), 3 = walls.
*/
inline void WaveguideBoundsMarkup(mfem::Mesh &mesh)
{
    // Determine Lz from vertices
    double zmin = 1e30, zmax = -1e30;
    for (int i = 0; i < mesh.GetNV(); i++)
    {
        const double *v = mesh.GetVertex(i);
        zmin = std::min(zmin, v[2]);
        zmax = std::max(zmax, v[2]);
    }

    // Tolerance for floating-point comparison
    double eps = 1e-12 * (zmax - zmin);

    for (int i = 0; i < mesh.GetNBE(); i++)
    {
        mfem::Element *el = mesh.GetBdrElement(i);
        mfem::Array<int> verts;
        el->GetVertices(verts);
        bool on_zmin = true, on_zmax = true;
        for (int j = 0; j < verts.Size(); j++)
        {
            const double *v = mesh.GetVertex(verts[j]);
            if (std::abs(v[2] - zmin) > eps) on_zmin = false;
            if (std::abs(v[2] - zmax) > eps) on_zmax = false;
        }
        if (on_zmin)      el->SetAttribute(1);
        else if (on_zmax) el->SetAttribute(2);
        else              el->SetAttribute(3);
    }
}

/*****************************************************************************/

/*! \brief Generate a partially-filled rectangular waveguide mesh (tets).
*
*  Creates a uniform tetrahedral mesh centered at the origin, with two
*  volume material regions separated by the y-coordinate.
*
*  Volume attributes:
*    1 — dielectric (y ∈ [−height/2, thickness − height/2])
*    2 — air         (y ∈ [thickness − height/2, +height/2])
*
*  Boundary attributes (via WaveguideBoundsMarkup):
*    1 — port1 (z = −Lz/2), 2 — port2 (z = +Lz/2), 3 — walls
*
*  Dimensions (from OpenParEM partially-filled waveguide test):
*    width = 0.02 m, height = 0.009 m, length = 0.04 m,
*    dielectric thickness = 0.0045 m.
*/
inline mfem::Mesh PartiallyFilledWaveguideMesh
(
    std::array<double, 3> step
)
{
    double width = 0.02;
    double height = 0.009;
    double length = 0.04;
    double thickness = 0.0045;

    double hx = step[0], hy = step[1], hz = step[2];
    int nx = std::max(1, (int)(width / hx));
    int ny = std::max(1, (int)(height / hy));
    int nz = std::max(1, (int)(length / hz));

    mfem::Mesh mesh = mfem::Mesh::MakeCartesian3D
    (
        nx, ny, nz, mfem::Element::TETRAHEDRON, width, height, length
    );

    // Shift to center at origin
    for (int i = 0; i < mesh.GetNV(); i++)
    {
        double *v = mesh.GetVertex(i);
        v[0] -= width / 2;
        v[1] -= height / 2;
        v[2] -= length / 2;
    }

    // Volume attributes: 1 = dielectric, 2 = air
    double y_boundary = thickness - height / 2;
    for (int e = 0; e < mesh.GetNE(); e++)
    {
        mfem::Element *el = mesh.GetElement(e);
        mfem::Array<int> verts;
        el->GetVertices(verts);
        double y_sum = 0.0;
        for (int j = 0; j < verts.Size(); j++)
        {
            y_sum += mesh.GetVertex(verts[j])[1];
        }
        double y_centroid = y_sum / verts.Size();
        el->SetAttribute((y_centroid < y_boundary) ? 1 : 2);
    }

    return mesh;
}

/*****************************************************************************/

/*! \brief Generate a list of frequencies from start to end with given step.
*/
inline std::vector<double> LinspaceFreqs
(
    double start,
    double end,
    double step
)
{
    std::vector<double> freqs;
    for (double f = start; f <= end + 1e-12; f += step)
    {
        freqs.push_back(f);
    }
    return freqs;
}

/*****************************************************************************/

/*! \brief Compute voltage integral V = ∫ E·dl on the port.
*
*  Vertical path at x=0, y=-b/2 → +b/2, integrates Ey component
*  (per the TE10 field definition where Ey is dominant).
*  Uses point sampling via FindPoints + trapezoidal rule.
*/
inline void ComputeVoltage
(
    std::complex<double> &V,
    mfem::ParGridFunction &gf_r,
    mfem::ParGridFunction &gf_i,
    double a,
    double b,
    double z_port,
    mfem::ParMesh &pmesh
)
{
    int npts = 201;
    double dy = b / (npts - 1);
    mfem::DenseMatrix pt_mat(3, npts);
    for (int j = 0; j < npts; j++)
    {
        pt_mat(0, j) = 0.0;
        pt_mat(1, j) = -b/2 + j * dy;
        pt_mat(2, j) = z_port;
    }

    mfem::Array<int> elem_id;
    mfem::Array<mfem::IntegrationPoint> ips;
    pmesh.FindPoints(pt_mat, elem_id, ips, false);

    double Vr = 0.0, Vi = 0.0;
    for (int j = 0; j < npts; j++)
    {
        if (elem_id[j] < 0) continue;

        mfem::Vector Er, Ei;
        gf_r.GetVectorValue(elem_id[j], ips[j], Er);
        gf_i.GetVectorValue(elem_id[j], ips[j], Ei);

        double coeff = (j == 0 || j == npts - 1) ? 0.5 * dy : dy;
        if (Er.Size() >= 2)
        {
            Vr += Er[1] * coeff;
            Vi += Ei[1] * coeff;
        }
    }

    MPI_Comm comm = pmesh.GetComm();
    MPI_Allreduce(MPI_IN_PLACE, &Vr, 1, MPI_DOUBLE, MPI_SUM, comm);
    MPI_Allreduce(MPI_IN_PLACE, &Vi, 1, MPI_DOUBLE, MPI_SUM, comm);

    V = std::complex<double>(Vr, Vi);
}

/*****************************************************************************/

/*! \brief Compute Poynting flux Pz = ½ ∫ (E × H*)·ẑ dS on the port.
*
*  Uses the simplified formula (Eq. 16 from the theory doc):
*  Pz = 0.5 * conj(gamma/(j·ω·μ₀)) * ∫ |E_t|² dS
*  avoiding explicit H-field evaluation.
*/
inline void ComputePz
(
    std::complex<double> &Pz,
    mfem::ParGridFunction &gf_r,
    mfem::ParGridFunction &gf_i,
    std::complex<double> gamma,
    double freq,
    mfem::ParFiniteElementSpace &fespace,
    mfem::ParMesh &pmesh
)
{
    double MU0 = 4.0 * M_PI * 1e-7;
    double omega = 2.0 * M_PI * freq;

    // prefactor = conj(gamma / (j * omega * MU0))
    std::complex<double> j(0.0, 1.0);
    std::complex<double> pref =
        std::conj(gamma / (j * omega * MU0));

    double norm2 = 0.0;

    for (int e = 0; e < pmesh.GetNE(); e++)
    {
        mfem::ElementTransformation *tr =
            pmesh.GetElementTransformation(e);
        const mfem::FiniteElement &fe = *fespace.GetFE(e);
        int int_order = 2 * fe.GetOrder() + 3;
        const mfem::IntegrationRule &ir =
            mfem::IntRules.Get(tr->GetGeometryType(), int_order);

        for (int q = 0; q < ir.GetNPoints(); q++)
        {
            const mfem::IntegrationPoint &ip = ir.IntPoint(q);
            tr->SetIntPoint(&ip);

            mfem::Vector Er, Ei;
            gf_r.GetVectorValue(e, ip, Er);
            gf_i.GetVectorValue(e, ip, Ei);

            if (Er.Size() < 3) continue;

            double w = ip.weight * tr->Weight();
            norm2 += (Er[0]*Er[0] + Ei[0]*Ei[0]
                   +  Er[1]*Er[1] + Ei[1]*Ei[1]) * w;
        }
    }

    MPI_Comm comm = pmesh.GetComm();
    MPI_Allreduce(MPI_IN_PLACE, &norm2, 1, MPI_DOUBLE, MPI_SUM, comm);

    // Pz = 0.5 * conj(gamma / (j·ω·μ₀)) * ∫ |E_t|² dS
    Pz = 0.5 * pref * norm2;
}

/*****************************************************************************/

/*! \brief Complex eigenvalue analysis on a 2D port cross-section.
*
*  Solves curl-curl eigenproblem on port submesh using SLEPc shift-invert
*  spectral transformation around `target`.
*
*  \param[out] eigenvalues      Found eigenvalues (ne × 1)
*  \param mode                  Number of requested eigenvalues
*  \param buffer                Extra eigenvalues to help convergence
*  \param target                Target shift for shift-invert
*  \param freq                  Operating frequency (Hz)
*  \param epsilonr              Relative permittivity
*  \param tanloss               Loss tangent
*  \param waveguide_width       Width of waveguide (for kc threshold)
*  \param[out] initial_space    Eigenvectors as PetscParVectors
*  \param fespace               Port FE space
*  \param pmesh                 Port mesh
*/
inline void PatternAnalysisAll(
    std::vector<std::complex<double>> &eigenvalues,
    int mode,
    int buffer,
    double target,
    double freq,
    double epsilonr,
    double tanloss,
    double waveguide_width,
    std::vector<mfem::PetscParVector*> &initial_space,
    mfem::ParFiniteElementSpace &fespace,
    mfem::ParMesh &pmesh)
{
    MPI_Comm comm = pmesh.GetComm();
    int myrank, nranks;
    MPI_Comm_rank(comm, &myrank);
    MPI_Comm_size(comm, &nranks);

    for (auto *v : initial_space)
    {
        delete v;
    }
    initial_space.clear();

    int nlocal = fespace.GetTrueVSize();
    HYPRE_BigInt *tdof_offsets = fespace.GetTrueDofOffsets();

    mfem::Array<int> ess_bdr;
    if (pmesh.bdr_attributes.Size())
    {
        ess_bdr.SetSize(pmesh.bdr_attributes.Max());
        ess_bdr = 1;
    }

    mfem::ComplexOperator::Convention conv =
        mfem::ComplexOperator::HERMITIAN;
    mfem::ParSesquilinearForm a(&fespace, conv);
    mfem::ParSesquilinearForm b(&fespace, conv);

    mfem::ConstantCoefficient inv_mur(1.0);
    a.AddDomainIntegrator(
        new mfem::CurlCurlIntegrator(inv_mur), NULL);
    a.Assemble();
    a.real().EliminateEssentialBCDiag(ess_bdr, 1.0);
    a.imag().EliminateEssentialBCDiag(ess_bdr, 1.0);
    a.Finalize();

    mfem::ConstantCoefficient one(1.0);
    b.AddDomainIntegrator(
        new mfem::VectorFEMassIntegrator(one), nullptr);
    b.Assemble();
    mfem::Array<int> ess_tdofs;
    if (ess_bdr.Size() > 0)
    {
        fespace.GetEssentialTrueDofs(ess_bdr, ess_tdofs);
    }
    if (ess_tdofs.Size() > 0)
    {
        b.real().EliminateEssentialBCDiag(ess_bdr, 0.0);
        b.imag().EliminateEssentialBCDiag(ess_bdr, 0.0);
    }
    b.Finalize();

    mfem::HypreParMatrix *K = a.real().ParallelAssemble();
    mfem::HypreParMatrix *M = b.real().ParallelAssemble();

    mfem::PetscParMatrix pK(K);
    mfem::PetscParMatrix pM(M);

    Mat raw_K = pK;
    Mat raw_M = pM;

    Mat left_blocks[4] = {raw_K, NULL, NULL, raw_K};
    Mat pKK_raw;
    MatCreateNest(
        pmesh.GetComm(), 2, NULL, 2, NULL,
        left_blocks, &pKK_raw);

    Mat right_blocks[4] = {raw_M, NULL, NULL, raw_M};
    Mat pMM_raw;
    MatCreateNest(
        pmesh.GetComm(), 2, NULL, 2, NULL,
        right_blocks, &pMM_raw);

    mfem::PetscParMatrix *pKK =
        new mfem::PetscParMatrix(pKK_raw);
    mfem::PetscParMatrix *pMM =
        new mfem::PetscParMatrix(pMM_raw);

    int total = mode + buffer;
    mfem::Array<double> eigenvalue_r, eigenvalue_i;
    eigenvalue_r.SetSize(total);
    eigenvalue_i.SetSize(total);

    mfem::SlepcEigenSolver *eps_solver =
        new mfem::SlepcEigenSolver(pmesh.GetComm());
    eps_solver->SetNumModes(total);
    eps_solver->SetWhichEigenpairs(
        mfem::SlepcEigenSolver::TARGET_REAL);
    eps_solver->SetTarget(target);
    eps_solver->SetSpectralTransformation(
        mfem::SlepcEigenSolver::SHIFT_INVERT);
    eps_solver->SetOperators(*pKK, *pMM);

    if (!initial_space.empty())
    {
        PetscInt n = initial_space.size();
        std::vector<Vec> vecs(n);
        for (int i = 0; i < n; i++)
        {
            vecs[i] = static_cast<Vec>(
                *initial_space[i]);
        }
        EPSSetInitialSpace(
            static_cast<mfem::slepc::EPS>(*eps_solver),
            n, vecs.data());
    }

    eps_solver->Solve();

    eigenvalues.resize(total);
    for (int i = 0; i < total; i++)
    {
        eps_solver->GetEigenvalue(
            i, eigenvalue_r[i], eigenvalue_i[i]);
        eigenvalues[i] = std::complex<double>(
            eigenvalue_r[i], eigenvalue_i[i]);
    }

    HYPRE_BigInt local_tdofs =
        tdof_offsets[myrank + 1] - tdof_offsets[myrank];

    for (int i = 0; i < total; i++)
    {
        mfem::PetscParVector *pv = NULL;
        if (local_tdofs > 0)
        {
            int local_vec_size = 2 * (int)local_tdofs;
            mfem::Vector eigen_vec(local_vec_size);
            eps_solver->GetEigenvector(i, eigen_vec);
            pv = new mfem::PetscParVector(
                pmesh.GetComm(), eigen_vec, true);
        }
        else
        {
            pv = new mfem::PetscParVector(
                pmesh.GetComm(), tdof_offsets[nranks], tdof_offsets);
        }
        initial_space.push_back(pv);
    }

    delete eps_solver;
    delete pKK;
    delete pMM;
    delete K;
    delete M;
}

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
