/*! \file rectangular_waveguide_te10_sweep.cpp
*   \brief S-parameter frequency sweep (WR-90 / X-band, TE10).
*
*   Computes the 2×2 S-matrix over a frequency range via 3D FEM with port
*   ABC and mode projection. The CSV with results and the plots are written
*   into the folder of this test.
*/

#include "../Auxiliary.hpp"

#include <array>
#include <complex>
#include <cstdlib>
#include <fstream>
#include <memory>
#include <vector>

#include <gtest/gtest.h>
#include <mfem.hpp>
#include <mpi.h>
#include <slepc.h>

using namespace mfem;

/*****************************************************************************/

TEST(Sparam, RectangularWaveguide_TE10_Sweep)
{
    MFEMInitializeSlepc();

    MPI_Comm comm = MPI_COMM_WORLD;
    int rank;
    MPI_Comm_rank(comm, &rank);

    // ── Parameters ──────────────────────────────────────────────────────────
    const int order = 1;
    const int nev = 3;
    const int buffer = 5;

    const double MU0 = 4.0 * M_PI * 1e-7;
    const double EPSILON0 = 8.854187817e-12;
    const double K0 = 2.0 * M_PI * std::sqrt(MU0 * EPSILON0);
    const double epsilonr = 1.0;
    const double tanloss = 0.0;

    const double wg_a = 0.02286;
    const double wg_b = 0.01016;
    const double wg_L = 0.04;

    const std::array<double, 3> waveguide_size = {wg_a, wg_b, wg_L};
    const std::array<double, 3> waveguide_step = {0.002, 0.002, 0.002};

    if (rank == 0)
    {
        std::cout << "\n=== S-Parameter Sweep: WR-90 TE10 ===\n"
                  << "a x b = " << wg_a << " x " << wg_b << " m\n"
                  << "L = " << wg_L << " m\n" << std::endl;
    }

    // ── Mesh ────────────────────────────────────────────────────────────────
    Mesh mesh = WaveguideMeshTet(waveguide_size, waveguide_step);
    WaveguideBoundsMarkup(mesh);

    ParMesh *pmesh = new ParMesh(comm, mesh);

    FiniteElementCollection *fec =
        new ND_FECollection(order, pmesh->Dimension());
    ParFiniteElementSpace *fespace =
        new ParFiniteElementSpace(pmesh, fec);

    HYPRE_BigInt total_dofs = fespace->GlobalTrueVSize();
    if (rank == 0)
    {
        std::cout << "3D mesh DOFs: " << total_dofs << std::endl;
    }

    // ── Port submeshes ──────────────────────────────────────────────────────
    Array<int> port1_attr(1);
    port1_attr[0] = 1;
    Array<int> port2_attr(1);
    port2_attr[0] = 2;

    ParSubMesh pmesh_port1 =
        ParSubMesh::CreateFromBoundary(*pmesh, port1_attr);
    ParSubMesh pmesh_port2 =
        ParSubMesh::CreateFromBoundary(*pmesh, port2_attr);

    ParFiniteElementSpace fespace_port1(&pmesh_port1, fec);
    ParFiniteElementSpace fespace_port2(&pmesh_port2, fec);

    // ── TE10 mode fields on both ports (compute once at center freq) ───────
    double kc2_ana = M_PI * M_PI / (wg_a * wg_a);
    double kc2_threshold = kc2_ana * 0.01;
    double center_freq = 10e9;

    std::vector<std::complex<double>> eigvals1;
    std::vector<PetscParVector*> initial_space1;
    PatternAnalysisAll(
        eigvals1, nev, buffer, kc2_ana,
        center_freq, epsilonr, tanloss, wg_a,
        initial_space1, fespace_port1, pmesh_port1);

    int best_idx1 = -1;
    double best_dist1 = 1e30;
    for (int i = 0; i < (int)eigvals1.size(); i++)
    {
        double re = eigvals1[i].real();
        if (std::abs(re) < kc2_threshold) continue;
        double dist = std::abs(re - kc2_ana);
        if (dist < best_dist1) { best_dist1 = dist; best_idx1 = i; }
    }
    ASSERT_TRUE(best_idx1 >= 0);

    PetscParVector *ev1 = initial_space1[best_idx1];
    Vec petsc_vec1 = static_cast<Vec>(*ev1);
    PetscScalar *array1;
    VecGetArray(petsc_vec1, &array1);
    int N1 = fespace_port1.GetTrueVSize();
    Vector true_r1(N1), true_i1(N1);
    for (int j = 0; j < N1; j++)
    {
        true_r1[j] = array1[j];
        true_i1[j] = array1[N1 + j];
    }
    VecRestoreArray(petsc_vec1, &array1);

    ParGridFunction x_port1_r(&fespace_port1);
    ParGridFunction x_port1_i(&fespace_port1);
    x_port1_r = 0.0; x_port1_i = 0.0;
    x_port1_r.SetFromTrueDofs(true_r1);
    x_port1_i.SetFromTrueDofs(true_i1);

    double kc2_num = eigvals1[best_idx1].real();

    std::vector<std::complex<double>> eigvals2;
    std::vector<PetscParVector*> initial_space2;
    PatternAnalysisAll(
        eigvals2, nev, buffer, kc2_ana,
        center_freq, epsilonr, tanloss, wg_a,
        initial_space2, fespace_port2, pmesh_port2);

    int best_idx2 = -1;
    double best_dist2 = 1e30;
    for (int i = 0; i < (int)eigvals2.size(); i++)
    {
        double re = eigvals2[i].real();
        if (std::abs(re) < kc2_threshold) continue;
        double dist = std::abs(re - kc2_ana);
        if (dist < best_dist2) { best_dist2 = dist; best_idx2 = i; }
    }
    ASSERT_TRUE(best_idx2 >= 0);

    PetscParVector *ev2 = initial_space2[best_idx2];
    Vec petsc_vec2 = static_cast<Vec>(*ev2);
    PetscScalar *array2;
    VecGetArray(petsc_vec2, &array2);
    int N2 = fespace_port2.GetTrueVSize();
    Vector true_r2(N2), true_i2(N2);
    for (int j = 0; j < N2; j++)
    {
        true_r2[j] = array2[j];
        true_i2[j] = array2[N2 + j];
    }
    VecRestoreArray(petsc_vec2, &array2);

    ParGridFunction x_port2_r(&fespace_port2);
    ParGridFunction x_port2_i(&fespace_port2);
    x_port2_r = 0.0; x_port2_i = 0.0;
    x_port2_r.SetFromTrueDofs(true_r2);
    x_port2_i.SetFromTrueDofs(true_i2);

    if (rank == 0)
    {
        std::cout << "kc2(TE10) = " << kc2_num
                  << " (err = " << std::abs(kc2_num - kc2_ana) / kc2_ana << ")\n"
                  << std::endl;
    }

    for (auto *v : initial_space1) delete v;
    for (auto *v : initial_space2) delete v;

    // ── Transfer mode fields to 3D mesh ─────────────────────────────────────
    ParGridFunction mode1_r_3d(fespace);
    ParGridFunction mode1_i_3d(fespace);
    ParGridFunction mode2_r_3d(fespace);
    ParGridFunction mode2_i_3d(fespace);
    mode1_r_3d = 0.0; mode1_i_3d = 0.0;
    mode2_r_3d = 0.0; mode2_i_3d = 0.0;
    ParSubMesh::Transfer(x_port1_r, mode1_r_3d);
    ParSubMesh::Transfer(x_port1_i, mode1_i_3d);
    ParSubMesh::Transfer(x_port2_r, mode2_r_3d);
    ParSubMesh::Transfer(x_port2_i, mode2_i_3d);

    // ── Frequency sweep ─────────────────────────────────────────────────────
    std::vector<double> freqs = LinspaceFreqs(4e9, 15e9, 0.25e9);

    std::string csv_path =
        std::string(TEST_SOURCE_DIR) + "/WR90_sparam_results.csv";
    std::ofstream csv(csv_path);
    csv << "freq_GHz,"
        << "S11_real,S11_imag,"
        << "S12_real,S12_imag,"
        << "S21_real,S21_imag,"
        << "S22_real,S22_imag\n";

    for (double freq : freqs)
    {
        double k0 = freq * K0;
        double beta = (k0 * k0 > kc2_num)
            ? std::sqrt(k0 * k0 - kc2_num) : 0.0;

        // ── Solve total-field for both drive ports ──────────────────────────
        auto solve_drive =
            [&](int drive_attr,
                int abc_attr,
                ParGridFunction &drv_mode_r,
                ParGridFunction &drv_mode_i,
                std::complex<double> &S_drive,
                std::complex<double> &S_other)
        {
            ParSesquilinearForm par_a(fespace, ComplexOperator::HERMITIAN);
            Build3DSystem(par_a, *fespace, k0, epsilonr, beta, abc_attr);

            Array<int> ess_bdr(pmesh->bdr_attributes.Max());
            ess_bdr = 0;
            ess_bdr[drive_attr - 1] = 1;
            ess_bdr[2] = 1;

            Array<int> ess_tdofs;
            fespace->GetEssentialTrueDofs(ess_bdr, ess_tdofs);

            Vector x(2 * fespace->GetVSize());
            for (int i = 0; i < fespace->GetVSize(); i++)
            {
                x(i) = drv_mode_r(i);
                x(fespace->GetVSize() + i) = drv_mode_i(i);
            }

            ParComplexLinearForm b(fespace);
            b = 0.0;
            b.Assemble();

            OperatorHandle A_handle;
            Vector X, B;
            par_a.FormLinearSystem(ess_tdofs, x, b, A_handle, X, B, 0);

            ComplexHypreParMatrix *Ac = NULL;
            A_handle.Get(Ac);
            HypreParMatrix *Ah = Ac->GetSystemMatrix();
            PetscParMatrix pA(Ah);

            int nlocal = Ah->GetNumRows();
            Vec pB, pX;
            VecCreateMPI(comm, nlocal, PETSC_DECIDE, &pB);
            VecCreateMPI(comm, nlocal, PETSC_DECIDE, &pX);
            VecSet(pX, 0.0);

            {
                PetscScalar *arr;
                VecGetArray(pB, &arr);
                const double *bdata = B.GetData();
                for (int i = 0; i < nlocal; i++) { arr[i] = bdata[i]; }
                VecRestoreArray(pB, &arr);
            }

            KSP ksp;
            KSPCreate(comm, &ksp);
            KSPSetOperators(ksp, pA, pA);
            KSPSetType(ksp, KSPPREONLY);
            PC pc;
            KSPGetPC(ksp, &pc);
            PCSetType(pc, PCLU);
            PCFactorSetMatSolverType(pc, MATSOLVERMUMPS);
            KSPSetFromOptions(ksp);
            KSPSolve(ksp, pB, pX);
            KSPDestroy(&ksp);
            VecDestroy(&pB);

            {
                PetscScalar *arr;
                VecGetArray(pX, &arr);
                for (int i = 0; i < nlocal; i++) { X(i) = PetscRealPart(arr[i]); }
                VecRestoreArray(pX, &arr);
            }
            VecDestroy(&pX);
            delete Ah;

            par_a.RecoverFEMSolution(X, b, x);

            int vsize = fespace->GetVSize();
            ParGridFunction e_sol_r(fespace);
            ParGridFunction e_sol_i(fespace);
            e_sol_r = 0.0; e_sol_i = 0.0;
            for (int i = 0; i < vsize; i++)
            {
                e_sol_r(i) = x(i);
                e_sol_i(i) = x(vsize + i);
            }

            ParGridFunction e_p1_r(&fespace_port1);
            ParGridFunction e_p1_i(&fespace_port1);
            ParGridFunction e_p2_r(&fespace_port2);
            ParGridFunction e_p2_i(&fespace_port2);
            e_p1_r = 0.0; e_p1_i = 0.0;
            e_p2_r = 0.0; e_p2_i = 0.0;
            ParSubMesh::Transfer(e_sol_r, e_p1_r);
            ParSubMesh::Transfer(e_sol_i, e_p1_i);
            ParSubMesh::Transfer(e_sol_r, e_p2_r);
            ParSubMesh::Transfer(e_sol_i, e_p2_i);

            std::complex<double> amp1 = ProjectOnPortMode(
                e_p1_r, e_p1_i, x_port1_r, x_port1_i,
                fespace_port1, pmesh_port1);
            std::complex<double> amp2 = ProjectOnPortMode(
                e_p2_r, e_p2_i, x_port2_r, x_port2_i,
                fespace_port2, pmesh_port2);

            if (drive_attr == 1)
            {
                S_drive = amp1 - 1.0;
                S_other = amp2;
            }
            else
            {
                S_drive = amp2 - 1.0;
                S_other = amp1;
            }
        };

        std::complex<double> S11, S21;
        solve_drive(1, 2, mode1_r_3d, mode1_i_3d, S11, S21);

        std::complex<double> S12, S22;
        solve_drive(2, 1, mode2_r_3d, mode2_i_3d, S22, S12);

        csv << freq / 1e9 << ","
            << S11.real() << "," << S11.imag() << ","
            << S12.real() << "," << S12.imag() << ","
            << S21.real() << "," << S21.imag() << ","
            << S22.real() << "," << S22.imag() << "\n";
    }

    csv.close();

    if (rank == 0)
    {
        std::cout << "Saved " << csv_path << std::endl;
    }

    std::string cmd = "python3 " TEST_SCRIPTS_DIR
        "/plot_sparam.py " + csv_path;
    std::system(cmd.c_str());

    // ── Cleanup ─────────────────────────────────────────────────────────────
    delete fespace;
    delete fec;
    delete pmesh;

    MFEMFinalizeSlepc();
}

/*****************************************************************************/

/*****************************************************************************/

/*! \brief Entry point: initialises MPI, HYPRE and GoogleTest, then runs
 *         the test. Run directly, no mpirun needed.
 */
int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    Hypre::Init();

    ::testing::InitGoogleTest(&argc, argv);

    int result = RUN_ALL_TESTS();

    MPI_Finalize();

    return result;
}

/*****************************************************************************/
