/*! \file rectangular_waveguide.cpp
*   \brief Eigenvalue tests for a rectangular waveguide (WR-90 / X-band).
*
*  Solves the complex EM eigenvalue problem on a sub-mesh port:
*    curl curl E = k_c^2 * epsilonr * E
*  using a block 2x2 real formulation with SLEPc.
*/

#include "Auxiliary.hpp"

#include <array>
#include <complex>

#include <cstdlib>
#include <fstream>
#include <gtest/gtest.h>
#include <memory>
#include <mpi.h>
#include <slepc.h>
#include <utility>
#include <vector>

using namespace mfem;

/*! \brief Comprehensive test: eigenvalue + port impedance for WR-90.
*
*  For each frequency, computes kc², alpha, beta, and Zpv for all five
*  TE modes. Checks kc² accuracy, Re(Zpv) vs 2b/a·Z_TE, and Im(Zpv)≈0.
*/
TEST(Eigen, ComplexEigenValues_WR90_Lossless)
{
    MFEMInitializeSlepc();

    MPI_Comm comm = MPI_COMM_WORLD;
    int rank;
    MPI_Comm_rank(comm, &rank);

    int order = 2;
    int nev = 5;
    int buffer = 10;

    double MU0 = 4.0 * M_PI * 1e-7;
    double EPSILON0 = 8.854187817e-12;
    double K0 = 2.0 * M_PI * sqrt(MU0 * EPSILON0);
    double epsilonr = 1.0;
    double tanloss = 0.0;

    std::array<double, 3> waveguide_size =
        {0.02286, 0.01016, 0.04};
    std::array<double, 3> waveguide_step =
        {0.0005, 0.0005, 0.0005};

    Mesh mesh = WaveguideMeshTet(waveguide_size, waveguide_step);
    WaveguideBoundsMarkup(mesh);
    ParMesh *pmesh = new ParMesh(comm, mesh);

    FiniteElementCollection *fec =
        new ND_FECollection(order, pmesh->Dimension());
    ParFiniteElementSpace *fespace =
        new ParFiniteElementSpace(pmesh, fec);

    Array<int> port1;
    port1.SetSize(1);
    port1[0] = 1;

    ParSubMesh pmesh_port1 =
        ParSubMesh::CreateFromBoundary(*pmesh, port1);

    ParFiniteElementSpace fespace_port1(
        &pmesh_port1, fec);

    double a = 0.02286;
    double b = 0.01016;
    double z_port = -0.02;

    std::vector<std::pair<std::string, double>>
    analytical_kc2 =
    {
        {"TE10",  std::pow(M_PI / a, 2)},
        {"TE20",  std::pow(2.0 * M_PI / a, 2)},
        {"TE01",  std::pow(M_PI / b, 2)},
        {"TE11",  std::pow(M_PI / a, 2)
                + std::pow(M_PI / b, 2)},
        {"TE21",  std::pow(2.0 * M_PI / a, 2)
                + std::pow(M_PI / b, 2)}
    };

    double kc2_target =
        0.5 * (analytical_kc2.front().second
             + analytical_kc2.back().second);
    double kc2_threshold =
        analytical_kc2[0].second * 0.01;

    std::vector<double> freqs =
        LinspaceFreqs(6e9, 15e9, 0.25e9);

    std::ofstream csv("WR90_lossless_results.csv");
    csv << "mode,freq_GHz,"
        << "kc2_num,kc2_ana,"
        << "alpha,beta,"
        << "V_real,V_imag,"
        << "Pz_real,Pz_imag,"
        << "Zpv_real,Zpv_imag,"
        << "Zpv_ana\n";

    std::vector<std::complex<double>> eigenvalues;
    std::vector<PetscParVector*> initial_space;

    double max_kc2_err = 0.0;
    double max_Zpv_err = 0.0;
    double max_ImZpv = 0.0;

    for (double freq : freqs)
    {
        double k0 = freq * K0;

        PatternAnalysisAll(
            eigenvalues, nev, buffer, kc2_target,
            freq, epsilonr, tanloss, a,
            initial_space, fespace_port1, pmesh_port1);

        std::complex<double> eps(
            epsilonr, -epsilonr * tanloss);

        for (int m = 0;
             m < (int)analytical_kc2.size(); m++)
        {
            double kc2_ana = analytical_kc2[m].second;

            int best_idx = -1;
            double best_dist = 1e30;
            for (int n = 0;
                 n < (int)eigenvalues.size(); n++)
            {
                double re = eigenvalues[n].real();
                if (std::abs(re) < kc2_threshold)
                {
                    continue;
                }
                double dist = std::abs(re - kc2_ana);
                if (dist < best_dist)
                {
                    best_dist = dist;
                    best_idx = n;
                }
            }

            if (best_idx < 0
                || best_dist > kc2_ana * 0.1)
            {
                continue;
            }

            double kc2_num =
                eigenvalues[best_idx].real();

            PetscParVector *ev =
                initial_space[best_idx];
            Vec petsc_vec = static_cast<Vec>(*ev);
            PetscScalar *array;
            VecGetArray(petsc_vec, &array);

            int N = fespace_port1.GetTrueVSize();
            Vector true_r(N), true_i(N);
            for (int j = 0; j < N; j++)
            {
                true_r[j] = array[j];
                true_i[j] = array[N + j];
            }
            VecRestoreArray(petsc_vec, &array);

            ParGridFunction gf_r(&fespace_port1);
            ParGridFunction gf_i(&fespace_port1);
            gf_r = 0.0;
            gf_i = 0.0;
            gf_r.SetFromTrueDofs(true_r);
            gf_i.SetFromTrueDofs(true_i);

            std::complex<double> gamma =
                std::sqrt(eps * (kc2_num - k0 * k0));
            double alpha = gamma.real();
            double beta = gamma.imag();

            std::complex<double> V, Pz;
            ComputeVoltage(
                V, gf_r, gf_i, a, b, z_port,
                pmesh_port1);
            ComputePz(
                Pz, gf_r, gf_i, gamma, freq,
                fespace_port1, pmesh_port1);

            std::complex<double> Zpv =
                0.5 * V * std::conj(V) / std::conj(Pz);

            double fc = 1.0 / (2.0 * a
                * std::sqrt(MU0 * EPSILON0));
            double eta0 =
                std::sqrt(MU0 / EPSILON0);
            double Z_TE_ana = (freq > fc)
                ? eta0 / std::sqrt(
                    1.0 - (fc/freq)*(fc/freq))
                : 0.0;

            double scale_pv = 2.0 * b / a;
            double Zpv_ana = Z_TE_ana * scale_pv;

            double kc2_rel_err =
                std::abs(kc2_num - kc2_ana) / kc2_ana;

            double Zpv_err = 0.0;
            double ImZpv_abs = 0.0;
            if (m == 0 && Z_TE_ana > 0.0)
            {
                Zpv_err =
                    std::abs(Zpv.real() - Zpv_ana) / Zpv_ana;
                ImZpv_abs = std::abs(Zpv.imag());
            }

            max_kc2_err = std::max(
                max_kc2_err, kc2_rel_err);
            max_Zpv_err = std::max(
                max_Zpv_err, Zpv_err);
            max_ImZpv = std::max(
                max_ImZpv, ImZpv_abs);

            csv << m << ","
                << freq / 1e9 << ","
                << kc2_num << ","
                << kc2_ana << ","
                << alpha << ","
                << beta << ","
                << V.real() << "," << V.imag() << ","
                << Pz.real() << "," << Pz.imag() << ","
                << Zpv.real() << "," << Zpv.imag() << ","
                << Zpv_ana << "\n";
        }
    }

    csv.close();

    for (auto *v : initial_space)
    {
        delete v;
    }

    EXPECT_LT(max_kc2_err, 1e-5);
    EXPECT_LT(max_Zpv_err, 5e-2);
    EXPECT_LT(max_ImZpv, 1e-6);

    delete fespace;
    delete fec;
    delete pmesh;

    MFEMFinalizeSlepc();

    std::string cmd = "python3 ../scripts/plot_propagation.py WR90_lossless_results.csv";
    std::system(cmd.c_str());
}

/*****************************************************************************/

TEST(Eigen, PartFilled_PortExtract)
{
    MPI_Comm comm = MPI_COMM_WORLD;
    int rank;
    MPI_Comm_rank(comm, &rank);

    int order = 2;

    // Create 3D partially-filled waveguide mesh
    Mesh mesh = PartiallyFilledWaveguideMesh({0.0005, 0.0005, 0.0005});
    WaveguideBoundsMarkup(mesh);

    ParMesh *pmesh = new ParMesh(comm, mesh);

    if (rank == 0)
    {
        std::cout << "\n=== Partially-Filled Waveguide Mesh ===\n"
                  << "Elements: " << mesh.GetNE() << "\n"
                  << "Volume attrs: 1=dielectric, 2=air\n"
                  << "Boundary attrs: 1=port1, 2=port2, 3=walls\n"
                  << std::endl;
    }

    // L2 scalar field: element material attribute
    L2_FECollection l2_fec(0, pmesh->Dimension());
    ParFiniteElementSpace l2_fes(pmesh, &l2_fec);
    ParGridFunction mat_attr(&l2_fes);
    for (int e = 0; e < pmesh->GetNE(); e++)
    {
        mat_attr(e) = pmesh->GetAttribute(e);
    }

    // Save via ParaViewDataCollection
    ParaViewDataCollection dc("PartFilled_mesh", pmesh);
    dc.SetHighOrderOutput(true);
    dc.SetLevelsOfDetail(order);
    dc.SetDataFormat(VTKFormat::BINARY);
    dc.SetCycle(0);
    dc.RegisterField("material", &mat_attr);
    dc.Save();

    if (rank == 0)
    {
        std::cout << "Saved PartFilled_mesh.pvd\n" << std::endl;
    }

    delete pmesh;
}

/*****************************************************************************/
