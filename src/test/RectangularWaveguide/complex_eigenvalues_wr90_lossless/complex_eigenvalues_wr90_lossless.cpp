/*! \file complex_eigenvalues_wr90_lossless.cpp
*   \brief Eigenvalue test for a lossless rectangular waveguide (WR-90 / X-band).
*
*  Solves the complex EM eigenvalue problem on a sub-mesh port:
*    curl curl E = k_c^2 * epsilonr * E
*  using a block 2x2 real formulation with SLEPc. All result files
*  (CSV, plots) are written into the folder of this test.
*/

#include "../Auxiliary.hpp"

#include "femem/discretization/Discretization.hpp"
#include "femem/formulation/impl/PortCutoffFormulation.hpp"
#include "femem/model/impl/AttributeModel.hpp"
#include "femem/post/Auxiliary.hpp"
#include "femem/solver/impl/PortSolver.hpp"

#include <array>
#include <complex>
#include <string>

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
    MPI_Comm comm = MPI_COMM_WORLD;
    int rank;
    MPI_Comm_rank(comm, &rank);

    int order = 2;
    int nev = 5;
    int buffer = 10;

    double MU0 = 4.0 * M_PI * 1e-7;
    double EPSILON0 = 8.854187817e-12;
    std::array<double, 3> waveguide_size =
        {0.02286, 0.01016, 0.04};
    std::array<double, 3> waveguide_step =
        {0.0005, 0.0005, 0.0005};

    Mesh mesh = WaveguideMeshTet(waveguide_size, waveguide_step);
    WaveguideBoundsMarkup(mesh);
    ParMesh *pmesh = new ParMesh(comm, mesh);

    Array<int> port1;
    port1.SetSize(1);
    port1[0] = 1;

    ParSubMesh pmesh_port1 =
        ParSubMesh::CreateFromBoundary(*pmesh, port1);

    auto model = femem::model::AttributeModel(pmesh_port1);
    for (int index = 0; index < pmesh_port1.attributes.Size(); ++index)
    {
        const int attribute = pmesh_port1.attributes[index];
        model.SetMaterial(
            attribute, "fill" + std::to_string(attribute), 1.0);
    }
    for (int index = 0; index < pmesh_port1.bdr_attributes.Size(); ++index)
    {
        const int attribute = pmesh_port1.bdr_attributes[index];
        model.SetBoundary(
            attribute,
            "wall" + std::to_string(attribute),
            femem::model::BoundaryKind::pec);
    }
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

    auto voltage = femem::model::IntegrationPath{};
    voltage.name = "te10";
    voltage.path.points = {
        {0.0, -b / 2.0, z_port},
        {0.0, b / 2.0, z_port}
    };
    model.AddPath(std::move(voltage));

    auto space = femem::discretization::Discretization(
        pmesh_port1, order, femem::discretization::SpaceKind::nedelec);
    auto request = femem::solver::EigenRequest{};
    request.modes = nev;
    request.buffer = buffer;
    request.smallest_real = false;
    request.target = kc2_target;
    auto solver = femem::solver::PortSolver(
        model,
        space,
        std::make_unique<femem::formulation::PortCutoffFormulation>(model, space),
        std::make_unique<femem::solver::SlepcShiftInvert>(),
        femem::solver::DefaultPortPostprocessors(
            model, space, femem::result::NormalizationKind::field_l2),
        request);

    std::vector<double> freqs =
        LinspaceFreqs(6e9, 15e9, 0.25e9);

    std::string csv_path =
        std::string(TEST_SOURCE_DIR) + "/WR90_lossless_results.csv";
    std::ofstream csv(csv_path);
    csv << "mode,freq_GHz,"
        << "kc2_num,kc2_ana,"
        << "alpha,beta,"
        << "V_real,V_imag,"
        << "Pz_real,Pz_imag,"
        << "Zpv_real,Zpv_imag,"
        << "Zpv_ana\n";

    double max_kc2_err = 0.0;
    double max_Zpv_err = 0.0;
    double max_ImZpv = 0.0;
    int missing = 0;
    int te10_index = -1;

    for (double freq : freqs)
    {
        solver.Solve(femem::model::Frequency{freq});
        const auto &spectrum = solver.Spectrum();

        for (int m = 0;
             m < (int)analytical_kc2.size(); m++)
        {
            double kc2_ana = analytical_kc2[m].second;

            int best_idx = -1;
            double best_dist = 1e30;
            for (int n = 0; n < (int)spectrum.modes.size(); n++)
            {
                double re = spectrum.modes[n].kc2;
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
                ++missing;
                continue;
            }

            const auto &mode = spectrum.modes[best_idx];
            double kc2_num = mode.kc2;
            if (m == 0)
            {
                if (te10_index < 0)
                {
                    te10_index = mode.index;
                }
                EXPECT_EQ(mode.index, te10_index);
                EXPECT_EQ(mode.kind, femem::model::ModeKind::te);
            }

            std::complex<double> gamma = mode.gamma;
            double alpha = gamma.real();
            double beta = gamma.imag();
            auto path = femem::model::Polyline{};
            path.points = {
                {0.0, -b / 2.0, z_port},
                {0.0, b / 2.0, z_port}
            };
            std::complex<double> V = femem::post::IntegrateTangent(
                mode.electric_t, path);
            std::complex<double> Pz = mode.power;
            std::complex<double> Zpv = mode.impedance.pv;
            if (m == 0)
            {
                EXPECT_TRUE(mode.impedance.has_pv);
            }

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

    EXPECT_EQ(missing, 0);
    EXPECT_LT(max_kc2_err, 1e-5);
    EXPECT_LT(max_Zpv_err, 5e-2);
    EXPECT_LT(max_ImZpv, 1e-6);

    delete pmesh;

    std::string cmd = "python3 " TEST_SCRIPTS_DIR
        "/plot_propagation.py " + csv_path;
    std::system(cmd.c_str());
}

/*****************************************************************************/

/*! \brief Entry point: initialises MPI, HYPRE and GoogleTest, then runs
 *         the test. Run directly, no mpirun needed.
 */
int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    Hypre::Init();
    MFEMInitializeSlepc();

    ::testing::InitGoogleTest(&argc, argv);

    int result = RUN_ALL_TESTS();

    MFEMFinalizeSlepc();
    MPI_Finalize();

    return result;
}

/*****************************************************************************/
