#include "Auxiliary.hpp"

#include <array>
#include <gtest/gtest.h>
#include "mfem.hpp"
#include "mfem/fem/bilininteg.hpp"
#include "mfem/fem/fe_coll.hpp"
#include "mfem/fem/pbilinearform.hpp"
#include "mfem/mesh/pmesh.hpp"
#include <memory>
#include <mpi.h>

#include <format>

#include <slepc.h>

using namespace mfem;

/*****************************************************************************/

TEST(MFEM_SLAU, Solve_3x3_System)
{
    // Классическая 3-диагональная матрица
    DenseMatrix A(3, 3);
    A(0,0) =  2.0;  A(0,1) = -1.0;  A(0,2) =  0.0;
    A(1,0) = -1.0;  A(1,1) =  2.0;  A(1,2) = -1.0;
    A(2,0) =  0.0;  A(2,1) = -1.0;  A(2,2) =  2.0;

    // Правая часть
    Vector b(3);
    b(0) = 1.0;
    b(1) = 0.0;
    b(2) = 1.0;

    // Точное решение: x = [1, 1, 1]
    Vector x(3);

    // Решение системы A x = b через LU-разложение MFEM
    DenseMatrixInverse Ainv(A);
    Ainv.Mult(b, x);

    // Проверка результата
    EXPECT_NEAR(x(0), 1.0, 1e-12);
    EXPECT_NEAR(x(1), 1.0, 1e-12);
    EXPECT_NEAR(x(2), 1.0, 1e-12);

    // Дополнительная проверка: A * x == b
    Vector Ax(3);
    A.Mult(x, Ax);
    for (int i = 0; i < 3; ++i) {
        EXPECT_NEAR(Ax(i), b(i), 1e-12);
    }
}

TEST(MFEM_SLAU, EigenTest) 
{
    auto mesh = std::make_unique<Mesh>(2, 2, Element::QUADRILATERAL);

	int fe_space_order = 2;
	auto fe_space_dim = mesh->Dimension();

    std::cout << std::format("--> fe_space_order={}, mesh dim={}", fe_space_order, fe_space_dim) << std::endl;

	auto fe_collection = std::make_shared<L2_FECollection>
	(
		fe_space_order,
		fe_space_dim
	);

    auto fe_L2_space = std::make_shared<mfem::FiniteElementSpace>(&*mesh.get(), fe_collection.get());

    auto operator_A = std::make_unique<BilinearForm>(fe_L2_space.get());
    
    auto val = mfem::Vector(mesh->Dimension());
    val = 1.0;

    auto coef = mfem::VectorConstantCoefficient(val);  

    operator_A->AddDomainIntegrator
    (
        new mfem::DiffusionIntegrator(coef)
    );

    operator_A->Assemble();
}

TEST(MFEM_SLAU, HypreTest) 
{
    MPI_Comm comm = MPI_COMM_WORLD;
    int rank, size;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);

    HYPRE_BigInt N = 200;  // глобальный размер — должен делиться на size для простоты

    // Простое равномерное разбиение (для отладки лучше так)
    HYPRE_BigInt local_n = N / size;
    HYPRE_BigInt extra   = N % size;

    HYPRE_BigInt row_start = rank * local_n + std::min(static_cast<HYPRE_BigInt>(rank), extra);
    HYPRE_BigInt row_end   = row_start + local_n + (rank < extra ? 1 : 0);

    HYPRE_BigInt partitioning[2] = {row_start, row_end};

    int local_rows = static_cast<int>(row_end - row_start);
    int local_cols = local_rows;  // квадратная

    SparseMatrix local_A(local_rows, local_cols);
    for (int i = 0; i < local_rows; ++i) {
        local_A.Add(i, i, 2.0);
        if (i+1 < local_cols) local_A.Add(i, i+1, -1.0);  // небольшая трёхдиагональная для интереса
        if (i-1 >= 0)         local_A.Add(i, i-1, -1.0);
    }
    local_A.Finalize();  // ← критично!

    // Самый надёжный конструктор
    HypreParMatrix A(comm, N, partitioning, &local_A);

    HypreParVector x(comm, N, partitioning);
    x = 1.0;

    HypreParVector y(comm, N, partitioning);
    y = 0.0;

    A.Mult(x, y);

    if (rank == 0) 
    {
        
        std::cout << "FINISHED!!" << std::endl;
    }
}

/*****************************************************************************/

/*! \brief Solves complex EM eigenvalue problem on a submesh port.
 *
 *  Ported from eigen_complex.cpp. The problem:
 *    curl curl E = k_c^2 * epsilonr * E
 *  with PEC boundary on all boundaries, lossy dielectric (tanloss).
 *
 *  Block 2x2 real formulation:
 *    A = [[K, 0], [0, K]],  B = [[M, -N], [N, M]]
 *  where K = curl curl, M = Re(VectorFEMass), N = Im(VectorFEMass).
 *
 *  \param port_x_r  Real part of eigenvector (output)
 *  \param port_x_i  Imaginary part of eigenvector (output)
 *  \param mode      Number of eigenmodes requested
 *  \param freq      Frequency in Hz
 *  \param epsilonr  Relative permittivity (real part)
 *  \param tanloss   Loss tangent
 *  \param waveguide_width  Waveguide width (m) for kc2 target
 *  \return Complex eigenvalue (first mode) = k_c^2
 */
static std::complex<double> PatternAnalysis(
    ParGridFunction &port_x_r,
    ParGridFunction &port_x_i,
    int mode,
    double freq,
    double epsilonr,
    double tanloss,
    double waveguide_width)
{
    ParFiniteElementSpace *fespace =
        port_x_r.ParFESpace();
    ParMesh *pmesh = fespace->GetParMesh();

    if (pmesh->GetMyRank() == 0)
    {
        std::cout << "bdr_attributes max: "
                  << pmesh->bdr_attributes.Max()
                  << std::endl;
    }

    // PEC boundary on all boundaries
    Array<int> ess_bdr;
    if (pmesh->bdr_attributes.Size())
    {
        ess_bdr.SetSize(pmesh->bdr_attributes.Max());
        ess_bdr = 1;
    }

    // Sesquilinear forms for the eigenvalue problem
    ComplexOperator::Convention conv =
        ComplexOperator::HERMITIAN;
    ParSesquilinearForm a(fespace, conv);
    ParSesquilinearForm b(fespace, conv);

    // Assemble LHS: curl curl (1/mur)
    ConstantCoefficient inv_mur(1.0);
    a.AddDomainIntegrator(
        new CurlCurlIntegrator(inv_mur), NULL);
    a.Assemble();
    a.real().EliminateEssentialBCDiag(ess_bdr, 1.0);
    a.imag().EliminateEssentialBCDiag(ess_bdr, 1.0);
    a.Finalize();

    // Assemble RHS: VectorFEMass(1.0) — eigenvalue = k_c²
    ConstantCoefficient one(1.0);
    b.AddDomainIntegrator(
        new VectorFEMassIntegrator(one), nullptr);
    b.Assemble();
    b.real().EliminateEssentialBCDiag(ess_bdr, 0.0);
    b.imag().EliminateEssentialBCDiag(ess_bdr, 0.0);
    b.Finalize();

    // Eigenvalue target for SHIFT_INVERT
    double MU0 = 4.0 * M_PI * 1e-7;
    double EPSILON0 = 8.854187817e-12;
    double K0 = 2.0 * M_PI * sqrt(MU0 * EPSILON0);
    double k0 = freq * K0;
    double kc2 = (M_PI * M_PI) / (waveguide_width * waveguide_width);

    // Block HypreParMatrix
    HypreParMatrix *K =
        a.real().ParallelAssemble();
    HypreParMatrix *M =
        b.real().ParallelAssemble();

    // Convert individual blocks to PetscParMatrix
    PetscParMatrix pK(K);
    PetscParMatrix pM(M);

    Mat raw_K = pK;
    Mat raw_M = pM;

    // Build block matrices using MatCreateNest
    // Left:  [[K, 0], [0, K]]
    Mat left_blocks[4] = {
        raw_K, NULL, NULL, raw_K};
    Mat pKK_raw;
    MatCreateNest(
        pmesh->GetComm(), 2, NULL, 2, NULL,
        left_blocks, &pKK_raw);

    // Right: [[M, 0], [0, M]]
    Mat right_blocks[4] = {
        raw_M, NULL, NULL, raw_M};
    Mat pMM_raw;
    MatCreateNest(
        pmesh->GetComm(), 2, NULL, 2, NULL,
        right_blocks, &pMM_raw);

    // Wrap MATNEST directly in PetscParMatrix
    PetscParMatrix *pKK =
        new PetscParMatrix(pKK_raw);
    PetscParMatrix *pMM =
        new PetscParMatrix(pMM_raw);

    // Solve eigenvalue problem
    Array<double> eigenvalue_r, eigenvalue_i;
    eigenvalue_r.SetSize(mode);
    eigenvalue_i.SetSize(mode);

    SlepcEigenSolver *slepc =
        new SlepcEigenSolver(pmesh->GetComm());
    slepc->SetNumModes(mode);
    slepc->SetWhichEigenpairs(
        SlepcEigenSolver::TARGET_REAL);
    slepc->SetTarget(kc2);
    slepc->SetSpectralTransformation(
        SlepcEigenSolver::SHIFT_INVERT);
    slepc->SetOperators(*pKK, *pMM);
    slepc->Solve();

    for (int i = 0; i < mode; i++)
    {
        slepc->GetEigenvalue(
            i, eigenvalue_r[i], eigenvalue_i[i]);
        if (pmesh->GetMyRank() == 0)
        {
            std::cout << "eigenvalue[" << i << "] = "
                      << eigenvalue_r[i] << "+j"
                      << eigenvalue_i[i] << std::endl;
        }
    }

    std::complex<double> eigenvalue(
        eigenvalue_r[0], eigenvalue_i[0]);

    // Extract eigenvector into grid functions
    int fes_size = fespace->GetTrueVSize();
    Vector eigen_vec(fes_size * 2);
    Vector eigen_vec_real(fes_size);
    Vector eigen_vec_imag(fes_size);

    slepc->GetEigenvector(0, eigen_vec);

    eigen_vec_real.MakeRef(eigen_vec, 0, fes_size);
    eigen_vec_imag.MakeRef(
        eigen_vec, fes_size, fes_size);

    port_x_r = eigen_vec_real;
    port_x_i = eigen_vec_imag;

    delete slepc;
    delete pKK;
    delete pMM;
    delete K;
    delete M;

    return eigenvalue;
}

/*****************************************************************************/

/*! \brief Calculates complex characteristic impedance for TE10 mode.
 *
 *  For TE modes: Z_TE = (k * eta) / beta
 *  where eta = sqrt(mu/epsilon_c) is intrinsic impedance
 *  and beta = sqrt(epsilon_c * (k0² - kc²))
 *
 *  \param freq    Frequency in Hz
 *  \param epsilon Complex permittivity (epsilonr - j*epsilonr*tanloss)
 *  \param kc2     Cutoff wavenumber squared
 *  \return Complex characteristic impedance
 */
static std::complex<double> Z_TE10(
    double freq,
    std::complex<double> epsilon,
    double kc2)
{
    double MU0 = 4.0 * M_PI * 1e-7;
    double EPSILON0 = 8.854187817e-12;
    double K0 = 2.0 * M_PI * sqrt(MU0 * EPSILON0);

    // Complex wavenumber in medium
    std::complex<double> k = freq * K0 * std::sqrt(epsilon);

    // Intrinsic impedance of medium
    std::complex<double> eta =
        std::sqrt(MU0 / (EPSILON0 * epsilon));

    // Propagation constant
    std::complex<double> beta =
        std::sqrt(epsilon * (freq*freq*K0*K0 - kc2));

    // Characteristic impedance for TE mode
    std::complex<double> Z = (k * eta) / beta;

    return Z;
}

/*****************************************************************************/

TEST(MFEM_SLAU, ComplexEigenValues_WR90)
{
    MFEMInitializeSlepc();

    MPI_Comm comm = MPI_COMM_WORLD;
    int rank;
    MPI_Comm_rank(comm, &rank);

    if (rank == 0)
    {
        std::cout
            << "\n=== Complex Eigenvalue: "
               "WR-90 (X-band) ==="
            << std::endl;
    }

    // Parameters
    int order = 2;
    int nev = 5;
    bool show_scene = false;

    // Material parameters
    double MU0 = 4.0 * M_PI * 1e-7;
    double EPSILON0 = 8.854187817e-12;
    double K0 = 2.0 * M_PI * sqrt(MU0 * EPSILON0);
    double epsilonr = 3.38;
    double tanloss = 0.02;
    std::complex<double> epsilon(
        epsilonr, -epsilonr * tanloss);

    // WR-90 (X-band) waveguide dimensions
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
    HYPRE_BigInt size = fespace->GlobalTrueVSize();
    if (rank == 0)
    {
        std::cout << "Number of unknowns: "
                  << size << std::endl;
    }

    // Create submesh for port1 (attr 1)
    Array<int> port1;
    port1.SetSize(1);
    port1[0] = 1;

    ParSubMesh pmesh_port1 =
        ParSubMesh::CreateFromBoundary(*pmesh, port1);

    // FE space on submesh
    ParFiniteElementSpace fespace_port1(
        &pmesh_port1, fec);

    // Grid functions for eigenvector components
    ParGridFunction x_port1_r(&fespace_port1);
    ParGridFunction x_port1_i(&fespace_port1);
    x_port1_r = 0.0;
    x_port1_i = 0.0;

    // Analytical cutoff wavenumber for TE10 mode
    double a = 0.02286;
    double kc2 = (M_PI / a) * (M_PI / a);

    // Frequency sweep
    std::vector<double> freqs =
        {2e9, 4e9, 6e9, 8e9, 10e9, 12e9};

    if (rank == 0)
    {
        std::cout << "\n--- Frequency sweep ---" << std::endl;
        std::cout << std::format(
            "{:>10} | {:>25} vs {:>25} | {:>25} vs {:>25}",
            "f [GHz]",
            "kc_ana", "kc_num",
            "beta_ana", "beta_num")
                  << std::endl;
        std::cout << std::string(140, '-') << std::endl;
    }

    for (double freq : freqs)
    {
        double k0 = freq * K0;

        std::complex<double> eigenvalue = PatternAnalysis
        (
            x_port1_r, x_port1_i, nev,
            freq, epsilonr, tanloss, a
        );

        std::complex<double> kc2_num = eigenvalue;
        std::complex<double> kc2_ana =
            std::pow(M_PI / a, 2);

        // beta = sqrt(epsilon * (k0² - kc²))
        std::complex<double> beta_num =
            std::sqrt(epsilon * (k0*k0 - kc2_num));

        std::complex<double> beta_ana =
            std::sqrt(epsilon * (k0*k0 - kc2_ana));

        if (rank == 0)
        {
            std::cout << std::format(
                "{:10.2f}"
                " | ({:+.6f},{:+.6f}) vs ({:+.6f},{:+.6f})"
                " | ({:+.6f},{:+.6f}) vs ({:+.6f},{:+.6f})",
                freq / 1e9,
                kc2_ana.real(), kc2_ana.imag(),
                kc2_num.real(), kc2_num.imag(),
                beta_ana.real(), beta_ana.imag(),
                beta_num.real(), beta_num.imag())
                      << std::endl;
        }
    }

    // Normalize eigenvector
    double norm_r = x_port1_r.Norml2();
    double norm_i = x_port1_i.Norml2();
    double norm = std::sqrt(norm_r*norm_r + norm_i*norm_i);
    if (norm > 0.0)
    {
        x_port1_r /= norm;
        x_port1_i /= norm;
    }

    if (rank == 0)
    {
        std::cout << "Eigenvector L2 norm: "
                  << norm << std::endl;
    }
    EXPECT_TRUE(norm > 0.0);

    // VTK output (disabled by default)
    if (show_scene)
    {
        if (rank == 0)
        {
            std::cout << "Saving VTK files..."
                      << std::endl;
        }

        ParaViewDataCollection dc("port1", &pmesh_port1);
        dc.SetHighOrderOutput(true);
        dc.SetLevelsOfDetail(order);
        dc.SetDataFormat(VTKFormat::BINARY);
        dc.SetCycle(0);
        dc.RegisterField("E_real", &x_port1_r);
        dc.RegisterField("E_imag", &x_port1_i);
        dc.Save();

        if (rank == 0)
        {
            std::cout << "VTK files saved: port1.pvd"
                      << std::endl;
        }
    }

    delete fespace;
    delete fec;
    delete pmesh;

    MFEMFinalizeSlepc();
}

/*****************************************************************************/

TEST(MFEM_SLAU, ComplexEigenValues_WR90_Lossless)
{
    MFEMInitializeSlepc();

    MPI_Comm comm = MPI_COMM_WORLD;
    int rank;
    MPI_Comm_rank(comm, &rank);

    if (rank == 0)
    {
        std::cout
            << "\n=== Lossless Test: "
               "WR-90 (X-band, vacuum) ==="
            << std::endl;
    }

    // Parameters
    int order = 2;
    int nev = 5;

    // Material parameters (vacuum, no losses)
    double MU0 = 4.0 * M_PI * 1e-7;
    double EPSILON0 = 8.854187817e-12;
    double K0 = 2.0 * M_PI * sqrt(MU0 * EPSILON0);
    double epsilonr = 1.0;
    double tanloss = 0.0;
    std::complex<double> epsilon(
        epsilonr, -epsilonr * tanloss);

    // WR-90 (X-band) waveguide dimensions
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
    HYPRE_BigInt size = fespace->GlobalTrueVSize();
    if (rank == 0)
    {
        std::cout << "Number of unknowns: "
                  << size << std::endl;
    }

    // Create submesh for port1 (attr 1)
    Array<int> port1;
    port1.SetSize(1);
    port1[0] = 1;

    ParSubMesh pmesh_port1 =
        ParSubMesh::CreateFromBoundary(*pmesh, port1);

    // FE space on submesh
    ParFiniteElementSpace fespace_port1(
        &pmesh_port1, fec);

    // Grid functions for eigenvector components
    ParGridFunction x_port1_r(&fespace_port1);
    ParGridFunction x_port1_i(&fespace_port1);
    x_port1_r = 0.0;
    x_port1_i = 0.0;

    // Analytical cutoff wavenumber for TE10 mode
    double a = 0.02286;
    double kc2_ana = (M_PI / a) * (M_PI / a);

    // Frequency sweep (lossless)
    auto freqs = std::vector<double>
    {
        6e9, 6.25e9, 6.5e9, 6.75e9, 
        7e9, 7.25e9, 7.5e9, 7.75e9, 
        8e9, 8.25e9, 8.5e9, 8.75e9, 
        9e9, 9.25e9, 9.5e9, 9.75e9, 
        10e9, 10.25e9, 10.5e9, 10.75e9, 
        11e9, 11.25e9, 11.5e9, 11.75e9, 
        12e9, 12.25e9, 12.5e9, 12.75e9, 
        13e9, 13.25e9, 13.5e9, 13.75e9, 
        14e9, 14.25e9, 14.5e9, 14.75e9, 
        15e9
    };

    if (rank == 0)
    {
        std::cout << "\n--- Frequency sweep (lossless) ---"
                  << std::endl;
        std::cout << std::format(
            "{:>10} | {:>25} vs {:>25} | {:>25} vs {:>25}",
            "f [GHz]",
            "kc_ana", "kc_num",
            "beta_ana", "beta_num")
                  << std::endl;
        std::cout << std::string(140, '-') << std::endl;
    }

    for (double freq : freqs)
    {
        double k0 = freq * K0;

        std::complex<double> eigenvalue = PatternAnalysis
        (
            x_port1_r, x_port1_i, nev,
            freq, epsilonr, tanloss, a
        );

        std::complex<double> kc2_num = eigenvalue;
        std::complex<double> kc2_ana_val =
            std::pow(M_PI / a, 2);

        // beta = sqrt(epsilon * (k0² - kc²))
        std::complex<double> beta_num =
            std::sqrt(epsilon * (k0*k0 - kc2_num));

        std::complex<double> beta_ana =
            std::sqrt(epsilon * (k0*k0 - kc2_ana_val));

        if (rank == 0)
        {
            std::cout << std::format(
                "{:10.2f}"
                " | ({:+.6f},{:+.6f}) vs ({:+.6f},{:+.6f})"
                " | ({:+.6f},{:+.6f}) vs ({:+.6f},{:+.6f})",
                freq / 1e9,
                kc2_ana_val.real(), kc2_ana_val.imag(),
                kc2_num.real(), kc2_num.imag(),
                beta_ana.real(), beta_ana.imag(),
                beta_num.real(), beta_num.imag())
                      << std::endl;
        }
    }

    // Normalize eigenvector
    double norm_r = x_port1_r.Norml2();
    double norm_i = x_port1_i.Norml2();
    double norm = std::sqrt(norm_r*norm_r + norm_i*norm_i);
    if (norm > 0.0)
    {
        x_port1_r /= norm;
        x_port1_i /= norm;
    }

    EXPECT_TRUE(norm > 0.0);

    delete fespace;
    delete fec;
    delete pmesh;

    MFEMFinalizeSlepc();
}

/*****************************************************************************/

int main(int argc, char** argv) 
{
    MPI_Init(&argc, &argv);
    Hypre::Init();

    ::testing::InitGoogleTest(&argc, argv);

    int result = RUN_ALL_TESTS(); 
    
    MPI_Finalize();

    return result;
}