#include "Auxiliary.hpp"

#include <array>
#include <gtest/gtest.h>
#include "array.hpp"
#include "mfem.hpp"
#include "mfem/fem/bilininteg.hpp"
#include "mfem/fem/fe_coll.hpp"
#include "mfem/fem/pbilinearform.hpp"
#include "mfem/mesh/pmesh.hpp"
#include "slepc.hpp"
#include <memory>
#include <mpi.h>
#include "mfem.hpp"

#include <format>

using namespace mfem;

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

TEST(MFEM_SLAU, ex13p) 
{
    MPI_Comm comm = MPI_COMM_WORLD;
    int rank, size;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);

    const char *mesh_file = "/home/demakov/mfem-projects/beam-tet.mesh";
    int ser_ref_levels = 2;
    int par_ref_levels = 1;
    int order = 1;
    int nev = 5;
    bool nc = false;
    bool visualization = 1;
    const char *device_config = "cpu";

    Mesh *mesh = new Mesh(mesh_file, 1, 1);
    int dim = mesh->Dimension();
    if (nc)
    {
        mesh->EnsureNCMesh(true);
    }

    for (int lev = 0; lev < ser_ref_levels; lev++)
    {
        mesh->UniformRefinement();
    }

    ParMesh *pmesh = new ParMesh(MPI_COMM_WORLD, *mesh);
    delete mesh;
    for (int lev = 0; lev < par_ref_levels; lev++)
    {
        pmesh->UniformRefinement();
    }

    FiniteElementCollection *fec = new ND_FECollection(order, dim);
    ParFiniteElementSpace *fespace = new ParFiniteElementSpace(pmesh, fec);
    HYPRE_BigInt hsize = fespace->GlobalTrueVSize();


    ConstantCoefficient one(1.0);
    Array<int> ess_bdr;
    if (pmesh->bdr_attributes.Size())
    {
        ess_bdr.SetSize(pmesh->bdr_attributes.Max());
        ess_bdr = 1;
    }

    ParBilinearForm *a = new ParBilinearForm(fespace);
    a->AddDomainIntegrator(new CurlCurlIntegrator(one));
    if (pmesh->bdr_attributes.Size() == 0)
    {
        // Add a mass term if the mesh has no boundary, e.g. periodic mesh or
        // closed surface.
        a->AddDomainIntegrator(new VectorFEMassIntegrator(one));
    }
    a->Assemble();
    a->EliminateEssentialBCDiag(ess_bdr, 1.0);
    a->Finalize();

    ParBilinearForm *m = new ParBilinearForm(fespace);
    m->AddDomainIntegrator(new VectorFEMassIntegrator(one));
    m->Assemble();
    // shift the eigenvalue corresponding to eliminated dofs to a large value
    m->EliminateEssentialBCDiag(ess_bdr, std::numeric_limits<real_t>::min());
    m->Finalize();

    HypreParMatrix *A = a->ParallelAssemble();
    HypreParMatrix *M = m->ParallelAssemble();

    delete a;
    delete m;

    HypreAMS *ams = new HypreAMS(*A,fespace);
    ams->SetPrintLevel(0);
    ams->SetSingularProblem();

    HypreAME *ame = new HypreAME(MPI_COMM_WORLD);
    ame->SetNumModes(nev);
    ame->SetPreconditioner(*ams);
    ame->SetMaxIter(100);
    ame->SetTol(1e-8);
    ame->SetPrintLevel(1);
    ame->SetMassMatrix(*M);
    ame->SetOperator(*A);   

    Array<real_t> eigenvalues;
    ame->Solve();
    ame->GetEigenvalues(eigenvalues);
    ParGridFunction x(fespace);

    if (visualization)
    {
        // Сохранение в ParaView-формат (VTK + pvtu)
        {
            mfem::ParaViewDataCollection *pvdc = new mfem::ParaViewDataCollection("eigenmodes", pmesh);

            pvdc->SetPrefixPath("ParaView");           // папка, куда сохранять (создастся автоматически)
            pvdc->SetLevelsOfDetail(order);            // порядок аппроксимации (важно для high-order)
            pvdc->SetHighOrderOutput(true);            // сохранять high-order данные (рекомендуется)
            pvdc->SetDataFormat(mfem::VTKFormat::BINARY);  // BINARY быстрее и меньше размер

            pvdc->SetCycle(0);
            pvdc->SetTime(0.0);

            for (int i = 0; i < nev; i++)
            {
                // Получаем i-ю собственную форму
                x = ame->GetEigenvector(i);

                // Регистрируем поле с именем "mode_XX"
                std::string field_name = "mode_" + std::to_string(i+1);
                pvdc->RegisterField(field_name, &x);
            }

            // Сохраняем всё разом
            pvdc->Save();

            delete pvdc;

            if (rank == 0)
            {
                std::cout << "\nСохранены собственные формы в ParaView-формат:\n"
                        << "   Папка: ParaView/eigenmodes/\n"
                        << "   Файл для открытия в ParaView: ParaView/eigenmodes/eigenmodes.pvtu\n"
                        << std::endl;
            }
        }


        for (int i=0; i<nev; i++)
        {
            if (rank == 0) 
            {
                std::cout << "Eigenmode " << i+1 << '/' << nev
                     << ", Lambda = " << eigenvalues[i] << std::endl;
            }
        }
    }

    // 13. Free the used memory.
    delete ame;
    delete ams;
    delete M;
    delete A;

    delete fespace;
    delete fec;
    delete pmesh;
}

TEST(MFEM_SLAU, SLEPcTest) 
{
    MPI_Comm comm = MPI_COMM_WORLD;
    int rank, size;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);

    MFEMInitializeSlepc(); 

    auto solver = new SlepcEigenSolver(comm);


    delete solver;

    MFEMFinalizeSlepc();
}

TEST(MFEM_SLAU, WaveguideEigen)
{
    /*********************************************************************/
    // ==================== Mesh generation ====================
    
    std::cout << "EEEE" << std::endl;

    double ep0 = 8.85418781762039-12;
    double mu0 = 1.25663706212e-6;
    double c0  = 299792458.0;
    double epr = 1.0; 
    double mur = 1.0;

    auto waveguide_size = std::array<double, 3>{23e-3, 10e-3, 50e-3};
    auto mesh_size = std::array<double, 3>{2e-3, 2e-3, 2e-3};

    auto mesh = WaveguideMeshTet(waveguide_size, mesh_size);
    WaveguideBoundsMarkup(mesh);
    std::ofstream mesh_file("waveguide.vtk");
    mesh.PrintVTK(mesh_file); 


    auto port_attribute = mfem::Array<int>(1);  
    port_attribute[0] = 1;  
    auto submesh = new SubMesh(SubMesh::CreateFromBoundary(mesh, port_attribute));

    // PEC boundary mask:    
    auto pec_bc_mask = mfem::Array<int>
    (
        submesh->bdr_attributes.Size()
    );

    pec_bc_mask = 0;
    auto index = submesh->bdr_attributes.Find(4);
    pec_bc_mask[index] = 4;

    /*********************************************************************/
    // ==================== FEM spaces ====================
    auto comm = MPI_Comm(MPI_COMM_WORLD);
    MFEMInitializeSlepc();

    int order = 1;
    auto pmesh = std::make_shared<mfem::ParMesh>(comm, *submesh);


    auto fec_nd = std::make_shared<ND_FECollection>(order, 2);
    auto fec_h1 = std::make_shared<H1_FECollection>(order, 2);

    auto fes_nd = std::make_shared<ParFiniteElementSpace>
    (
        pmesh.get(), fec_nd.get()
    );

    auto fes_h1 = std::make_shared<ParFiniteElementSpace>
    (
        pmesh.get(), fec_h1.get()
    );

    /*********************************************************************/
    // ==================== Coefficients ====================
    
    auto mu_r_inv = mfem::ConstantCoefficient(1.0); // 1/μ_r
    auto k0sq     = mfem::ConstantCoefficient(1.0); // k₀²
    auto eps_re   = mfem::ConstantCoefficient(1.0); // Re(ε_cr)
    auto eps_im   = mfem::ConstantCoefficient(0.0); // Im(ε_cr) 

    /*********************************************************************/
    // ==================== Matrices ====================
    // Transverse: S_t
    auto A_St = std::make_shared<mfem::ParBilinearForm>(fes_nd.get());
    
    A_St->AddDomainIntegrator
    (
        new CurlCurlIntegrator(mu_r_inv)
    );

    A_St->Assemble();
    A_St->Finalize();

    auto S_t = A_St->ParallelAssemble();

    // T_t_mur
    auto A_Tmur = std::make_shared<mfem::ParBilinearForm>(fes_nd.get());
    
    A_Tmur->AddDomainIntegrator
    (
        new mfem::VectorFEMassIntegrator(mu_r_inv)
    );

    A_Tmur->Assemble();
    A_Tmur->Finalize();

    auto T_t_mur = A_Tmur->ParallelAssemble();

    // G (H1 → ND)
    auto M_G = std::make_shared<mfem::ParMixedBilinearForm>
    (
        fes_h1.get(), fes_nd.get() // test H1, probe ND
    );

    M_G->AddDomainIntegrator
    (
        new mfem::MixedVectorGradientIntegrator(mu_r_inv)
    );

    M_G->Assemble();
    M_G->Finalize();

    auto G = M_G->ParallelAssemble();

    // T_t_eps (real + imag)
    auto A_t_eps_re = std::make_shared<mfem::ParBilinearForm>(fes_nd.get());
    auto A_t_eps_im = std::make_shared<mfem::ParBilinearForm>(fes_nd.get());

    A_t_eps_re->AddDomainIntegrator
    (
        new mfem::VectorFEMassIntegrator(eps_re)
    );

    A_t_eps_im->AddDomainIntegrator
    (
        new mfem::VectorFEMassIntegrator(eps_im)
    );

    A_t_eps_re->Assemble();
    A_t_eps_im->Assemble();
    
    A_t_eps_re->Finalize();
    A_t_eps_im->Finalize();


    auto T_t_eps_re = A_t_eps_re->ParallelAssemble();
    auto T_t_eps_im = A_t_eps_im->ParallelAssemble();

    // Longitudinal: S_z
    auto A_Sz = std::make_shared<mfem::ParBilinearForm>(fes_h1.get());

    A_Sz->AddDomainIntegrator
    (
        new mfem::DiffusionIntegrator(mu_r_inv)
    );

    A_Sz->Assemble();
    A_Sz->Finalize();

    auto S_z = A_Sz->ParallelAssemble();

    // T_z_eps
    auto A_T_z_eps = std::make_shared<mfem::ParBilinearForm>(fes_h1.get());

    A_T_z_eps->AddDomainIntegrator
    (
        new mfem::MassIntegrator(eps_re)
    );

    A_T_z_eps->Assemble();
    A_T_z_eps->Finalize();

    auto T_z_eps = A_T_z_eps->ParallelAssemble();

    // GT (ND → H1)
    auto M_GT = std::make_shared<mfem::ParMixedBilinearForm>
    (
        fes_nd.get(), fes_h1.get() // test ND, probe H1
    );

    M_GT->AddDomainIntegrator
    (
        new mfem::MixedVectorGradientIntegrator(mu_r_inv)
    );

    M_GT->Assemble();
    M_GT->Finalize();

    auto GT = M_GT->ParallelAssemble();

    // ============== Forming of block matrices A и B ==============
    // A11 = S_t - k0²·(T_t_eps_re + i·T_t_eps_im)
    auto A11 = S_t;

    
    
    // HypreParMatrix *tmp_re = T_t_eps_re->Copy(); tmp_re->Scale(k0sq);
    // *A11 -= *tmp_re;
    // delete tmp_re;


    /*********************************************************************/

    // std::cout << "BC mask = " << ToString(pec_bc_mask) << std::endl;

    // int fe_space_order = 2;
	// auto fe_space_dim = submesh->Dimension();

	// auto fe_collection = std::make_shared<ND_FECollection>
	// (
	// 	fe_space_order,
	// 	fe_space_dim
	// );

	// auto fe_hcurl_space = std::make_shared<FiniteElementSpace>
	// (
	// 	&*submesh,
	// 	fe_collection.get()
	// );

    // mfem::Array<int> tdof_pec(0);
    // fe_hcurl_space->GetEssentialTrueDofs(pec_bc_mask, tdof_pec);

    // std::cout << std::format("pec_tdof={}", ToString(tdof_pec)) << std::endl;

    // mfem::GridFunction fe_grid_electric_field(fe_hcurl_space.get());
	// fe_grid_electric_field = 0.0;

	// // Project n x E = 0
	// mfem::Vector fe_grid_zero(fe_space_dim);
	// fe_grid_zero = 3.0;

	// mfem::VectorConstantCoefficient tdof_pec_coefficient(fe_grid_zero);
	// fe_grid_electric_field.ProjectBdrCoefficientTangent
	// (
	// 	tdof_pec_coefficient,
	// 	pec_bc_mask
	// );

    // mfem::ParaViewDataCollection dataset("tdfem", &*submesh);
	// dataset.SetPrefixPath("Efield");
	// dataset.SetDataFormat(VTKFormat::BINARY);
	// dataset.SetHighOrderOutput(true);
	// dataset.RegisterField("E", &fe_grid_electric_field);
	// dataset.SetCycle(0);
	// dataset.SetTime(0);
	// dataset.Save();

    // // Итерация по всем граничным элементам  
    // for (int i = 0; i < submesh->GetNBE(); i++)  
    // {  
    //     // Проверка атрибута  
    //     if (submesh->GetBdrAttribute(i) == 4)  
    //     {  
    //         // Получение вершин граничного элемента  
    //         mfem::Array<int> vertices;  
    //         submesh->GetBdrElement(i)->GetVertices(vertices);  
            
    //         // Вывод координат каждой вершины  
    //         std::cout << "Boundary element " << i << " (attribute 4):" << std::endl;  
    //         for (int j = 0; j < vertices.Size(); j++)  
    //         {  
    //             const double *coords = submesh->GetVertex(vertices[j]);  
                
    //             std::cout << "  Vertex " << vertices[j] << ": ("  << coords[0] << ", " << coords[1];  
                
    //             if (submesh->SpaceDimension() > 2)  
    //             {  
    //                 std::cout << ", " << coords[2];  
    //             }  
                
    //             std::cout << ")" << std::endl;  
    //         }  
            
    //         std::cout << std::endl;  
    //     }  
    // }
    // Mark port boundary for PEC:
    // const int attr_pec = 4;

    // for (int i = 0; i < submesh->GetNBE(); i++)
    // {
    //     submesh->GetBdrElement(i)->SetAttribute(attr_pec);
    // }

    // submesh->SetAttributes();

    // std::cout << "Submesh boundary attributes set. NBE = " 
    //       << submesh->GetNBE() << ", bdr_attributes.Max() = " 
    //       << submesh->bdr_attributes.Max() << std::endl;



    
    // const Array<int>& domain_attrs = submesh->attributes;  
    // for (int i = 0; i < domain_attrs.Size(); i++)  
    // {  
    //     std::cout << "Domain attribute " << i << ": " << domain_attrs[i] << std::endl;  
    // }

    // for (int i = 0; i < submesh->GetNBE(); i++)  
    // {  
    //     int attr = submesh->GetBdrAttribute(i);  
    //     std::cout << "Boundary element " << i << " has attribute " << attr << std::endl;  
    // }

    // const Array<int>& bdr_attrs = submesh->bdr_attributes;  
    // for (int i = 0; i < bdr_attrs.Size(); i++)  
    // {  
    //     std::cout << "Boundary attribute " << i << ": " << bdr_attrs[i] << std::endl;  
    // }




    // std::cout << "submesh bdr attributes size = " 
            //   << submesh->bdr_attributes.Max()
            //   << std::endl; 

    // auto bdr_marker = mfem::Array<int>{submesh->bdr_attributes.Max()};
    // bdr_marker = 0;

    // submesh->MarkExternalBoundaries(bdr_marker);

    // for (int i = 0; i < submesh->GetNBE(); i++)
    // {
    //     auto attr = submesh->GetBdrAttribute(i);

    //     if (bdr_marker[attr-1] == 1)
    //     {
    //         submesh->SetBdrAttribute(i, 5);
    //     }
    // }

    submesh->SetAttributes();


    // for (int attr = 1; attr <= submesh->bdr_attributes.Max(); attr++)
    // {
    //     if (bdr_marker[attr - 1] == 1)
    //     {
    //         std::cout << "Attr " << attr << " used for external boundary" << std::endl;
    //     }
    // }
    // std::cout << bdr_marker << std::endl;

}



int main(int argc, char** argv) 
{
    MPI_Init(&argc, &argv);

    ::testing::InitGoogleTest(&argc, argv);

    int result = RUN_ALL_TESTS(); 
    
    MPI_Finalize();

    return result;
}