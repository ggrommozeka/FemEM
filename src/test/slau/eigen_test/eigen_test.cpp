/*! \file eigen_test.cpp
*   \brief Test of assembling FEM matrices on a serial mesh.
*
*   Builds an L2 finite element space on a 2D quadrilateral mesh and
*   assembles the diffusion operator with a constant coefficient.
*/

#include <format>

#include <gtest/gtest.h>
#include <memory>
#include <mfem.hpp>
#include <mpi.h>

using namespace mfem;

/*****************************************************************************/

TEST(MFEM_SLAU, EigenTest)
{
    auto mesh = std::make_unique<Mesh>(2, 2, Element::QUADRILATERAL);

    int fe_space_order = 2;
    auto fe_space_dim = mesh->Dimension();

    std::cout << std::format("--> fe_space_order={}, mesh dim={}",
                             fe_space_order, fe_space_dim) << std::endl;

    auto fe_collection = std::make_shared<L2_FECollection>
    (
        fe_space_order,
        fe_space_dim
    );

    auto fe_L2_space = std::make_shared<mfem::FiniteElementSpace>
    (
        &*mesh.get(), fe_collection.get()
    );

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
