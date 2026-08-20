/*! \file part_filled_port_extract.cpp
*   \brief Test of a partially-filled waveguide mesh with port extraction.
*
*   Builds a 3D partially-filled waveguide mesh (dielectric slab + air),
*   marks volume materials and boundary ports, and saves the mesh with the
*   material field as a ParaView collection next to this test.
*/

#include "../Auxiliary.hpp"

#include <cstdlib>
#include <fstream>
#include <gtest/gtest.h>
#include <memory>
#include <mpi.h>
#include <vector>

using namespace mfem;

/*! \brief Partially-filled waveguide: mesh + material field + PVTK export.
*
*  Creates the mesh, assigns volume attributes (1 = dielectric, 2 = air)
*  and boundary attributes (1 = port1, 2 = port2, 3 = walls), then saves
*  the collection into the folder of this test.
*/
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

    // Save via ParaViewDataCollection into the folder of this test
    ParaViewDataCollection dc("PartFilled_mesh", pmesh);
    dc.SetPrefixPath(TEST_SOURCE_DIR "/");
    dc.SetHighOrderOutput(true);
    dc.SetLevelsOfDetail(order);
    dc.SetDataFormat(VTKFormat::BINARY);
    dc.SetCycle(0);
    dc.RegisterField("material", &mat_attr);
    dc.Save();

    if (rank == 0)
    {
        std::cout << "Saved " << TEST_SOURCE_DIR
                  << "/PartFilled_mesh.pvd\n" << std::endl;
    }

    delete pmesh;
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
