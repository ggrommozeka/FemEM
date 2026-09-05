/*! \file part_filled_port_extract.cpp
*   \brief Test of a partially-filled waveguide mesh with port extraction.
*
*   Builds a 3D partially-filled waveguide mesh (dielectric slab + air)
*   with marked volume materials and boundary ports, extracts a standalone
*   2D triangular mesh for every marked boundary surface, verifies the
*   material and segment attributes of the ports, and saves everything as
*   ParaView collections next to this test.
*/

#include "../Auxiliary.hpp"

#include <cstdlib>
#include <fstream>
#include <gtest/gtest.h>
#include <map>
#include <memory>
#include <mpi.h>
#include <set>
#include <vector>

using namespace mfem;

/*! \brief Partially-filled waveguide: mesh + port extraction + PVTK export.
*
*  Creates the fully marked mesh (volume attributes: 1 = dielectric,
*  2 = air; boundary attributes: 1 = port1, 2 = port2, 3 = walls),
*  extracts a standalone 2D mesh for every marked surface, checks the
*  inherited material and wall-segment attributes of the ports, saves
*  each port and the volume collection into the folder of this test.
*/
TEST(Eigen, PartFilled_PortExtract)
{
    MPI_Comm comm = MPI_COMM_WORLD;
    int rank;
    MPI_Comm_rank(comm, &rank);

    int order = 2;

    // Create 3D partially-filled waveguide mesh (OpenParEM defaults)
    const std::array<double, 3> size = {0.02, 0.009, 0.04};
    const std::array<double, 3> step = {0.0005, 0.0005, 0.0005};
    const double slab_thickness = 0.0045;
    Mesh mesh = PartiallyFilledWaveguideMesh(size, step, slab_thickness);

    if (rank == 0)
    {
        std::cout << "\n=== Partially-Filled Waveguide Mesh ===\n"
                  << "Elements: " << mesh.GetNE() << "\n"
                  << "Volume attrs: 1=dielectric, 2=air\n"
                  << "Boundary attrs: 1=port1, 2=port2, 3=walls\n"
                  << std::endl;
    }

    // Extract a standalone 2D mesh for every marked boundary surface
    std::map<int, Mesh> ports = ExtractPortMeshes(mesh);

    EXPECT_TRUE(ports.count(1)) << "port1 mesh was not extracted";
    EXPECT_TRUE(ports.count(2)) << "port2 mesh was not extracted";

    for (auto &[attr, port] : ports)
    {
        std::set<int> mat_attrs;
        for (int e = 0; e < port.GetNE(); e++)
        {
            mat_attrs.insert(port.GetAttribute(e));
        }

        std::set<int> seg_attrs;
        for (int i = 0; i < port.GetNBE(); i++)
        {
            seg_attrs.insert(port.GetBdrAttribute(i));
        }

        EXPECT_GT(port.GetNE(), 0) << "surface " << attr << " is empty";
        EXPECT_GT(port.GetNBE(), 0) << "surface " << attr << " has no perimeter";

        // Ports must carry both materials and inherit the wall marking
        if (attr == 1 || attr == 2)
        {
            EXPECT_TRUE(mat_attrs.count(1))
                << "port " << attr << ": dielectric missing on cross-section";
            EXPECT_TRUE(mat_attrs.count(2))
                << "port " << attr << ": air missing on cross-section";
            EXPECT_EQ(seg_attrs, (std::set<int>{3}))
                << "port " << attr << ": wall segments not inherited";
        }

        if (rank == 0)
        {
            std::cout << "Surface " << attr << ": "
                      << port.GetNE() << " triangles, "
                      << port.GetNBE() << " perimeter segments, materials {";
            for (int m : mat_attrs) std::cout << m << " ";
            std::cout << "}, segments {";
            for (int s : seg_attrs) std::cout << s << " ";
            std::cout << "}" << std::endl;
        }

        // L2 scalar field: element material attribute on the port
        L2_FECollection port_fec(0, port.Dimension());
        FiniteElementSpace port_fes(&port, &port_fec);
        GridFunction port_mat(&port_fes);
        for (int e = 0; e < port.GetNE(); e++)
        {
            port_mat(e) = port.GetAttribute(e);
        }

        // Save via ParaViewDataCollection into the folder of this test
        ParaViewDataCollection pdc(
            "PartFilled_port" + std::to_string(attr), &port);
        pdc.SetPrefixPath(TEST_SOURCE_DIR "/");
        pdc.SetHighOrderOutput(true);
        pdc.SetLevelsOfDetail(order);
        pdc.SetDataFormat(VTKFormat::BINARY);
        pdc.SetCycle(0);
        pdc.RegisterField("material", &port_mat);
        pdc.Save();
    }

    if (rank == 0)
    {
        std::cout << "\nSaved port collections into " << TEST_SOURCE_DIR
                  << std::endl;
    }

    // Volume mesh export (parallel) for visual inspection
    ParMesh *pmesh = new ParMesh(comm, mesh);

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
