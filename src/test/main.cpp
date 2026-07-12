/*! \file main.cpp
*   \brief Shared entry point for all unit tests.
*
*   Initialises MPI, HYPRE and GoogleTest, then runs all registered tests.
*/

#include <gtest/gtest.h>
#include <mfem.hpp>
#include <mpi.h>

using namespace mfem;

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

/*****************************************************************************/
