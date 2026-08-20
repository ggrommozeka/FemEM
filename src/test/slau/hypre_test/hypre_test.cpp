/*! \file hypre_test.cpp
*   \brief Test of a parallel HYPRE matrix-vector product.
*
*   Builds a distributed tridiagonal HypreParMatrix with uniform row
*   partitioning and multiplies it by a unit vector.
*/

#include <algorithm>

#include <gtest/gtest.h>
#include <mfem.hpp>
#include <mpi.h>

using namespace mfem;

/*****************************************************************************/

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
