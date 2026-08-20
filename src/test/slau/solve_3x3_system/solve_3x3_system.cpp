/*! \file solve_3x3_system.cpp
*   \brief Test of solving a small 3x3 linear system with MFEM.
*
*   Solves A x = b with the classical tridiagonal 3x3 matrix via the
*   MFEM LU factorization and checks both the solution and the residual.
*/

#include <gtest/gtest.h>
#include <mfem.hpp>
#include <mpi.h>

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
