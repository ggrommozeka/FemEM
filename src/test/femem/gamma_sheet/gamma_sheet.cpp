/*! \file gamma_sheet.cpp
*   \brief The outgoing sheet is +j beta above cutoff and +alpha below.
*/

#include "femem/result/Gamma.hpp"

#include <cmath>
#include <complex>
#include <gtest/gtest.h>
#include <mpi.h>

TEST(Gamma, OutgoingSheet)
{
	const double k0 = 100.0;
	const double kc2 = 80.0 * 80.0;
	const auto above = femem::result::OutgoingFromCutoff(k0, kc2);
	EXPECT_NEAR(above.real(), 0.0, 1.0e-12);
	EXPECT_NEAR(above.imag(), std::sqrt(k0 * k0 - kc2), 1.0e-12);

	const auto below = femem::result::OutgoingFromCutoff(40.0, kc2);
	EXPECT_NEAR(below.real(), std::sqrt(kc2 - 40.0 * 40.0), 1.0e-12);
	EXPECT_NEAR(below.imag(), 0.0, 1.0e-12);

	const auto at_cutoff = femem::result::OutgoingFromCutoff(80.0, kc2);
	EXPECT_NEAR(at_cutoff.real(), 0.0, 1.0e-12);
	EXPECT_NEAR(at_cutoff.imag(), 0.0, 1.0e-12);

	const auto propagating = femem::result::OutgoingGamma(
		std::complex<double>{-36.0, 0.0});
	EXPECT_NEAR(propagating.real(), 0.0, 1.0e-12);
	EXPECT_NEAR(propagating.imag(), 6.0, 1.0e-12);

	const auto evanescent = femem::result::OutgoingGamma(
		std::complex<double>{25.0, 0.0});
	EXPECT_NEAR(evanescent.real(), 5.0, 1.0e-12);
	EXPECT_NEAR(evanescent.imag(), 0.0, 1.0e-12);

	const double epsilon_r = 2.25;
	const auto filled = femem::result::OutgoingFromCutoff(k0, kc2, epsilon_r, 1.0);
	EXPECT_NEAR(filled.real(), 0.0, 1.0e-12);
	EXPECT_NEAR(
		filled.imag(),
		std::sqrt(k0 * k0 * epsilon_r - kc2),
		1.0e-12);
}

int main(int argc, char **argv)
{
	MPI_Init(&argc, &argv);
	::testing::InitGoogleTest(&argc, argv);
	const int result = RUN_ALL_TESTS();
	MPI_Finalize();
	return result;
}
