/*! \file cpw_characteristic_impedance.cpp
*   \brief Full-wave characteristic impedance of a coplanar waveguide.
*
*   The cross-section is a zero-thickness center strip of width W, gaps S
*   and two coplanar grounds on a substrate of height h and permittivity
*   eps_r. Air lies above the metal and below the substrate (no backside
*   ground). The whole model sits in a PEC box. Propagation comes from the
*   mixed ND+H1 eigenproblem. Z0 is the power-current impedance
*   Zpi = 2 P / |I|^2 used for the microstrip, with I taken around the
*   center strip. eps_eff is (beta / k0)^2.
*
*   Reference, finite substrate. With
*
*     k0 = W / (W + 2 S)
*     k1 = sinh(pi W / (4 h)) / sinh(pi (W + 2 S) / (4 h))
*
*     eps_eff = 1 + (eps_r - 1) / 2 * K(k1)/K'(k1) * K'(k0)/K(k0)
*     Z0      = eta0 / (4 sqrt(eps_eff)) * K'(k0)/K(k0)
*
*   K is computed by the arithmetic-geometric mean. This is the quasi-static
*   map in R. N. Simons, "Coplanar Waveguide Circuits, Components, and
*   Systems", Wiley-IEEE Press, 2001, Section 2.2.3, following C. Veyres and
*   V. Fouad Hanna, Int. J. Electronics, vol. 48, pp. 47-56, 1980. Simons
*   writes the prefactor as 30*pi, i.e. eta0/4 with eta0 = 120*pi ohm.
*   The infinite-substrate limit is C. P. Wen, IEEE Trans. MTT, vol. 17,
*   pp. 1087-1090, 1969. The frequency below is low enough that dispersion
*   is negligible beside the PEC-box and mesh error.
*
*   The geometry is a CPW of about 50 ohm: eps_r = 10, h = 1 mm,
*   W = 1 mm, S = 0.38 mm.
*/

#include "PlanarLine.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>

using namespace mfem;

namespace
{

/*****************************************************************************/

static constexpr double PERMITTIVITY = 10.0;
static constexpr double HEIGHT = 1.0e-3;
static constexpr double WIDTH = 1.0e-3;
static constexpr double GAP = 0.38e-3;
static constexpr double FREQUENCY = 2.0e9;
static constexpr double HALF_WIDTH = 20.0e-3;
static constexpr double AIR_HEIGHT = 12.0e-3;
static constexpr double GROWTH = 1.55;
static constexpr int STRIP_ELEMENTS = 8;
static constexpr int GAP_HALF_ELEMENTS = 8;
static constexpr int GROUND_ELEMENTS = 14;
static constexpr int SUBSTRATE_ELEMENTS = 8;
static constexpr int AIR_ELEMENTS = 10;
static constexpr int ORDER = 3;


/*****************************************************************************/

/*! \struct ConformalResult
*   \brief Quasi-static CPW parameters from the conformal map.
*/
struct ConformalResult
{
	double eps_eff = 0.0; //!< effective permittivity
	double impedance = 0.0; //!< Z0 with eta0 = mu0*c0, ohm
	double impedance_simons = 0.0; //!< Z0 with the 30*pi convention, ohm
};

/*****************************************************************************/

/*! \brief Complete elliptic integral K(k) by the arithmetic-geometric mean.
*   \param modulus elliptic modulus k in [0, 1)
*   \return K(k)
*/
double CompleteEllipticK(double modulus)
{
	double arithmetic = 1.0;
	double geometric = std::sqrt(std::max(0.0, 1.0 - modulus * modulus));
	for (int iteration = 0; iteration < 40; ++iteration)
	{
		if (std::abs(arithmetic - geometric) <= 1.0e-15 * arithmetic)
		{
			break;
		}
		const double next_arithmetic = 0.5 * (arithmetic + geometric);
		const double next_geometric = std::sqrt(arithmetic * geometric);
		arithmetic = next_arithmetic;
		geometric = next_geometric;
	}
	return 0.5 * M_PI / arithmetic;
}

/*****************************************************************************/

/*! \brief Ratio K(k)/K'(k).
*   \param modulus elliptic modulus k in (0, 1)
*   \return K(k)/K'(k)
*/
double EllipticRatio(double modulus)
{
	const double complement = std::sqrt(1.0 - modulus * modulus);
	return CompleteEllipticK(modulus) / CompleteEllipticK(complement);
}

/*****************************************************************************/

/*! \brief Conformal-mapping Z0 and eps_eff of an unbacked CPW.
*   \param width center-strip width W
*   \param gap slot width S
*   \param height substrate thickness h
*   \param permittivity substrate relative permittivity
*   \return effective permittivity and characteristic impedance
*/
ConformalResult ConformalCpw
(
	double width,
	double gap,
	double height,
	double permittivity
)
{
	const double shape = width / (width + 2.0 * gap);
	const double substrate = std::sinh(M_PI * width / (4.0 * height)) /
		std::sinh(M_PI * (width + 2.0 * gap) / (4.0 * height));
	const double filling = EllipticRatio(substrate) / EllipticRatio(shape);
	const double eps_eff = 1.0 + 0.5 * (permittivity - 1.0) * filling;
	const double shape_factor = 1.0 / EllipticRatio(shape);

	ConformalResult result;
	result.eps_eff = eps_eff;
	result.impedance = planar::FREE_SPACE_IMPEDANCE / 4.0 * shape_factor /
		std::sqrt(eps_eff);
	result.impedance_simons = 30.0 * M_PI * shape_factor / std::sqrt(eps_eff);
	return result;
}

/*****************************************************************************/

/*! \brief Check the elliptic integral and Wen's infinite-substrate limit. */
void ValidateConformalMapping(const ConformalResult &reference)
{
	EXPECT_NEAR(EllipticRatio(std::sqrt(0.5)), 1.0, 1.0e-12);
	EXPECT_NEAR(CompleteEllipticK(0.5), 1.685750354812596, 1.0e-12);

	const auto infinite = ConformalCpw(WIDTH, GAP, 1.0e3, PERMITTIVITY);
	EXPECT_NEAR(infinite.eps_eff, 0.5 * (PERMITTIVITY + 1.0), 1.0e-9);
	EXPECT_NEAR
	(
		reference.impedance, reference.impedance_simons,
		0.001 * reference.impedance_simons
	);
}

/*****************************************************************************/

/*! \brief Graded unbacked CPW cross-section in a PEC box.
*   \param abscissae filled with the vertical mesh lines
*   \param ordinates filled with the horizontal mesh lines
*   \return serial mesh
*/
Mesh BuildCpwMesh
(
	std::vector<double> &abscissae,
	std::vector<double> &ordinates
)
{
	const double edge = 0.5 * WIDTH;
	const double gap_middle = edge + 0.5 * GAP;
	const double ground = edge + GAP;
	auto positive = planar::GeometricNodes
	(
		0.0, edge, STRIP_ELEMENTS, GROWTH, false
	);
	planar::AppendNodes
	(
		positive,
		planar::GeometricNodes
		(
			edge, gap_middle, GAP_HALF_ELEMENTS, GROWTH, true
		)
	);
	planar::AppendNodes
	(
		positive,
		planar::GeometricNodes
		(
			gap_middle, ground, GAP_HALF_ELEMENTS, GROWTH, false
		)
	);
	planar::AppendNodes
	(
		positive,
		planar::GeometricNodes(ground, HALF_WIDTH, GROUND_ELEMENTS, GROWTH, true)
	);

	auto spec = planar::CrossSection{};
	spec.x = planar::Mirror(positive);
	spec.y = planar::GeometricNodes
	(
		-AIR_HEIGHT, 0.0, AIR_ELEMENTS, GROWTH, false
	);
	planar::AppendNodes
	(
		spec.y,
		planar::GeometricNodes(0.0, HEIGHT, SUBSTRATE_ELEMENTS, GROWTH, false)
	);
	planar::AppendNodes
	(
		spec.y,
		planar::GeometricNodes
		(
			HEIGHT, HEIGHT + AIR_HEIGHT, AIR_ELEMENTS, GROWTH, true
		)
	);
	spec.substrate_y0 = 0.0;
	spec.substrate_y1 = HEIGHT;
	spec.slit_y = HEIGHT;
	spec.slits.push_back
	(
		{-edge, edge, planar::STRIP_LOWER, planar::STRIP_UPPER}
	);
	// Grounds run out to the side walls and share the shield attribute.
	// Only the center strip is integrated for the signal current.
	spec.slits.push_back
	(
		{-HALF_WIDTH, -ground, planar::SHIELD, planar::SHIELD}
	);
	spec.slits.push_back
	(
		{ground, HALF_WIDTH, planar::SHIELD, planar::SHIELD}
	);
	spec.shield_attribute = planar::SHIELD;
	abscissae = spec.x;
	ordinates = spec.y;
	return planar::BuildCrossSection(spec);
}

/*****************************************************************************/

/*! \brief Counterclockwise loop around the center strip, through the gaps.
*   \return four segments enclosing only the signal conductor
*/
std::vector<planar::CurrentSegment> StripLoop(void)
{
	const double xc = 0.5 * WIDTH + 0.5 * GAP;
	const double y_below = 0.45 * HEIGHT;
	const double y_above = HEIGHT + 0.5 * GAP;
	return
	{
		{-xc, y_below, xc, y_below},
		{xc, y_below, xc, y_above},
		{xc, y_above, -xc, y_above},
		{-xc, y_above, -xc, y_below}
	};
}

/*****************************************************************************/

/*! \brief Write computed and conformal-mapping values next to the test.
*   \param result full-wave mode
*   \param reference conformal-mapping values
*/
void WriteReport
(
	const planar::QuasiTemResult &result,
	const ConformalResult &reference
)
{
	int rank = 0;
	MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	if (rank != 0)
	{
		return;
	}

	const auto output = std::filesystem::path(TEST_SOURCE_DIR) / "output";
	std::filesystem::create_directories(output);
	auto csv = std::ofstream(output / "cpw_characteristic_impedance.csv");
	csv << std::setprecision(16);
	csv << "quantity,computed,reference,absolute_error,relative_error\n";
	const auto row = [&csv](const char *name, double computed, double analytic)
	{
		const double absolute = computed - analytic;
		csv << name << ',' << computed << ',' << analytic << ','
			<< absolute << ',' << absolute / analytic << '\n';
	};
	row("eps_eff", result.eps_eff, reference.eps_eff);
	row("Z0_ohm", result.impedance.real(), reference.impedance);

	std::cout << std::setprecision(10)
		<< "CPW full-wave at " << FREQUENCY / 1.0e9 << " GHz: "
		<< "W=" << WIDTH << " m, S=" << GAP << " m, h=" << HEIGHT
		<< " m, eps_r=" << PERMITTIVITY
		<< ", elements=" << result.elements
		<< ", dofs=" << result.dofs << "\n"
		<< "  eps_eff fem=" << result.eps_eff
		<< "  map=" << reference.eps_eff
		<< "  rel=" << (result.eps_eff - reference.eps_eff) / reference.eps_eff
		<< "\n  Zpi     fem=" << result.impedance
		<< "  map=" << reference.impedance
		<< "  simons=" << reference.impedance_simons
		<< "  rel=" << (result.impedance.real() - reference.impedance) /
			reference.impedance
		<< "\n  beta=" << result.beta << " alpha=" << result.alpha
		<< " I=" << result.current << " P=" << result.power
		<< std::endl;
}

/*****************************************************************************/

TEST(Coplanar, CharacteristicImpedance)
{
	const auto reference = ConformalCpw(WIDTH, GAP, HEIGHT, PERMITTIVITY);
	ValidateConformalMapping(reference);

	auto abscissae = std::vector<double>{};
	auto ordinates = std::vector<double>{};
	auto mesh = BuildCpwMesh(abscissae, ordinates);
	auto permittivity = Vector(2);
	permittivity(planar::MATERIAL_SUBSTRATE - 1) = PERMITTIVITY;
	permittivity(planar::MATERIAL_AIR - 1) = 1.0;
	auto epsilon = PWConstCoefficient(permittivity);
	const double beta_guess =
		femem::constants::Wavenumber(FREQUENCY) * std::sqrt(reference.eps_eff);
	const auto result = planar::AnalyzeQuasiTem
	(
		mesh, epsilon, FREQUENCY, beta_guess, ORDER, 1, 5,
		abscissae, ordinates, StripLoop()
	);
	WriteReport(result, reference);

	EXPECT_GT(result.power.real(), 0.0);
	EXPECT_GT(result.impedance.real(), 0.0);
	EXPECT_NEAR(result.alpha, 0.0, 1.0e-3 * result.beta);
	EXPECT_NEAR
	(
		result.eps_eff, reference.eps_eff,
		planar::RELATIVE_TOLERANCE * reference.eps_eff
	);
	EXPECT_NEAR
	(
		result.impedance.real(), reference.impedance,
		planar::RELATIVE_TOLERANCE * reference.impedance
	);
	EXPECT_NEAR(result.impedance.imag(), 0.0, 0.02 * reference.impedance);
}

/*****************************************************************************/

} // namespace

/*****************************************************************************/

/*! \brief Initialize MPI, HYPRE, SLEPc and GoogleTest and run the test.
*   \param argc argument count
*   \param argv argument values
*   \return GoogleTest result
*/
int main(int argc, char **argv)
{
	MPI_Init(&argc, &argv);
	Hypre::Init();
	MFEMInitializeSlepc();
	::testing::InitGoogleTest(&argc, argv);

	const int result = RUN_ALL_TESTS();

	MFEMFinalizeSlepc();
	MPI_Finalize();
	return result;
}

/*****************************************************************************/
