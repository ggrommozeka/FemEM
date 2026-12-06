/*! \file microstrip_characteristic_impedance.cpp
*   \brief Full-wave characteristic impedance of a single microstrip.
*
*   The cross-section is generated in this test: a zero-thickness strip of
*   width W on a substrate of height h and permittivity eps_r, inside a PEC
*   box. The mixed ND+H1 eigenproblem supplies beta. Z0 is the power-current
*   impedance Zpi = 2 P / |I|^2, with I the contour integral of Ht around
*   the strip. That is the same definition as the previous coupled-microstrip
*   test.
*
*   Reference. Quasi-static eps_eff and Z0 are the Hammerstad-Jensen model,
*   E. Hammerstad and O. Jensen, "Accurate Models for Microstrip
*   Computer-Aided Design", IEEE MTT-S Digest, 1980, pp. 407-409.
*   Dispersion of eps_eff is the Kirschning-Jansen model, M. Kirschning and
*   R. H. Jansen, Electronics Letters, vol. 18, no. 6, pp. 272-273, 1982.
*   At the frequency used here the dispersion shift is a fraction of a
*   percent, so the comparison is the low-frequency limit of the full-wave
*   mode. The remaining discrepancy is the PEC box and the mesh.
*
*   The line is a 50 ohm alumina microstrip: eps_r = 9.9, h = 0.635 mm,
*   W = 0.610 mm.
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

static constexpr double PERMITTIVITY = 9.9;
static constexpr double HEIGHT = 0.635e-3;
static constexpr double WIDTH = 0.610e-3;
static constexpr double FREQUENCY = 2.0e9;
static constexpr double HALF_WIDTH = 12.0e-3;
static constexpr double COVER = 10.0e-3;
static constexpr double GROWTH = 1.55;
static constexpr int STRIP_ELEMENTS = 8;
static constexpr int OUTER_ELEMENTS = 16;
static constexpr int SUBSTRATE_ELEMENTS = 8;
static constexpr int AIR_ELEMENTS = 14;
static constexpr int ORDER = 2;


/*****************************************************************************/

/*! \struct MicrostripReference
*   \brief Hammerstad-Jensen impedance and Kirschning-Jansen permittivity.
*/
struct MicrostripReference
{
	double eps_static = 0.0; //!< Hammerstad-Jensen eps_eff(0)
	double eps_eff = 0.0; //!< Kirschning-Jansen eps_eff(f)
	double impedance = 0.0; //!< Hammerstad-Jensen Z0, ohm
	double dispersion = 0.0; //!< relative KJ shift of eps_eff
};

/*****************************************************************************/

/*! \brief Hammerstad-Jensen static model and Kirschning-Jansen eps_eff(f).
*   \param width strip width W
*   \param height substrate height h
*   \param permittivity substrate relative permittivity
*   \param frequency operating frequency, Hz
*   \return static and dispersive reference values
*/
MicrostripReference MicrostripFormula
(
	double width,
	double height,
	double permittivity,
	double frequency
)
{
	const double ratio = width / height;
	const double a = 1.0 + (1.0 / 49.0) * std::log
		(
			(std::pow(ratio, 4) + std::pow(ratio / 52.0, 2)) /
			(std::pow(ratio, 4) + 0.432)
		) + (1.0 / 18.7) * std::log(1.0 + std::pow(ratio / 18.1, 3));
	const double b = 0.564 *
		std::pow((permittivity - 0.9) / (permittivity + 3.0), 0.053);
	const double eps_static = 0.5 * (permittivity + 1.0) +
		0.5 * (permittivity - 1.0) * std::pow(1.0 + 10.0 / ratio, -a * b);
	const double shape = 6.0 + (2.0 * M_PI - 6.0) *
		std::exp(-std::pow(30.666 / ratio, 0.7528));
	const double air_impedance = planar::FREE_SPACE_IMPEDANCE / (2.0 * M_PI) *
		std::log(shape / ratio + std::sqrt(1.0 + std::pow(2.0 / ratio, 2)));

	// fn = f[GHz] * h[mm] = f[Hz] * h[m] * 1e-6.
	const double normalized = 1.0e-6 * frequency * height;
	const double p1 = 0.27488 +
		(0.6315 + 0.525 / std::pow(1.0 + 0.0157 * normalized, 20.0)) * ratio -
		0.065683 * std::exp(-8.7513 * ratio);
	const double p2 = 0.33622 * (1.0 - std::exp(-0.03442 * permittivity));
	const double p3 = 0.0363 * std::exp(-4.6 * ratio) *
		(1.0 - std::exp(-std::pow(normalized / 38.7, 4.97)));
	const double p4 = 1.0 + 2.751 *
		(1.0 - std::exp(-std::pow(permittivity / 15.916, 8.0)));
	const double dispersion_factor = p1 * p2 *
		std::pow((0.1844 + p3 * p4) * normalized, 1.5763);
	const double eps_eff = permittivity -
		(permittivity - eps_static) / (1.0 + dispersion_factor);

	MicrostripReference reference;
	reference.eps_static = eps_static;
	reference.eps_eff = eps_eff;
	reference.impedance = air_impedance / std::sqrt(eps_static);
	reference.dispersion = (eps_eff - eps_static) / eps_static;
	return reference;
}

/*****************************************************************************/

/*! \brief Graded microstrip cross-section in a PEC box.
*   \param abscissae filled with the vertical mesh lines
*   \param ordinates filled with the horizontal mesh lines
*   \return serial mesh
*/
Mesh BuildMicrostripMesh
(
	std::vector<double> &abscissae,
	std::vector<double> &ordinates
)
{
	const double edge = 0.5 * WIDTH;
	auto positive = planar::GeometricNodes
	(
		0.0, edge, STRIP_ELEMENTS, GROWTH, false
	);
	planar::AppendNodes
	(
		positive,
		planar::GeometricNodes(edge, HALF_WIDTH, OUTER_ELEMENTS, GROWTH, true)
	);

	auto spec = planar::CrossSection{};
	spec.x = planar::Mirror(positive);
	spec.y = planar::GeometricNodes
	(
		0.0, HEIGHT, SUBSTRATE_ELEMENTS, GROWTH, false
	);
	planar::AppendNodes
	(
		spec.y,
		planar::GeometricNodes(HEIGHT, HEIGHT + COVER, AIR_ELEMENTS, GROWTH, true)
	);
	spec.substrate_y0 = 0.0;
	spec.substrate_y1 = HEIGHT;
	spec.slit_y = HEIGHT;
	spec.slits.push_back
	(
		{-edge, edge, planar::STRIP_LOWER, planar::STRIP_UPPER}
	);
	spec.shield_attribute = planar::SHIELD;
	abscissae = spec.x;
	ordinates = spec.y;
	return planar::BuildCrossSection(spec);
}

/*****************************************************************************/

/*! \brief Counterclockwise loop around the strip, off the metal edge.
*   \return four segments enclosing only the signal conductor
*/
std::vector<planar::CurrentSegment> StripLoop(void)
{
	const double xc = 0.5 * WIDTH + 0.8 * HEIGHT;
	const double y_below = 0.4 * HEIGHT;
	const double y_above = HEIGHT + 0.8 * HEIGHT;
	return
	{
		{-xc, y_below, xc, y_below},
		{xc, y_below, xc, y_above},
		{xc, y_above, -xc, y_above},
		{-xc, y_above, -xc, y_below}
	};
}

/*****************************************************************************/

/*! \brief Write computed and reference values next to the test.
*   \param result full-wave mode
*   \param reference closed-form values
*/
void WriteReport
(
	const planar::QuasiTemResult &result,
	const MicrostripReference &reference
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
	auto csv = std::ofstream(output / "microstrip_characteristic_impedance.csv");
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
		<< "Microstrip full-wave at " << FREQUENCY / 1.0e9 << " GHz: "
		<< "W=" << WIDTH << " m, h=" << HEIGHT
		<< " m, eps_r=" << PERMITTIVITY
		<< ", elements=" << result.elements
		<< ", dofs=" << result.dofs << "\n"
		<< "  eps_eff fem=" << result.eps_eff
		<< "  KJ=" << reference.eps_eff
		<< "  static=" << reference.eps_static
		<< "  KJ_shift=" << reference.dispersion
		<< "  rel=" << (result.eps_eff - reference.eps_eff) / reference.eps_eff
		<< "\n  Zpi     fem=" << result.impedance
		<< "  HJ=" << reference.impedance
		<< "  rel=" << (result.impedance.real() - reference.impedance) /
			reference.impedance
		<< "\n  beta=" << result.beta << " alpha=" << result.alpha
		<< " I=" << result.current << " P=" << result.power
		<< std::endl;
}

/*****************************************************************************/

TEST(Microstrip, CharacteristicImpedance)
{
	const auto reference = MicrostripFormula
	(
		WIDTH, HEIGHT, PERMITTIVITY, FREQUENCY
	);
	const auto static_limit = MicrostripFormula
	(
		WIDTH, HEIGHT, PERMITTIVITY, 0.0
	);
	EXPECT_NEAR(static_limit.eps_eff, static_limit.eps_static, 1.0e-12);
	EXPECT_LT(std::abs(reference.dispersion), 0.01);

	auto abscissae = std::vector<double>{};
	auto ordinates = std::vector<double>{};
	auto mesh = BuildMicrostripMesh(abscissae, ordinates);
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
