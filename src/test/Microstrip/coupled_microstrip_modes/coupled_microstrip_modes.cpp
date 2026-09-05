/*! \file coupled_microstrip_modes.cpp
*   \brief Pure MFEM eigenmode test for the coupled-microstrip tutorial mesh.
*
*   Loads the OpenParEM tutorial data as input fixtures, independently builds
*   the mixed transverse/longitudinal MFEM eigenproblem, reconstructs the
*   magnetic field, and verifies propagation constants and PI impedances.
*/

#include "../../RectangularWaveguide/Auxiliary.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <gtest/gtest.h>
#include <iterator>
#include <limits>
#include <mpi.h>
#include <set>
#include <string>
#include <vector>

using namespace mfem;

namespace
{

/*****************************************************************************/

static constexpr double FREQUENCY = 40.11e9;
static constexpr double AIR_PERMITTIVITY = 1.0006;
static constexpr double ALUMINA_PERMITTIVITY = 9.8;
static constexpr double COMMON_EFFECTIVE_INDEX = 2.9418411;
static constexpr double DIFFERENTIAL_EFFECTIVE_INDEX = 2.8234839;
static constexpr double COMMON_IMPEDANCE = 25.279915;
static constexpr double DIFFERENTIAL_IMPEDANCE = 85.127309;
static constexpr double VACUUM_PERMEABILITY = 4.0e-7 * M_PI;

/*****************************************************************************/

/*! \struct ModeResult
*   \brief Computed fields and transmission-line quantities for one mode.
*/
struct ModeResult
{
	int index = -1; //!< SLEPc eigenpair index
	double effective_index = 0.0; //!< beta divided by k0
	std::complex<double> current1; //!< current around the left conductor
	std::complex<double> current2; //!< current around the right conductor
	std::complex<double> power; //!< complex longitudinal power
	std::complex<double> impedance; //!< PI modal impedance
};

/*****************************************************************************/

/*! \brief Return the directory containing the immutable tutorial fixtures.
*   \return absolute fixture directory
*/
std::filesystem::path FixtureDirectory(void)
{
	return std::filesystem::path(TEST_PROJECT_DIR) / "extern" / "sources" /
		"OpenParEM" / "tutorials" / "OpenParEM2D" / "coupled_microstrip";
}

/*****************************************************************************/

/*! \brief Read a text fixture completely.
*   \param path fixture path
*   \return fixture contents
*/
std::string ReadText(const std::filesystem::path& path)
{
	auto stream = std::ifstream(path);
	EXPECT_TRUE(stream.is_open()) << "cannot open fixture " << path;
	return {std::istreambuf_iterator<char>(stream),
		std::istreambuf_iterator<char>()};
}

/*****************************************************************************/

/*! \brief Validate the material and directed integration-path fixtures. */
void ValidateInputDescriptions(void)
{
	const auto directory = FixtureDirectory();
	const auto materials = ReadText(directory / "local_materials.txt");
	const auto modes = ReadText(directory / "coupled_microstrip_modes.txt");

	EXPECT_NE(materials.find("name=air"), std::string::npos);
	EXPECT_NE(materials.find("er=1.0006"), std::string::npos);
	EXPECT_NE(materials.find("name=alumina"), std::string::npos);
	EXPECT_NE(materials.find("er=9.8"), std::string::npos);
	EXPECT_NE(modes.find("name=i1"), std::string::npos);
	EXPECT_NE(modes.find("name=i2"), std::string::npos);
	EXPECT_NE(modes.find("name=v1"), std::string::npos);
	EXPECT_NE(modes.find("name=v2"), std::string::npos);
	EXPECT_NE(modes.find("closed=true"), std::string::npos);
}

/*****************************************************************************/

/*! \brief Check tutorial mesh materials, conductor holes, and PEC boundary.
*   \param mesh loaded coupled-microstrip mesh
*/
void ValidateMesh(const Mesh& mesh)
{
	EXPECT_EQ(mesh.Dimension(), 2);
	EXPECT_EQ(mesh.SpaceDimension(), 2);
	EXPECT_GT(mesh.GetNE(), 0);
	EXPECT_GT(mesh.GetNBE(), 0);

	auto attributes = std::set<int>{};
	for (int element = 0; element < mesh.GetNE(); ++element)
	{
		attributes.insert(mesh.GetAttribute(element));
	}
	EXPECT_EQ(attributes, (std::set<int>{24, 25}));

	// The Gmsh file has no line elements. MFEM must recover the outer and
	// two inner PEC contours from the triangular topology.
	EXPECT_GE(mesh.GetNBE(), 20);
}

/*****************************************************************************/

/*! \brief Mark each oriented side of both conductor contours.
*   \param mesh coupled-microstrip mesh
*/
void MarkConductorContours(Mesh& mesh)
{
	constexpr double tolerance = 1e-10;
	for (int boundary = 0; boundary < mesh.GetNBE(); ++boundary)
	{
		Array<int> vertices;
		mesh.GetBdrElementVertices(boundary, vertices);
		const auto* first = mesh.GetVertex(vertices[0]);
		const auto* second = mesh.GetVertex(vertices[1]);
		const double x = 0.5 * (first[0] + second[0]);
		const double y = 0.5 * (first[1] + second[1]);

		int attribute = 9;
		const bool left = x >= -0.0015 - tolerance &&
			x <= -0.0005 + tolerance && y >= -tolerance &&
			y <= 0.0003 + tolerance;
		const bool right = x >= 0.0005 - tolerance &&
			x <= 0.0015 + tolerance && y >= -tolerance &&
			y <= 0.0003 + tolerance;
		if (left || right)
		{
			const int offset = right ? 4 : 0;
			if (std::abs(y) < tolerance) attribute = offset + 1;
			else if (std::abs(x - (right ? 0.0015 : -0.0005)) < tolerance)
				attribute = offset + 2;
			else if (std::abs(y - 0.0003) < tolerance) attribute = offset + 3;
			else if (std::abs(x - (right ? 0.0005 : -0.0015)) < tolerance)
				attribute = offset + 4;
		}
		mesh.GetBdrElement(boundary)->SetAttribute(attribute);
	}
	mesh.SetAttributes();
}

/*****************************************************************************/

/*! \brief Select the two quasi-TEM modes nearest the tutorial references.
*   \param propagation computed square roots of minus eigenvalues
*   \param wavenumber free-space wavenumber
*   \return effective indices sorted from common to differential mode
*/
std::vector<ModeResult> SelectModes
(
	const std::vector<std::complex<double>>& propagation,
	double wavenumber
)
{
	auto candidates = std::vector<ModeResult>{};
	for (int mode = 0; mode < static_cast<int>(propagation.size()); ++mode)
	{
		const auto& value = propagation[mode];
		const double index = value.real() / wavenumber;
		if (std::isfinite(index) && index > 2.0 && index < 3.5 &&
			std::abs(value.imag()) < 1e-5 * wavenumber)
		{
			candidates.push_back({mode, index});
		}
	}

	std::ranges::sort
	(
		candidates,
		[](const ModeResult& lhs, const ModeResult& rhs)
		{
			return lhs.effective_index > rhs.effective_index;
		}
	);
	candidates.erase
	(
		std::unique
		(
			candidates.begin(), candidates.end(),
			[](const ModeResult& lhs, const ModeResult& rhs)
			{
				return std::abs(lhs.effective_index - rhs.effective_index) < 1e-5;
			}
		),
		candidates.end()
	);
	if (candidates.size() > 2)
	{
		candidates.resize(2);
	}
	return candidates;
}

/*****************************************************************************/

/*! \brief Solve a positive-definite parallel mass-matrix system.
*   \param matrix system matrix
*   \param right_hand right-hand side
*   \param solution resulting true-dof vector
*/
void SolveMass
(
	HypreParMatrix& matrix,
	const Vector& right_hand,
	Vector& solution
)
{
	auto smoother = HypreSmoother(matrix, HypreSmoother::Jacobi);
	auto solver = CGSolver(MPI_COMM_WORLD);
	solver.SetRelTol(1e-12);
	solver.SetAbsTol(0.0);
	solver.SetMaxIter(1000);
	solver.SetPrintLevel(0);
	solver.SetPreconditioner(smoother);
	solver.SetOperator(matrix);
	solution = 0.0;
	solver.Mult(right_hand, solution);
	MFEM_VERIFY(solver.GetConverged(), "mass-matrix solve did not converge");
}

/*****************************************************************************/

/*! \brief Reconstruct transverse magnetic field from one electric eigenmode.
*   \param frequency operating frequency
*   \param gamma complex propagation constant
*   \param et_real real transverse electric field
*   \param et_imag imaginary transverse electric field
*   \param ez_real real longitudinal electric field
*   \param ez_imag imaginary longitudinal electric field
*   \param ht_real resulting real transverse magnetic field
*   \param ht_imag resulting imaginary transverse magnetic field
*/
void ReconstructMagneticField
(
	double frequency,
	std::complex<double> gamma,
	ParGridFunction& et_real,
	ParGridFunction& et_imag,
	ParGridFunction& ez_real,
	ParGridFunction& ez_imag,
	ParGridFunction& ht_real,
	ParGridFunction& ht_imag
)
{
	auto& nd_space = *et_real.ParFESpace();
	auto& h1_space = *ez_real.ParFESpace();
	auto omega_mu = ConstantCoefficient
	(
		2.0 * M_PI * frequency * VACUUM_PERMEABILITY
	);
	auto rotation = DenseMatrix(2);
	rotation = 0.0;
	rotation(0, 1) = -1.0;
	rotation(1, 0) = 1.0;
	auto rotation_coefficient = MatrixConstantCoefficient(rotation);

	auto mt_form = ParBilinearForm(&nd_space);
	mt_form.AddDomainIntegrator(new VectorFEMassIntegrator(omega_mu));
	mt_form.Assemble();
	mt_form.Finalize();
	auto mt = std::unique_ptr<HypreParMatrix>(mt_form.ParallelAssemble());

	auto cz_form = ParMixedBilinearForm(&h1_space, &nd_space);
	cz_form.AddDomainIntegrator
	(
		new MixedVectorGradientIntegrator(rotation_coefficient)
	);
	cz_form.Assemble();
	cz_form.Finalize();
	auto cz = std::unique_ptr<HypreParMatrix>(cz_form.ParallelAssemble());

	auto zt_form = ParBilinearForm(&nd_space);
	zt_form.AddDomainIntegrator
	(
		new VectorFEMassIntegrator(rotation_coefficient)
	);
	zt_form.Assemble();
	zt_form.Finalize();
	auto zt = std::unique_ptr<HypreParMatrix>(zt_form.ParallelAssemble());

	auto et_r = std::unique_ptr<HypreParVector>(et_real.GetTrueDofs());
	auto et_i = std::unique_ptr<HypreParVector>(et_imag.GetTrueDofs());
	auto ez_r = std::unique_ptr<HypreParVector>(ez_real.GetTrueDofs());
	auto ez_i = std::unique_ptr<HypreParVector>(ez_imag.GetTrueDofs());
	auto zt_et_r = Vector(nd_space.GetTrueVSize());
	auto zt_et_i = Vector(nd_space.GetTrueVSize());
	auto cz_ez_r = Vector(nd_space.GetTrueVSize());
	auto cz_ez_i = Vector(nd_space.GetTrueVSize());
	zt->Mult(*et_r, zt_et_r);
	zt->Mult(*et_i, zt_et_i);
	cz->Mult(*ez_r, cz_ez_r);
	cz->Mult(*ez_i, cz_ez_i);

	auto rhs_r = cz_ez_r;
	auto rhs_i = cz_ez_i;
	rhs_r.Add(gamma.real(), zt_et_r);
	rhs_r.Add(-gamma.imag(), zt_et_i);
	rhs_i.Add(gamma.real(), zt_et_i);
	rhs_i.Add(gamma.imag(), zt_et_r);
	auto solution_r = Vector(nd_space.GetTrueVSize());
	auto solution_i = Vector(nd_space.GetTrueVSize());
	SolveMass(*mt, rhs_r, solution_r);
	SolveMass(*mt, rhs_i, solution_i);

	// j Mt Ht = rhs, hence Ht = -j Mt^{-1} rhs.
	solution_r *= -1.0;
	ht_real.SetFromTrueDofs(solution_i);
	ht_imag.SetFromTrueDofs(solution_r);
}

/*****************************************************************************/

/*! \brief Integrate a transverse field around one clockwise conductor path.
*   \param real real field component
*   \param imag imaginary field component
*   \param first_attribute first of four oriented side attributes
*   \return complex contour integral
*/
std::complex<double> ContourIntegral
(
	ParGridFunction& real,
	ParGridFunction& imag,
	int first_attribute
)
{
	static const double directions[4][2] =
	{
		{1.0, 0.0}, {0.0, 1.0}, {-1.0, 0.0}, {0.0, -1.0}
	};
	auto result = std::complex<double>{};
	for (int side = 0; side < 4; ++side)
	{
		auto marker = Array<int>(real.ParFESpace()->GetParMesh()->bdr_attributes.Max());
		marker = 0;
		marker[first_attribute + side - 1] = 1;
		auto direction = Vector(2);
		direction[0] = directions[side][0];
		direction[1] = directions[side][1];
		auto coefficient = VectorConstantCoefficient(direction);
		auto form = ParLinearForm(real.ParFESpace());
		form.AddBoundaryIntegrator
		(
			new VectorFEDomainLFIntegrator(coefficient), marker
		);
		form.Assemble();
		result += std::complex<double>{form(real), form(imag)};
	}
	return result;
}

/*****************************************************************************/

/*! \brief Integrate complex longitudinal Poynting power.
*   \return one-half integral of Et cross conjugate Ht
*/
std::complex<double> LongitudinalPower
(
	ParGridFunction& et_real,
	ParGridFunction& et_imag,
	ParGridFunction& ht_real,
	ParGridFunction& ht_imag
)
{
	auto& mesh = *et_real.ParFESpace()->GetParMesh();
	auto l2_collection = L2_FECollection(7, 2);
	auto l2_space = ParFiniteElementSpace(&mesh, &l2_collection);
	auto Cross = [&l2_space]
	(
		ParGridFunction& left,
		ParGridFunction& right
	)
	{
		auto coefficient = VectorGridFunctionCoefficient(&left);
		auto operation = ParDiscreteLinearOperator(left.ParFESpace(), &l2_space);
		operation.AddDomainInterpolator
		(
			new ScalarCrossProductInterpolator(coefficient)
		);
		operation.Assemble();
		operation.Finalize();
		auto product = ParGridFunction(&l2_space);
		operation.Mult(right, product);
		auto one = ConstantCoefficient(1.0);
		auto integral = ParLinearForm(&l2_space);
		integral.AddDomainIntegrator(new DomainLFIntegrator(one));
		integral.Assemble();
		return integral(product);
	};
	const double real = 0.5 *
		(Cross(et_real, ht_real) + Cross(et_imag, ht_imag));
	const double imag = 0.5 *
		(Cross(et_imag, ht_real) - Cross(et_real, ht_imag));
	return {real, imag};
}

/*****************************************************************************/

TEST(Microstrip, CoupledModes)
{
	ValidateInputDescriptions();

	const auto mesh_path = FixtureDirectory() / "coupled_microstrip.msh";
	auto mesh = Mesh(mesh_path.string().c_str(), 1, 1, true);
	ValidateMesh(mesh);
	MarkConductorContours(mesh);
	auto parallel_mesh = ParMesh(MPI_COMM_WORLD, mesh);
	const auto output_directory = std::filesystem::path(TEST_SOURCE_DIR) / "output";
	int rank = 0;
	MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	if (rank == 0)
	{
		EnsureDirectory(output_directory.string());
	}
	MPI_Barrier(MPI_COMM_WORLD);

	constexpr int order = 4;
	auto nd_collection = ND_FECollection(order, 2);
	auto h1_collection = H1_FECollection(order, 2);
	auto nd_space = ParFiniteElementSpace(&parallel_mesh, &nd_collection);
	auto h1_space = ParFiniteElementSpace(&parallel_mesh, &h1_collection);

	// PWConstCoefficient is indexed by attribute minus one. Preserve Gmsh's
	// physical tags instead of rewriting the fixture mesh.
	auto permittivities = Vector(25);
	permittivities = 1.0;
	permittivities[23] = AIR_PERMITTIVITY;
	permittivities[24] = ALUMINA_PERMITTIVITY;
	auto epsilon = PWConstCoefficient(permittivities);

	const double wavenumber = FreeSpaceK0(FREQUENCY);
	const double target_index = 0.5 *
		(COMMON_EFFECTIVE_INDEX + DIFFERENTIAL_EFFECTIVE_INDEX);
	auto propagation = std::vector<std::complex<double>>{};
	auto vectors = std::vector<PetscParVector*>{};
	auto ez_vectors = std::vector<PetscParVector*>{};
	PatternAnalysisMixed
	(
		propagation, 2, 8, target_index * wavenumber, FREQUENCY,
		epsilon, vectors, nd_space, h1_space, parallel_mesh, &ez_vectors
	);

	auto modes = SelectModes(propagation, wavenumber);
	ASSERT_EQ(modes.size(), 2U) << "failed to isolate common and differential modes";
	auto csv = std::ofstream{};
	if (rank == 0)
	{
		csv.open(output_directory / "coupled_microstrip_results.csv");
		csv << "mode,frequency_GHz,beta,beta_over_k0,alpha,"
			<< "I1_real,I1_imag,I2_real,I2_imag,"
			<< "Pz_real,Pz_imag,Zpi_real,Zpi_imag\n";
		csv << std::setprecision(16);
	}

	for (int result_index = 0; result_index < static_cast<int>(modes.size());
		++result_index)
	{
		auto& mode = modes[result_index];
		const auto mode_name = result_index == 0 ? "common" : "differential";
		auto et_real = ParGridFunction(&nd_space);
		auto et_imag = ParGridFunction(&nd_space);
		auto ez_real = ParGridFunction(&h1_space);
		auto ez_imag = ParGridFunction(&h1_space);
		ExtractModeFromEigenvector
		(
			nd_space, vectors[mode.index], et_real, et_imag
		);
		ExtractModeFromEigenvector
		(
			h1_space, ez_vectors[mode.index], ez_real, ez_imag
		);

		auto ht_real = ParGridFunction(&nd_space);
		auto ht_imag = ParGridFunction(&nd_space);
		const auto gamma = std::complex<double>
		{
			std::abs(propagation[mode.index].imag()),
			propagation[mode.index].real()
		};
		ReconstructMagneticField
		(
			FREQUENCY, gamma, et_real, et_imag, ez_real, ez_imag,
			ht_real, ht_imag
		);
		mode.current1 = ContourIntegral(ht_real, ht_imag, 1);
		mode.current2 = ContourIntegral(ht_real, ht_imag, 5);
		mode.power = LongitudinalPower
		(
			et_real, et_imag, ht_real, ht_imag
		);

		// The common mode adds both line currents. The differential mode uses
		// half their difference, matching OpenParEM's line transformation.
		const bool common = &mode == &modes.front();
		const auto current = common
			? mode.current1 + mode.current2
			: 0.5 * (mode.current1 - mode.current2);
		mode.impedance = 2.0 * mode.power / std::norm(current);

		const auto mode_directory = output_directory / mode_name;
		if (rank == 0)
		{
			EnsureDirectory(mode_directory.string());
		}
		MPI_Barrier(MPI_COMM_WORLD);
		SaveGridFunctionMFEM(et_real, (mode_directory / "Et_real.gf").string());
		SaveGridFunctionMFEM(et_imag, (mode_directory / "Et_imag.gf").string());
		SaveGridFunctionMFEM(ez_real, (mode_directory / "Ez_real.gf").string());
		SaveGridFunctionMFEM(ez_imag, (mode_directory / "Ez_imag.gf").string());
		SaveGridFunctionMFEM(ht_real, (mode_directory / "Ht_real.gf").string());
		SaveGridFunctionMFEM(ht_imag, (mode_directory / "Ht_imag.gf").string());

		auto l2_collection = L2_FECollection(0, 2);
		auto l2_space = ParFiniteElementSpace(&parallel_mesh, &l2_collection);
		auto material = ParGridFunction(&l2_space);
		for (int element = 0; element < parallel_mesh.GetNE(); ++element)
		{
			material(element) = parallel_mesh.GetAttribute(element);
		}
		auto fields = ParaViewDataCollection("fields", &parallel_mesh);
		fields.SetPrefixPath((mode_directory / "paraview").string());
		fields.SetHighOrderOutput(true);
		fields.SetLevelsOfDetail(order);
		fields.SetDataFormat(VTKFormat::BINARY);
		fields.SetCycle(result_index);
		fields.SetTime(FREQUENCY / 1e9);
		fields.RegisterField("Et_real", &et_real);
		fields.RegisterField("Et_imag", &et_imag);
		fields.RegisterField("Ez_real", &ez_real);
		fields.RegisterField("Ez_imag", &ez_imag);
		fields.RegisterField("Ht_real", &ht_real);
		fields.RegisterField("Ht_imag", &ht_imag);
		fields.RegisterField("material", &material);
		fields.Save();

		if (rank == 0)
		{
			auto metadata = std::ofstream(mode_directory / "meta.txt");
			metadata << std::setprecision(16)
				<< "mode " << mode_name << "\n"
				<< "frequency " << FREQUENCY << "\n"
				<< "beta " << propagation[mode.index].real() << "\n"
				<< "beta_over_k0 " << mode.effective_index << "\n"
				<< "alpha " << std::abs(propagation[mode.index].imag()) << "\n"
				<< "I1 " << mode.current1 << "\n"
				<< "I2 " << mode.current2 << "\n"
				<< "Pz " << mode.power << "\n"
				<< "Zpi " << mode.impedance << "\n";

			csv << mode_name << ',' << FREQUENCY / 1e9 << ','
				<< propagation[mode.index].real() << ','
				<< mode.effective_index << ','
				<< std::abs(propagation[mode.index].imag()) << ','
				<< mode.current1.real() << ',' << mode.current1.imag() << ','
				<< mode.current2.real() << ',' << mode.current2.imag() << ','
				<< mode.power.real() << ',' << mode.power.imag() << ','
				<< mode.impedance.real() << ',' << mode.impedance.imag() << '\n';
		}
	}
	if (rank == 0)
	{
		csv.close();
	}
	for (auto* vector : vectors) delete vector;
	for (auto* vector : ez_vectors) delete vector;
	if (rank == 0)
	{
		std::cout << "Coupled microstrip at " << FREQUENCY / 1e9 << " GHz: "
			<< "common beta/k0=" << modes[0].effective_index
			<< ", differential beta/k0=" << modes[1].effective_index
			<< "\n  common I={" << modes[0].current1 << ", "
			<< modes[0].current2 << "}, Zpi=" << modes[0].impedance
			<< "\n  differential I={" << modes[1].current1 << ", "
			<< modes[1].current2 << "}, Zpi=" << modes[1].impedance
			<< std::endl;
	}

	// The references are the converged OpenParEM tutorial values. The initial
	// 140-element fixture is intentionally coarse, so use baseline tolerances
	// until independent MFEM adaptive refinement is added.
	EXPECT_NEAR(modes[0].effective_index, COMMON_EFFECTIVE_INDEX, 0.15);
	EXPECT_NEAR(modes[1].effective_index, DIFFERENTIAL_EFFECTIVE_INDEX, 0.15);
	EXPECT_GT(modes[0].effective_index, modes[1].effective_index);
	EXPECT_GT((modes[0].current1 * std::conj(modes[0].current2)).real(), 0.0);
	EXPECT_LT((modes[1].current1 * std::conj(modes[1].current2)).real(), 0.0);
	EXPECT_NEAR(modes[0].impedance.real(), COMMON_IMPEDANCE, 8.0);
	EXPECT_NEAR(modes[1].impedance.real(), DIFFERENTIAL_IMPEDANCE, 20.0);
	EXPECT_GT(modes[0].power.real(), 0.0);
	EXPECT_GT(modes[1].power.real(), 0.0);
	EXPECT_NEAR(modes[0].power.imag(), 0.0, 1e-10);
	EXPECT_NEAR(modes[1].power.imag(), 0.0, 1e-10);
	EXPECT_NEAR(modes[0].impedance.imag(), 0.0, 1e-10);
	EXPECT_NEAR(modes[1].impedance.imag(), 0.0, 1e-10);

}

/*****************************************************************************/

} // namespace

/*****************************************************************************/

/*! \brief Initialize MPI, HYPRE, and GoogleTest and run the test.
*   \param argc argument count
*   \param argv argument values
*   \return GoogleTest result
*/
int main(int argc, char** argv)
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
