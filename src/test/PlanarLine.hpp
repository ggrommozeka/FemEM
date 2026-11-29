/*! \file PlanarLine.hpp
*   \brief Shared full-wave setup for planar transmission-line tests.
*
*   Builds a graded 2D cross-section, solves the mixed ND+H1 eigenproblem
*   used by the rectangular-waveguide port analysis, and reduces one
*   quasi-TEM mode to the power-current impedance. The same definition as
*   the microstrip test is
*
*     Zpi = 2 P / |I|^2
*     P   = (1/2) integral (Et x conj(Ht)) · z dA
*     I   = closed integral of Ht · dl around the signal conductor
*
*   The contour is offset into the dielectric so it does not sit on the
*   singular metal edge; Ampere's law makes that the same current.
*   eps_eff is (beta / k0)^2. Conductors are zero-thickness PEC slits.
*   The outer box is PEC as well, because the eigenproblem marks every
*   boundary attribute as an electric wall.
*/

#pragma once

#include "RectangularWaveguide/Auxiliary.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <iostream>
#include <memory>
#include <utility>
#include <vector>

namespace planar
{

/*****************************************************************************/

inline constexpr int MATERIAL_SUBSTRATE = 1;
inline constexpr int MATERIAL_AIR = 2;
inline constexpr int STRIP_LOWER = 1;
inline constexpr int STRIP_UPPER = 2;
inline constexpr int SHIELD = 3;

inline constexpr double SPEED_OF_LIGHT = 299792458.0;
inline constexpr double VACUUM_PERMEABILITY = 4.0e-7 * M_PI;
inline constexpr double FREE_SPACE_IMPEDANCE =
	VACUUM_PERMEABILITY * SPEED_OF_LIGHT;

// Two percent covers the PEC box and the mesh. The microstrip comparison
// lands below half a percent and the CPW comparison below one percent.
inline constexpr double RELATIVE_TOLERANCE = 0.02;

/*****************************************************************************/

/*! \struct ConductorSlit
*   \brief Zero-thickness PEC segment on one horizontal mesh line.
*/
struct ConductorSlit
{
	double x_left = 0.0; //!< left endpoint
	double x_right = 0.0; //!< right endpoint
	int lower_attribute = STRIP_LOWER; //!< boundary attribute on the lower side
	int upper_attribute = STRIP_UPPER; //!< boundary attribute on the upper side
};

/*****************************************************************************/

/*! \struct CrossSection
*   \brief Graded rectangle with a substrate slab and horizontal PEC slits.
*/
struct CrossSection
{
	std::vector<double> x; //!< strictly increasing abscissae
	std::vector<double> y; //!< strictly increasing ordinates
	double substrate_y0 = 0.0; //!< bottom of the dielectric
	double substrate_y1 = 0.0; //!< top of the dielectric
	double slit_y = 0.0; //!< ordinate of every conductor slit
	std::vector<ConductorSlit> slits; //!< PEC conductors on slit_y
	int shield_attribute = SHIELD; //!< outer electric wall
};

/*****************************************************************************/

/*! \struct CurrentSegment
*   \brief One straight piece of the Ampere contour around the signal strip.
*/
struct CurrentSegment
{
	double x0 = 0.0; //!< start abscissa
	double y0 = 0.0; //!< start ordinate
	double x1 = 0.0; //!< end abscissa
	double y1 = 0.0; //!< end ordinate
};

/*****************************************************************************/

/*! \struct QuasiTemResult
*   \brief Propagation constant and power-current impedance of one mode.
*/
struct QuasiTemResult
{
	double beta = 0.0; //!< phase constant, rad/m
	double alpha = 0.0; //!< attenuation from the eigenpair, neper/m
	double eps_eff = 0.0; //!< (beta/k0)^2
	std::complex<double> current; //!< contour integral of Ht
	std::complex<double> power; //!< complex longitudinal power
	std::complex<double> impedance; //!< power-current Zpi
	int elements = 0; //!< number of quadrilaterals
	int dofs = 0; //!< transverse plus longitudinal unknowns
};

/*****************************************************************************/

/*! \brief Nodes of a geometric progression on a closed interval.
*   \param start left endpoint
*   \param end right endpoint
*   \param elements number of segments
*   \param growth ratio of successive segment lengths, greater than one
*   \param small_at_start place the shortest segment at the left endpoint
*   \return node coordinates, including both endpoints
*/
inline std::vector<double> GeometricNodes
(
	double start,
	double end,
	int elements,
	double growth,
	bool small_at_start
)
{
	MFEM_VERIFY(elements >= 1, "need at least one element");
	MFEM_VERIFY(end > start, "empty grading interval");
	MFEM_VERIFY(growth > 1.0, "growth ratio must exceed one");

	auto weight = std::vector<double>(static_cast<std::size_t>(elements));
	double total = 0.0;
	for (int i = 0; i < elements; ++i)
	{
		const int power = small_at_start ? i : elements - 1 - i;
		weight[static_cast<std::size_t>(i)] = std::pow(growth, power);
		total += weight[static_cast<std::size_t>(i)];
	}

	auto nodes = std::vector<double>{};
	nodes.reserve(static_cast<std::size_t>(elements) + 1);
	nodes.push_back(start);
	double cursor = start;
	const double span = end - start;
	for (int i = 0; i < elements; ++i)
	{
		cursor += span * weight[static_cast<std::size_t>(i)] / total;
		nodes.push_back(cursor);
	}
	nodes.back() = end;
	return nodes;
}

/*****************************************************************************/

/*! \brief Append nodes, dropping the duplicated shared endpoint.
*   \param destination node list being built
*   \param source next interval, including its endpoints
*/
inline void AppendNodes
(
	std::vector<double> &destination,
	const std::vector<double> &source
)
{
	const std::size_t first = destination.empty() ? 0 : 1;
	destination.insert
	(
		destination.end(),
		source.begin() + static_cast<std::ptrdiff_t>(first),
		source.end()
	);
}

/*****************************************************************************/

/*! \brief Mirror a node list that starts at zero onto the negative axis.
*   \param positive abscissae or ordinates beginning at zero
*   \return symmetric list, negative side first
*/
inline std::vector<double> Mirror(const std::vector<double> &positive)
{
	auto all = std::vector<double>{};
	all.reserve(2 * positive.size() - 1);
	for (int i = static_cast<int>(positive.size()) - 1; i > 0; --i)
	{
		all.push_back(-positive[static_cast<std::size_t>(i)]);
	}
	all.insert(all.end(), positive.begin(), positive.end());
	return all;
}

/*****************************************************************************/

/*! \brief Build the graded cross-section described by \a spec.
*   \param spec geometry, materials and PEC slits
*   \return serial quadrilateral mesh
*/
inline mfem::Mesh BuildCrossSection(const CrossSection &spec)
{
	const int nx = static_cast<int>(spec.x.size());
	const int ny = static_cast<int>(spec.y.size());
	MFEM_VERIFY(nx >= 2 && ny >= 2, "cross-section grid is too small");
	for (int i = 1; i < nx; ++i)
	{
		MFEM_VERIFY(spec.x[static_cast<std::size_t>(i)] >
			spec.x[static_cast<std::size_t>(i - 1)],
			"x nodes are not ordered");
	}
	for (int j = 1; j < ny; ++j)
	{
		MFEM_VERIFY(spec.y[static_cast<std::size_t>(j)] >
			spec.y[static_cast<std::size_t>(j - 1)],
			"y nodes are not ordered");
	}

	const double width = spec.x.back() - spec.x.front();
	const double tolerance = 1.0e-9 * std::max(width, 1.0);
	int slit_row = -1;
	for (int j = 0; j < ny; ++j)
	{
		if (std::abs(spec.y[static_cast<std::size_t>(j)] - spec.slit_y) <=
			tolerance)
		{
			slit_row = j;
		}
	}
	MFEM_VERIFY(slit_row > 0 && slit_row < ny - 1,
		"conductor line must be an interior mesh row");

	auto inside_slit = [&spec, tolerance](double abscissa)
	{
		for (const auto &slit : spec.slits)
		{
			if (abscissa > slit.x_left + tolerance &&
				abscissa < slit.x_right - tolerance)
			{
				return true;
			}
		}
		return false;
	};

	auto mesh = mfem::Mesh(2, 0, 0, 0, 2);
	auto id = std::vector<std::vector<int>>(
		static_cast<std::size_t>(ny), std::vector<int>(nx, -1));
	auto upper_copy = std::vector<int>(static_cast<std::size_t>(nx), -1);
	for (int j = 0; j < ny; ++j)
	{
		for (int i = 0; i < nx; ++i)
		{
			id[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] =
				mesh.AddVertex
				(
					spec.x[static_cast<std::size_t>(i)],
					spec.y[static_cast<std::size_t>(j)],
					0.0
				);
		}
	}
	for (int i = 0; i < nx; ++i)
	{
		if (inside_slit(spec.x[static_cast<std::size_t>(i)]))
		{
			upper_copy[static_cast<std::size_t>(i)] = mesh.AddVertex
			(
				spec.x[static_cast<std::size_t>(i)], spec.slit_y, 0.0
			);
		}
	}

	// Upper elements of a slit use the duplicated vertices. Crack tips stay
	// single so the dielectric remains connected around each metal edge.
	auto vertex = [&id, &upper_copy, slit_row](int i, int j, bool upper_side)
	{
		if (upper_side && j == slit_row &&
			upper_copy[static_cast<std::size_t>(i)] >= 0)
		{
			return upper_copy[static_cast<std::size_t>(i)];
		}
		return id[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)];
	};

	for (int j = 0; j < ny - 1; ++j)
	{
		const double middle = 0.5 * (spec.y[static_cast<std::size_t>(j)] +
			spec.y[static_cast<std::size_t>(j + 1)]);
		const int material =
			(middle > spec.substrate_y0 && middle < spec.substrate_y1)
			? MATERIAL_SUBSTRATE : MATERIAL_AIR;
		const bool upper_element = j >= slit_row;
		for (int i = 0; i < nx - 1; ++i)
		{
			mesh.AddQuad
			(
				vertex(i, j, upper_element),
				vertex(i + 1, j, upper_element),
				vertex(i + 1, j + 1, false),
				vertex(i, j + 1, false),
				material
			);
		}
	}

	int lower_edges = 0;
	int upper_edges = 0;
	for (const auto &slit : spec.slits)
	{
		for (int i = 0; i < nx - 1; ++i)
		{
			const double middle = 0.5 * (spec.x[static_cast<std::size_t>(i)] +
				spec.x[static_cast<std::size_t>(i + 1)]);
			if (middle < slit.x_left || middle > slit.x_right)
			{
				continue;
			}
			mesh.AddBdrSegment
			(
				vertex(i, slit_row, false),
				vertex(i + 1, slit_row, false),
				slit.lower_attribute
			);
			mesh.AddBdrSegment
			(
				vertex(i, slit_row, true),
				vertex(i + 1, slit_row, true),
				slit.upper_attribute
			);
			++lower_edges;
			++upper_edges;
		}
	}
	MFEM_VERIFY(lower_edges > 0 && upper_edges > 0,
		"the signal conductor produced no boundary edges");

	for (int i = 0; i < nx - 1; ++i)
	{
		mesh.AddBdrSegment
		(
			id[0][static_cast<std::size_t>(i)],
			id[0][static_cast<std::size_t>(i + 1)],
			spec.shield_attribute
		);
		mesh.AddBdrSegment
		(
			id[static_cast<std::size_t>(ny - 1)][static_cast<std::size_t>(i)],
			id[static_cast<std::size_t>(ny - 1)][static_cast<std::size_t>(i + 1)],
			spec.shield_attribute
		);
	}
	for (int side = 0; side < nx; side += nx - 1)
	{
		for (int j = 0; j < ny - 1; ++j)
		{
			const bool above = j >= slit_row;
			mesh.AddBdrSegment
			(
				vertex(side, j, above),
				vertex(side, j + 1, above),
				spec.shield_attribute
			);
		}
	}

	// Keep the slits. Regenerating the boundary would replace them with the
	// outer rectangle alone.
	mesh.FinalizeTopology(false);
	mesh.Finalize(false, true);
	return mesh;
}

/*****************************************************************************/

/*! \brief Solve a positive-definite parallel mass-matrix system.
*   \param matrix system matrix
*   \param right_hand right-hand side
*   \param solution resulting true-dof vector
*/
inline void SolveMass
(
	mfem::HypreParMatrix &matrix,
	const mfem::Vector &right_hand,
	mfem::Vector &solution
)
{
	auto smoother = mfem::HypreSmoother(matrix, mfem::HypreSmoother::Jacobi);
	auto solver = mfem::CGSolver(MPI_COMM_WORLD);
	solver.SetRelTol(1.0e-12);
	solver.SetAbsTol(0.0);
	solver.SetMaxIter(2000);
	solver.SetPrintLevel(0);
	solver.SetPreconditioner(smoother);
	solver.SetOperator(matrix);
	solution = 0.0;
	solver.Mult(right_hand, solution);
	MFEM_VERIFY(solver.GetConverged(), "mass-matrix solve did not converge");
}

/*****************************************************************************/

/*! \brief Reconstruct transverse H from one electric eigenmode.
*   \param frequency operating frequency
*   \param gamma propagation constant alpha + j beta
*   \param et_real real transverse electric field
*   \param et_imag imaginary transverse electric field
*   \param ez_real real longitudinal electric field
*   \param ez_imag imaginary longitudinal electric field
*   \param ht_real resulting real transverse magnetic field
*   \param ht_imag resulting imaginary transverse magnetic field
*/
inline void ReconstructMagneticField
(
	double frequency,
	std::complex<double> gamma,
	mfem::ParGridFunction &et_real,
	mfem::ParGridFunction &et_imag,
	mfem::ParGridFunction &ez_real,
	mfem::ParGridFunction &ez_imag,
	mfem::ParGridFunction &ht_real,
	mfem::ParGridFunction &ht_imag
)
{
	auto &nd_space = *et_real.ParFESpace();
	auto &h1_space = *ez_real.ParFESpace();
	auto omega_mu = mfem::ConstantCoefficient
	(
		2.0 * M_PI * frequency * VACUUM_PERMEABILITY
	);
	auto rotation = mfem::DenseMatrix(2);
	rotation = 0.0;
	rotation(0, 1) = -1.0;
	rotation(1, 0) = 1.0;
	auto rotation_coefficient = mfem::MatrixConstantCoefficient(rotation);

	auto mt_form = mfem::ParBilinearForm(&nd_space);
	mt_form.AddDomainIntegrator(new mfem::VectorFEMassIntegrator(omega_mu));
	mt_form.Assemble();
	mt_form.Finalize();
	auto mt = std::unique_ptr<mfem::HypreParMatrix>(mt_form.ParallelAssemble());

	auto cz_form = mfem::ParMixedBilinearForm(&h1_space, &nd_space);
	cz_form.AddDomainIntegrator
	(
		new mfem::MixedVectorGradientIntegrator(rotation_coefficient)
	);
	cz_form.Assemble();
	cz_form.Finalize();
	auto cz = std::unique_ptr<mfem::HypreParMatrix>(cz_form.ParallelAssemble());

	auto zt_form = mfem::ParBilinearForm(&nd_space);
	zt_form.AddDomainIntegrator
	(
		new mfem::VectorFEMassIntegrator(rotation_coefficient)
	);
	zt_form.Assemble();
	zt_form.Finalize();
	auto zt = std::unique_ptr<mfem::HypreParMatrix>(zt_form.ParallelAssemble());

	auto et_r = std::unique_ptr<mfem::HypreParVector>(et_real.GetTrueDofs());
	auto et_i = std::unique_ptr<mfem::HypreParVector>(et_imag.GetTrueDofs());
	auto ez_r = std::unique_ptr<mfem::HypreParVector>(ez_real.GetTrueDofs());
	auto ez_i = std::unique_ptr<mfem::HypreParVector>(ez_imag.GetTrueDofs());
	auto zt_et_r = mfem::Vector(nd_space.GetTrueVSize());
	auto zt_et_i = mfem::Vector(nd_space.GetTrueVSize());
	auto cz_ez_r = mfem::Vector(nd_space.GetTrueVSize());
	auto cz_ez_i = mfem::Vector(nd_space.GetTrueVSize());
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
	auto solution_r = mfem::Vector(nd_space.GetTrueVSize());
	auto solution_i = mfem::Vector(nd_space.GetTrueVSize());
	SolveMass(*mt, rhs_r, solution_r);
	SolveMass(*mt, rhs_i, solution_i);

	// j Mt Ht = rhs, hence Ht = -j Mt^{-1} rhs.
	solution_r *= -1.0;
	ht_real.SetFromTrueDofs(solution_i);
	ht_imag.SetFromTrueDofs(solution_r);
}

/*****************************************************************************/

/*! \brief Cell index of a tensor-product node interval containing \a value.
*   \param nodes strictly increasing coordinates
*   \param value coordinate to locate
*   \return interval index in [0, nodes.size() - 2]
*/
inline int LocateCell(const std::vector<double> &nodes, double value)
{
	const int last = static_cast<int>(nodes.size()) - 2;
	int index = 0;
	while (index < last && nodes[static_cast<std::size_t>(index + 1)] <= value)
	{
		++index;
	}
	return index;
}

/*****************************************************************************/

/*! \brief Integrate Ht along a straight segment of a Cartesian mesh.
*   \param real real magnetic field
*   \param imag imaginary magnetic field
*   \param abscissae mesh lines, the same ones used to build the mesh
*   \param ordinates mesh lines, the same ones used to build the mesh
*   \param segment physical segment, oriented along the contour
*   \param samples number of trapezoid nodes, at least 2
*   \return complex line integral of Ht · dl
*/
inline std::complex<double> IntegrateSegment
(
	mfem::ParGridFunction &real,
	mfem::ParGridFunction &imag,
	const std::vector<double> &abscissae,
	const std::vector<double> &ordinates,
	const CurrentSegment &segment,
	int samples
)
{
	MFEM_VERIFY(samples >= 2, "need at least two samples");
	const double dx = segment.x1 - segment.x0;
	const double dy = segment.y1 - segment.y0;
	const double length = std::hypot(dx, dy);
	MFEM_VERIFY(length > 0.0, "current segment has zero length");
	const int nx = static_cast<int>(abscissae.size());
	auto &mesh = *real.ParFESpace()->GetParMesh();

	auto tangential = std::vector<std::complex<double>>(
		static_cast<std::size_t>(samples));
	for (int sample = 0; sample < samples; ++sample)
	{
		const double fraction = static_cast<double>(sample) / (samples - 1);
		const double x = segment.x0 + fraction * dx;
		const double y = segment.y0 + fraction * dy;
		const int i = LocateCell(abscissae, x);
		const int j = LocateCell(ordinates, y);
		const int element = j * (nx - 1) + i;
		const double xi = (x - abscissae[static_cast<std::size_t>(i)]) /
			(abscissae[static_cast<std::size_t>(i + 1)] -
				abscissae[static_cast<std::size_t>(i)]);
		const double eta = (y - ordinates[static_cast<std::size_t>(j)]) /
			(ordinates[static_cast<std::size_t>(j + 1)] -
				ordinates[static_cast<std::size_t>(j)]);

		auto ip = mfem::IntegrationPoint{};
		ip.Set2(xi, eta);
		auto *transformation = mesh.GetElementTransformation(element);
		transformation->SetIntPoint(&ip);
		auto physical = mfem::Vector(2);
		transformation->Transform(ip, physical);
		MFEM_VERIFY(std::abs(physical(0) - x) <= 1.0e-8 * std::max(1.0, std::abs(x)) &&
			std::abs(physical(1) - y) <= 1.0e-8 * std::max(1.0, std::abs(y)),
			"tensor element index does not contain the sample");

		auto value_real = mfem::Vector(2);
		auto value_imag = mfem::Vector(2);
		real.GetVectorValue(element, ip, value_real);
		imag.GetVectorValue(element, ip, value_imag);
		tangential[static_cast<std::size_t>(sample)] =
		{
			(value_real(0) * dx + value_real(1) * dy) / length,
			(value_imag(0) * dx + value_imag(1) * dy) / length
		};
	}

	auto integral = std::complex<double>{};
	const double step = length / (samples - 1);
	for (int sample = 0; sample < samples - 1; ++sample)
	{
		integral += 0.5 * step * (
			tangential[static_cast<std::size_t>(sample)] +
			tangential[static_cast<std::size_t>(sample + 1)]);
	}
	return integral;
}

/*****************************************************************************/

/*! \brief Integrate complex longitudinal Poynting power.
*   \param et_real real transverse electric field
*   \param et_imag imaginary transverse electric field
*   \param ht_real real transverse magnetic field
*   \param ht_imag imaginary transverse magnetic field
*   \return one-half integral of Et cross conjugate Ht
*/
inline std::complex<double> LongitudinalPower
(
	mfem::ParGridFunction &et_real,
	mfem::ParGridFunction &et_imag,
	mfem::ParGridFunction &ht_real,
	mfem::ParGridFunction &ht_imag
)
{
	auto &mesh = *et_real.ParFESpace()->GetParMesh();
	auto l2_collection = mfem::L2_FECollection(7, 2);
	auto l2_space = mfem::ParFiniteElementSpace(&mesh, &l2_collection);
	auto cross = [&l2_space](
		mfem::ParGridFunction &left,
		mfem::ParGridFunction &right
	)
	{
		auto coefficient = mfem::VectorGridFunctionCoefficient(&left);
		auto operation = mfem::ParDiscreteLinearOperator
		(
			left.ParFESpace(), &l2_space
		);
		operation.AddDomainInterpolator
		(
			new mfem::ScalarCrossProductInterpolator(coefficient)
		);
		operation.Assemble();
		operation.Finalize();
		auto product = mfem::ParGridFunction(&l2_space);
		operation.Mult(right, product);
		auto one = mfem::ConstantCoefficient(1.0);
		auto integral = mfem::ParLinearForm(&l2_space);
		integral.AddDomainIntegrator(new mfem::DomainLFIntegrator(one));
		integral.Assemble();
		return integral(product);
	};
	const double real_part = 0.5 *
		(cross(et_real, ht_real) + cross(et_imag, ht_imag));
	const double imag_part = 0.5 *
		(cross(et_imag, ht_real) - cross(et_real, ht_imag));
	return {real_part, imag_part};
}

/*****************************************************************************/

/*! \brief Full-wave quasi-TEM analysis of one planar cross-section.
*   \param mesh serial cross-section, consumed only as a template
*   \param epsilon relative permittivity by element attribute
*   \param frequency operating frequency, Hz
*   \param beta_guess shift-invert target for beta
*   \param order finite-element order
*   \param modes number of requested propagating modes
*   \param buffer extra eigenpairs for the spectral transform
*   \param abscissae vertical mesh lines, matching the mesh construction
*   \param ordinates horizontal mesh lines, matching the mesh construction
*   \param current_path Ampere contour, counterclockwise around the strip
*   \return propagation constant, effective permittivity and Zpi
*/
inline QuasiTemResult AnalyzeQuasiTem
(
	mfem::Mesh &mesh,
	mfem::Coefficient &epsilon,
	double frequency,
	double beta_guess,
	int order,
	int modes,
	int buffer,
	const std::vector<double> &abscissae,
	const std::vector<double> &ordinates,
	const std::vector<CurrentSegment> &current_path
)
{
	auto parallel = mfem::ParMesh(MPI_COMM_WORLD, mesh);
	auto nd_collection = mfem::ND_FECollection(order, 2);
	auto h1_collection = mfem::H1_FECollection(order, 2);
	auto nd_space = mfem::ParFiniteElementSpace(&parallel, &nd_collection);
	auto h1_space = mfem::ParFiniteElementSpace(&parallel, &h1_collection);

	auto propagation = std::vector<std::complex<double>>{};
	auto transverse = std::vector<mfem::PetscParVector *>{};
	auto longitudinal = std::vector<mfem::PetscParVector *>{};
	PatternAnalysisMixed
	(
		propagation, modes, buffer, beta_guess, frequency, epsilon,
		transverse, nd_space, h1_space, parallel, &longitudinal
	);

	const double wavenumber = FreeSpaceK0(frequency);
	int best = -1;
	double best_distance = 1.0e300;
	int rank = 0;
	MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	if (rank == 0)
	{
		std::cout << "Eigenpairs (" << propagation.size() << "):\n";
	}
	for (int mode = 0; mode < static_cast<int>(propagation.size()); ++mode)
	{
		const double beta = propagation[static_cast<std::size_t>(mode)].real();
		const double alpha = std::abs(
			propagation[static_cast<std::size_t>(mode)].imag());
		if (rank == 0)
		{
			std::cout << "  " << mode << " beta/k0=" << beta / wavenumber
				<< " alpha=" << alpha << "\n";
		}
		if (!(beta > 0.0) || alpha > 0.05 * std::abs(beta))
		{
			continue;
		}
		const double distance = std::abs(beta - beta_guess);
		if (distance < best_distance)
		{
			best_distance = distance;
			best = mode;
		}
	}
	MFEM_VERIFY(best >= 0, "no propagating quasi-TEM mode was found");

	auto et_real = mfem::ParGridFunction(&nd_space);
	auto et_imag = mfem::ParGridFunction(&nd_space);
	auto ez_real = mfem::ParGridFunction(&h1_space);
	auto ez_imag = mfem::ParGridFunction(&h1_space);
	ExtractModeFromEigenvector
	(
		nd_space, transverse[static_cast<std::size_t>(best)], et_real, et_imag
	);
	ExtractModeFromEigenvector
	(
		h1_space, longitudinal[static_cast<std::size_t>(best)], ez_real, ez_imag
	);

	const auto gamma = std::complex<double>
	{
		std::abs(propagation[static_cast<std::size_t>(best)].imag()),
		propagation[static_cast<std::size_t>(best)].real()
	};
	auto ht_real = mfem::ParGridFunction(&nd_space);
	auto ht_imag = mfem::ParGridFunction(&nd_space);
	ReconstructMagneticField
	(
		frequency, gamma, et_real, et_imag, ez_real, ez_imag, ht_real, ht_imag
	);

	auto current = std::complex<double>{};
	for (const auto &segment : current_path)
	{
		current += IntegrateSegment
		(
			ht_real, ht_imag, abscissae, ordinates, segment, 64
		);
	}
	const auto power = LongitudinalPower(et_real, et_imag, ht_real, ht_imag);
	MFEM_VERIFY(std::norm(current) > 0.0, "signal current vanished");

	for (auto *vector : transverse)
	{
		delete vector;
	}
	for (auto *vector : longitudinal)
	{
		delete vector;
	}

	QuasiTemResult result;
	result.beta = gamma.imag();
	result.alpha = gamma.real();
	result.eps_eff = (result.beta / wavenumber) * (result.beta / wavenumber);
	result.current = current;
	result.power = power;
	result.impedance = 2.0 * power / std::norm(current);
	result.elements = mesh.GetNE();
	result.dofs = static_cast<int>(nd_space.GlobalTrueVSize() +
		h1_space.GlobalTrueVSize());
	return result;
}

/*****************************************************************************/

} // namespace planar
