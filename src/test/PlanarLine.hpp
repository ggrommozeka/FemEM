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

#include "femem/constants/Constants.hpp"
#include "femem/discretization/Discretization.hpp"
#include "femem/formulation/impl/PortMixedFormulation.hpp"
#include "femem/model/impl/AttributeModel.hpp"
#include "femem/solver/impl/PortSolver.hpp"

#include "mfem.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <iostream>
#include <memory>
#include <string>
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
inline constexpr double FREE_SPACE_IMPEDANCE = femem::constants::Eta0;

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

/*! \brief Full-wave quasi-TEM analysis through PortSolver.
*   \param mesh serial cross-section
*   \param epsilon relative permittivity by element attribute
*   \param frequency operating frequency, Hz
*   \param beta_guess shift-invert target for beta
*   \param order finite-element order
*   \param modes number of requested propagating modes
*   \param buffer extra eigenpairs for the spectral transform
*   \param abscissae retained so the historical signature stays valid
*   \param ordinates retained so the historical signature stays valid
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
	(void)abscissae;
	(void)ordinates;

	auto parallel = mfem::ParMesh(MPI_COMM_WORLD, mesh);
	auto model = femem::model::AttributeModel(parallel);
	for (int element = 0; element < parallel.GetNE(); ++element)
	{
		const int attribute = parallel.GetAttribute(element);
		auto *transformation = parallel.GetElementTransformation(element);
		const auto &center = mfem::Geometries.GetCenter(
			transformation->GetGeometryType());
		const double value = epsilon.Eval(*transformation, center);
		model.SetMaterial(
			attribute, "material_" + std::to_string(attribute), value);
	}
	for (int element = 0; element < parallel.GetNBE(); ++element)
	{
		const int attribute = parallel.GetBdrAttribute(element);
		model.SetBoundary(
			attribute,
			"boundary_" + std::to_string(attribute),
			femem::model::BoundaryKind::pec);
	}

	auto loop = femem::model::Polyline{};
	if (!current_path.empty())
	{
		loop.points.push_back({
			current_path.front().x0, current_path.front().y0, 0.0});
		for (const auto &segment : current_path)
		{
			loop.points.push_back({segment.x1, segment.y1, 0.0});
		}
	}
	model.AddConductor({"strip", {STRIP_LOWER, STRIP_UPPER}, "shield"});
	model.AddConductor({"shield", {SHIELD}, {}});
	auto terminal = femem::model::Terminal{};
	terminal.name = "signal";
	terminal.conductor = "strip";
	terminal.current_loop = loop;
	model.AddTerminal(terminal);

	auto space = femem::discretization::Discretization(
		parallel, order, femem::discretization::SpaceKind::product_nedelec_h1);
	auto request = femem::solver::EigenRequest{};
	request.modes = modes;
	request.buffer = buffer;
	request.smallest_real = beta_guess == 0.0;
	request.target = beta_guess > 0.0
		? -beta_guess * beta_guess
		: beta_guess * beta_guess;
	auto solver = femem::solver::PortSolver(
		model,
		space,
		std::make_unique<femem::formulation::PortMixedFormulation>(model, space),
		std::make_unique<femem::solver::SlepcShiftInvert>(),
		femem::solver::DefaultPortPostprocessors(
			model, space, femem::result::NormalizationKind::power),
		request);
	solver.Solve(femem::model::Frequency{frequency});
	const auto &spectrum = solver.Spectrum();

	const double wavenumber = femem::constants::Wavenumber(frequency);
	int best = -1;
	double best_distance = 1.0e300;
	for (int mode = 0; mode < static_cast<int>(spectrum.modes.size()); ++mode)
	{
		const auto &candidate = spectrum.modes[static_cast<std::size_t>(mode)];
		if (!candidate.propagating)
		{
			continue;
		}
		const double distance = std::abs(candidate.gamma.imag() - beta_guess);
		if (distance < best_distance)
		{
			best_distance = distance;
			best = mode;
		}
	}
	MFEM_VERIFY(best >= 0, "no propagating quasi-TEM mode was found");
	const auto &chosen = spectrum.modes[static_cast<std::size_t>(best)];
	MFEM_VERIFY(chosen.impedance.has_pi, "power-current impedance was not computed");

	QuasiTemResult result;
	result.beta = chosen.gamma.imag();
	result.alpha = chosen.gamma.real();
	result.eps_eff = (result.beta / wavenumber) * (result.beta / wavenumber);
	result.current = chosen.terminals.empty()
		? std::complex<double>{}
		: chosen.terminals.front().current;
	result.power = chosen.power;
	result.impedance = chosen.impedance.pi;
	result.elements = mesh.GetNE();
	result.dofs = static_cast<int>(
		space.Nedelec().GlobalTrueVSize() + space.H1().GlobalTrueVSize());
	return result;
}

/*****************************************************************************/

} // namespace planar
