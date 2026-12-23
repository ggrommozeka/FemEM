/*! \file Auxiliary.hpp
*   \brief Quadrature helpers shared by the port post-processors.
*
*   Integrals are reduced across the mesh communicator. On one rank that
*   reduction is the identity.
*/

#pragma once

#include "femem/constants/Constants.hpp"
#include "femem/model/Model.hpp"
#include "femem/result/PortMode.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>
#include <vector>

namespace femem::post
{

/*****************************************************************************/

/*! \brief Scale a complex grid-function pair by a complex factor.
*   \param field field updated in place
*   \param scale factor
*/
inline void ScaleField
(
	result::ComplexField &field,
	std::complex<double> scale
)
{
	if (!field.real || !field.imag)
	{
		return;
	}
	const double real_scale = scale.real();
	const double imag_scale = scale.imag();
	const int size = field.real->Size();
	auto scaled_real = mfem::Vector(size);
	auto scaled_imag = mfem::Vector(size);
	for (int index = 0; index < size; ++index)
	{
		const double real = (*field.real)(index);
		const double imag = (*field.imag)(index);
		scaled_real(index) = real_scale * real - imag_scale * imag;
		scaled_imag(index) = real_scale * imag + imag_scale * real;
	}
	*field.real = scaled_real;
	*field.imag = scaled_imag;
}

/*****************************************************************************/

/*! \brief field = field + scale * other. Both fields share a space.
*   \param field updated field
*   \param other added field
*   \param scale complex factor in front of other
*/
inline void AddScaledField
(
	result::ComplexField &field,
	const result::ComplexField &other,
	std::complex<double> scale
)
{
	if (!field.real || !other.real)
	{
		return;
	}
	const double real_scale = scale.real();
	const double imag_scale = scale.imag();
	const int size = field.real->Size();
	for (int index = 0; index < size; ++index)
	{
		const double real = (*other.real)(index);
		const double imag = (*other.imag)(index);
		(*field.real)(index) += real_scale * real - imag_scale * imag;
		(*field.imag)(index) += real_scale * imag + imag_scale * real;
	}
}

/*****************************************************************************/

/*! \brief Copy a complex field into new grid functions on the same space.
*   \param source field to copy
*   \return independent copy
*/
inline result::ComplexField CloneField(const result::ComplexField &source)
{
	result::ComplexField copy;
	if (!source.real)
	{
		return copy;
	}
	copy.real = std::make_unique<mfem::ParGridFunction>(
		source.real->ParFESpace());
	copy.imag = std::make_unique<mfem::ParGridFunction>(
		source.imag->ParFESpace());
	*copy.real = *source.real;
	*copy.imag = *source.imag;
	return copy;
}

/*****************************************************************************/

/*! \brief Sum a complex number across the communicator.
*   \param comm communicator
*   \param value local contribution, replaced by the sum
*/
inline void Reduce(MPI_Comm comm, std::complex<double> &value)
{
	double buffer[2] = {value.real(), value.imag()};
	MPI_Allreduce(MPI_IN_PLACE, buffer, 2, MPI_DOUBLE, MPI_SUM, comm);
	value = {buffer[0], buffer[1]};
}

/*****************************************************************************/

/*! \brief Sum a real number across the communicator. */
inline void Reduce(MPI_Comm comm, double &value)
{
	MPI_Allreduce(MPI_IN_PLACE, &value, 1, MPI_DOUBLE, MPI_SUM, comm);
}

/*****************************************************************************/

/*! \brief Integrate |vector|^2. Empty fields contribute zero.
*   \param field complex vector field
*   \return the integral
*/
inline double VectorNorm2(const result::ComplexField &field)
{
	if (!field.real)
	{
		return 0.0;
	}
	auto &mesh = *field.real->ParFESpace()->GetParMesh();
	auto &space = *field.real->ParFESpace();
	double local = 0.0;
	for (int element = 0; element < mesh.GetNE(); ++element)
	{
		auto *transformation = mesh.GetElementTransformation(element);
		const auto &finite = *space.GetFE(element);
		const int order = 2 * finite.GetOrder() + 2;
		const auto &rule = mfem::IntRules.Get(
			transformation->GetGeometryType(), order);
		for (int point = 0; point < rule.GetNPoints(); ++point)
		{
			const auto &integration = rule.IntPoint(point);
			transformation->SetIntPoint(&integration);
			auto real = mfem::Vector{};
			auto imag = mfem::Vector{};
			field.real->GetVectorValue(element, integration, real);
			field.imag->GetVectorValue(element, integration, imag);
			double magnitude = 0.0;
			for (int component = 0; component < real.Size(); ++component)
			{
				magnitude += real(component) * real(component);
				magnitude += imag(component) * imag(component);
			}
			local += magnitude * integration.weight * transformation->Weight();
		}
	}
	Reduce(mesh.GetComm(), local);
	return local;
}

/*****************************************************************************/

/*! \brief Integrate |scalar|^2. */
inline double ScalarNorm2(const result::ComplexField &field)
{
	if (!field.real)
	{
		return 0.0;
	}
	auto &mesh = *field.real->ParFESpace()->GetParMesh();
	auto &space = *field.real->ParFESpace();
	double local = 0.0;
	for (int element = 0; element < mesh.GetNE(); ++element)
	{
		auto *transformation = mesh.GetElementTransformation(element);
		const auto &finite = *space.GetFE(element);
		const int order = 2 * finite.GetOrder() + 2;
		const auto &rule = mfem::IntRules.Get(
			transformation->GetGeometryType(), order);
		for (int point = 0; point < rule.GetNPoints(); ++point)
		{
			const auto &integration = rule.IntPoint(point);
			transformation->SetIntPoint(&integration);
			const double real = field.real->GetValue(element, integration);
			const double imag = field.imag->GetValue(element, integration);
			const double weight = integration.weight * transformation->Weight();
			local += (real * real + imag * imag) * weight;
		}
	}
	Reduce(mesh.GetComm(), local);
	return local;
}

/*****************************************************************************/

/*! \brief Complex L2 product integral a · conj(b).
*   \param left first vector field
*   \param right second vector field
*   \return the integral
*/
inline std::complex<double> VectorInner
(
	const result::ComplexField &left,
	const result::ComplexField &right
)
{
	if (!left.real || !right.real)
	{
		return {};
	}
	auto &mesh = *left.real->ParFESpace()->GetParMesh();
	auto &space = *left.real->ParFESpace();
	auto local = std::complex<double>{};
	for (int element = 0; element < mesh.GetNE(); ++element)
	{
		auto *transformation = mesh.GetElementTransformation(element);
		const auto &finite = *space.GetFE(element);
		const int order = 2 * finite.GetOrder() + 2;
		const auto &rule = mfem::IntRules.Get(
			transformation->GetGeometryType(), order);
		for (int point = 0; point < rule.GetNPoints(); ++point)
		{
			const auto &integration = rule.IntPoint(point);
			transformation->SetIntPoint(&integration);
			auto left_real = mfem::Vector{};
			auto left_imag = mfem::Vector{};
			auto right_real = mfem::Vector{};
			auto right_imag = mfem::Vector{};
			left.real->GetVectorValue(element, integration, left_real);
			left.imag->GetVectorValue(element, integration, left_imag);
			right.real->GetVectorValue(element, integration, right_real);
			right.imag->GetVectorValue(element, integration, right_imag);
			double real = 0.0;
			double imag = 0.0;
			const int components = std::min(left_real.Size(), right_real.Size());
			for (int component = 0; component < components; ++component)
			{
				// a · conj(b) = ar br + ai bi + j (ai br - ar bi)
				real += left_real(component) * right_real(component);
				real += left_imag(component) * right_imag(component);
				imag += left_imag(component) * right_real(component);
				imag -= left_real(component) * right_imag(component);
			}
			const double weight = integration.weight * transformation->Weight();
			local += std::complex<double>{real, imag} * weight;
		}
	}
	Reduce(mesh.GetComm(), local);
	return local;
}

/*****************************************************************************/

/*! \brief Moment that fixes the phase of a transverse mode.
*   \param field transverse electric field
*   \return complex moment whose phase is removed from the mode
*
*   The integral of Et is the TE10 rule. It is zero for every mode with a
*   full number of transverse half-waves (TE20, TE11, TM11), so the number
*   that remains is roundoff. That sign follows the SLEPc vector, the BLAS
*   reduction and the port numbering. The two ports of one guide then differ
*   by pi, and arg(S21) fails while |S21| stays 1. Weights 1, x and y in the
*   port plane keep a finite moment. A near-tie keeps the lowest index, so
*   the TE10 choice does not flicker. When every weight is still roundoff,
*   the phase comes from the strongest field sample, and equal peaks are
*   broken by coordinates rather than by which one is larger in the last digit.
*/
inline std::complex<double> DominantMoment(const result::ComplexField &field)
{
	if (!field.real)
	{
		return {};
	}
	auto &mesh = *field.real->ParFESpace()->GetParMesh();
	auto &space = *field.real->ParFESpace();
	const int dimension = mesh.SpaceDimension();
	const int axes = std::min(dimension, 3);

	double lower[3] = {0.0, 0.0, 0.0};
	double upper[3] = {0.0, 0.0, 0.0};
	for (int axis = 0; axis < axes; ++axis)
	{
		lower[axis] = 1.0e300;
		upper[axis] = -1.0e300;
	}
	for (int vertex = 0; vertex < mesh.GetNV(); ++vertex)
	{
		const double *coordinate = mesh.GetVertex(vertex);
		for (int axis = 0; axis < axes; ++axis)
		{
			lower[axis] = std::min(lower[axis], coordinate[axis]);
			upper[axis] = std::max(upper[axis], coordinate[axis]);
		}
	}
	MPI_Allreduce(MPI_IN_PLACE, lower, 3, MPI_DOUBLE, MPI_MIN, mesh.GetComm());
	MPI_Allreduce(MPI_IN_PLACE, upper, 3, MPI_DOUBLE, MPI_MAX, mesh.GetComm());
	double span = 0.0;
	for (int axis = 0; axis < axes; ++axis)
	{
		span = std::max(span, upper[axis] - lower[axis]);
	}
	if (!(span > 0.0))
	{
		span = 1.0;
	}
	const double middle[2] = {
		axes > 0 ? 0.5 * (lower[0] + upper[0]) : 0.0,
		axes > 1 ? 0.5 * (lower[1] + upper[1]) : 0.0
	};

	// weight 0 is the constant, then x and y measured from the port center.
	// Component is the fast index, so a tie prefers the historical TE10 moment.
	constexpr int weights = 3;
	constexpr int slots = weights * 3;
	double moment_real[slots] = {};
	double moment_imag[slots] = {};
	double norm2 = 0.0;

	double peak_magnitude = -1.0;
	double peak_position[3] = {0.0, 0.0, 0.0};
	int peak_component = 0;
	double peak_real = 0.0;
	double peak_imag = 0.0;

	for (int element = 0; element < mesh.GetNE(); ++element)
	{
		auto *transformation = mesh.GetElementTransformation(element);
		const auto &finite = *space.GetFE(element);
		const int order = 2 * finite.GetOrder() + 2;
		const auto &rule = mfem::IntRules.Get(
			transformation->GetGeometryType(), order);
		for (int index = 0; index < rule.GetNPoints(); ++index)
		{
			const auto &integration = rule.IntPoint(index);
			transformation->SetIntPoint(&integration);
			auto real = mfem::Vector{};
			auto imag = mfem::Vector{};
			field.real->GetVectorValue(element, integration, real);
			field.imag->GetVectorValue(element, integration, imag);
			auto position = mfem::Vector(dimension);
			transformation->Transform(integration, position);
			const double x = dimension > 0 ? position(0) : 0.0;
			const double y = dimension > 1 ? position(1) : 0.0;
			const double z = dimension > 2 ? position(2) : 0.0;
			const double weight_value[weights] = {
				1.0,
				(x - middle[0]) / span,
				(y - middle[1]) / span
			};
			const double weight = integration.weight * transformation->Weight();
			const int components = std::min(real.Size(), 3);
			for (int component = 0; component < components; ++component)
			{
				const double value_real = real(component);
				const double value_imag = imag(component);
				norm2 += weight * (value_real * value_real + value_imag * value_imag);
				for (int weight_index = 0; weight_index < weights; ++weight_index)
				{
					const int slot = weight_index * 3 + component;
					const double sample = weight * weight_value[weight_index];
					moment_real[slot] += sample * value_real;
					moment_imag[slot] += sample * value_imag;
				}
				const double magnitude = std::hypot(value_real, value_imag);
				const double tie = 1.0e-6 * std::max(magnitude, peak_magnitude);
				const bool larger = magnitude > peak_magnitude + tie;
				const bool tied = !larger &&
					peak_magnitude >= 0.0 &&
					std::abs(magnitude - peak_magnitude) <= tie;
				const bool earlier = tied && (
					x < peak_position[0] ||
					(x == peak_position[0] && y < peak_position[1]) ||
					(x == peak_position[0] && y == peak_position[1] &&
						z < peak_position[2]) ||
					(x == peak_position[0] && y == peak_position[1] &&
						z == peak_position[2] && component < peak_component));
				if (peak_magnitude < 0.0 || larger || earlier)
				{
					peak_magnitude = magnitude;
					peak_position[0] = x;
					peak_position[1] = y;
					peak_position[2] = z;
					peak_component = component;
					peak_real = value_real;
					peak_imag = value_imag;
				}
			}
		}
	}

	MPI_Allreduce(
		MPI_IN_PLACE, moment_real, slots, MPI_DOUBLE, MPI_SUM, mesh.GetComm());
	MPI_Allreduce(
		MPI_IN_PLACE, moment_imag, slots, MPI_DOUBLE, MPI_SUM, mesh.GetComm());
	MPI_Allreduce(MPI_IN_PLACE, &norm2, 1, MPI_DOUBLE, MPI_SUM, mesh.GetComm());

	double best_magnitude = 0.0;
	for (int slot = 0; slot < slots; ++slot)
	{
		best_magnitude = std::max(
			best_magnitude, std::hypot(moment_real[slot], moment_imag[slot]));
	}
	const double floor = 1.0e-8 * std::sqrt(std::max(norm2, 0.0));
	if (best_magnitude > floor)
	{
		const double accept = best_magnitude * (1.0 - 1.0e-4);
		for (int slot = 0; slot < slots; ++slot)
		{
			const double magnitude = std::hypot(moment_real[slot], moment_imag[slot]);
			if (magnitude >= accept)
			{
				return {moment_real[slot], moment_imag[slot]};
			}
		}
	}

	// One sample per rank. Coordinates break a tie, so two equal peaks of
	// opposite sign cannot swap when a reduction changes the last digit.
	double pack[8] = {
		peak_magnitude,
		peak_position[0], peak_position[1], peak_position[2],
		static_cast<double>(peak_component),
		peak_real, peak_imag, 0.0
	};
	int ranks = 1;
	MPI_Comm_size(mesh.GetComm(), &ranks);
	auto gathered = std::vector<double>(static_cast<std::size_t>(ranks) * 8);
	MPI_Allgather(
		pack, 8, MPI_DOUBLE, gathered.data(), 8, MPI_DOUBLE, mesh.GetComm());
	int chosen = 0;
	for (int rank = 1; rank < ranks; ++rank)
	{
		const double *left = gathered.data() + static_cast<std::size_t>(chosen) * 8;
		const double *right = gathered.data() + static_cast<std::size_t>(rank) * 8;
		const double scale = std::max(left[0], right[0]);
		const double tie = 1.0e-6 * std::max(scale, 1.0);
		bool right_wins = false;
		if (std::abs(left[0] - right[0]) > tie)
		{
			right_wins = right[0] > left[0];
		}
		else if (right[1] != left[1])
		{
			right_wins = right[1] < left[1];
		}
		else if (right[2] != left[2])
		{
			right_wins = right[2] < left[2];
		}
		else if (right[3] != left[3])
		{
			right_wins = right[3] < left[3];
		}
		else
		{
			right_wins = right[4] < left[4];
		}
		if (right_wins)
		{
			chosen = rank;
		}
	}
	const double *winner = gathered.data() + static_cast<std::size_t>(chosen) * 8;
	return {winner[5], winner[6]};
}

/*****************************************************************************/

/*! \brief Locate one physical point in a parallel mesh.
*   \param mesh mesh to search
*   \param point coordinates
*   \param element filled with the element index when found
*   \param integration filled with the reference coordinates
*   \return false when this rank does not own the point
*/
inline bool LocatePoint
(
	mfem::ParMesh &mesh,
	const std::array<double, 3> &point,
	int &element,
	mfem::IntegrationPoint &integration
)
{
	const int dimension = mesh.SpaceDimension();
	auto points = mfem::DenseMatrix(dimension, 1);
	for (int axis = 0; axis < dimension; ++axis)
	{
		points(axis, 0) = point[static_cast<std::size_t>(axis)];
	}
	auto elements = mfem::Array<int>{};
	auto integrations = mfem::Array<mfem::IntegrationPoint>{};
	mesh.FindPoints(points, elements, integrations, false);
	if (elements.Size() == 0 || elements[0] < 0)
	{
		return false;
	}
	element = elements[0];
	integration = integrations[0];
	return true;
}

/*****************************************************************************/

/*! \brief Integrate a complex vector field along a polyline, E · dl.
*   \param field vector field
*   \param path polyline in mesh coordinates
*   \return the integral
*/
inline std::complex<double> IntegrateTangent
(
	const result::ComplexField &field,
	const model::Polyline &path
)
{
	if (!field.real || path.points.size() < 2)
	{
		return {};
	}

	// Four-point Gauss rule on each panel of a composite segment.
	constexpr int gauss = 4;
	constexpr double node[gauss] = {
		-0.8611363115940526, -0.3399810435848563,
		0.3399810435848563, 0.8611363115940526
	};
	constexpr double weight[gauss] = {
		0.3478548451374538, 0.6521451548625461,
		0.6521451548625461, 0.3478548451374538
	};
	constexpr int panels = 16;

	auto &mesh = *field.real->ParFESpace()->GetParMesh();
	auto local = std::complex<double>{};
	for (std::size_t segment = 0; segment + 1 < path.points.size(); ++segment)
	{
		const auto &start = path.points[segment];
		const auto &end = path.points[segment + 1];
		const double dx = end[0] - start[0];
		const double dy = end[1] - start[1];
		const double dz = end[2] - start[2];
		const double length = std::sqrt(dx * dx + dy * dy + dz * dz);
		if (!(length > 0.0))
		{
			continue;
		}
		const double tangent[3] = {dx / length, dy / length, dz / length};
		const double panel = length / static_cast<double>(panels);
		for (int panel_index = 0; panel_index < panels; ++panel_index)
		{
			const double panel_start =
				static_cast<double>(panel_index) * panel;
			const double half = 0.5 * panel;
			const double mid = panel_start + half;
			for (int sample = 0; sample < gauss; ++sample)
			{
				const double distance = mid + half * node[sample];
				const double fraction = distance / length;
				const std::array<double, 3> point = {
					start[0] + fraction * dx,
					start[1] + fraction * dy,
					start[2] + fraction * dz
				};
				int element = 0;
				auto integration = mfem::IntegrationPoint{};
				if (!LocatePoint(mesh, point, element, integration))
				{
					continue;
				}
				auto real = mfem::Vector{};
				auto imag = mfem::Vector{};
				field.real->GetVectorValue(element, integration, real);
				field.imag->GetVectorValue(element, integration, imag);
				double real_dot = 0.0;
				double imag_dot = 0.0;
				const int components = std::min(real.Size(), 3);
				for (int component = 0; component < components; ++component)
				{
					real_dot += real(component) * tangent[component];
					imag_dot += imag(component) * tangent[component];
				}
				local += std::complex<double>{real_dot, imag_dot} *
					(weight[sample] * half);
			}
		}
	}
	Reduce(mesh.GetComm(), local);
	return local;
}

/*****************************************************************************/

/*! \brief Longitudinal power (1/2) integral (Et x conj(Ht)) · z for a flat port.
*
*   The sign is the +z component, which is the direction in which a
*   positive real gamma of the form j beta carries positive power. A
*   surface mesh extracted from z = constant uses the same component.
*
*   \param electric transverse electric field
*   \param magnetic transverse magnetic field
*   \return complex power
*/
inline std::complex<double> PoyntingPower
(
	const result::ComplexField &electric,
	const result::ComplexField &magnetic
)
{
	if (!electric.real || !magnetic.real)
	{
		return {};
	}
	auto &mesh = *electric.real->ParFESpace()->GetParMesh();
	auto &space = *electric.real->ParFESpace();
	auto local = std::complex<double>{};
	for (int element = 0; element < mesh.GetNE(); ++element)
	{
		auto *transformation = mesh.GetElementTransformation(element);
		const auto &finite = *space.GetFE(element);
		const int order = 2 * finite.GetOrder() + 3;
		const auto &rule = mfem::IntRules.Get(
			transformation->GetGeometryType(), order);
		for (int point = 0; point < rule.GetNPoints(); ++point)
		{
			const auto &integration = rule.IntPoint(point);
			transformation->SetIntPoint(&integration);
			auto electric_real = mfem::Vector{};
			auto electric_imag = mfem::Vector{};
			auto magnetic_real = mfem::Vector{};
			auto magnetic_imag = mfem::Vector{};
			electric.real->GetVectorValue(element, integration, electric_real);
			electric.imag->GetVectorValue(element, integration, electric_imag);
			magnetic.real->GetVectorValue(element, integration, magnetic_real);
			magnetic.imag->GetVectorValue(element, integration, magnetic_imag);
			if (electric_real.Size() < 2 || magnetic_real.Size() < 2)
			{
				continue;
			}
			// (Ex Hy* - Ey Hx*), then one half outside the loop.
			const auto hy = std::complex<double>{
				magnetic_real(1), magnetic_imag(1)};
			const auto hx = std::complex<double>{
				magnetic_real(0), magnetic_imag(0)};
			const auto ex = std::complex<double>{
				electric_real(0), electric_imag(0)};
			const auto ey = std::complex<double>{
				electric_real(1), electric_imag(1)};
			const auto cross = ex * std::conj(hy) - ey * std::conj(hx);
			const double weight = integration.weight * transformation->Weight();
			local += cross * weight;
		}
	}
	Reduce(mesh.GetComm(), local);
	return 0.5 * local;
}

/*****************************************************************************/

/*! \brief Power of a homogeneous transverse-electric mode from |Et|^2.
*
*   P = (1/2) conj(gamma / (j omega mu)) integral |Et|^2. This is the
*   identity used by the WR-90 port regression and it matches the Poynting
*   integral when Ez = 0 and mu is constant.
*
*   \param electric transverse electric field
*   \param gamma outgoing propagation constant
*   \param frequency_hz frequency in hertz
*   \param mu_r relative permeability
*   \return complex power
*/
inline std::complex<double> TransverseElectricPower
(
	const result::ComplexField &electric,
	std::complex<double> gamma,
	double frequency_hz,
	double mu_r
)
{
	const auto j = std::complex<double>{0.0, 1.0};
	const double omega_mu =
		constants::AngularFrequency(frequency_hz) * constants::Mu0 * mu_r;
	const auto prefactor = std::conj(gamma / (j * omega_mu));
	return 0.5 * prefactor * VectorNorm2(electric);
}

/*****************************************************************************/

inline bool SameLosslessFill
(
	const model::Model &model,
	double &epsilon_r,
	double &mu_r
);

/*! \brief Power of one mode: Poynting when Ht exists, otherwise the TE identity.
*   \param model markup, used for the homogeneous permeability
*   \param mode mode whose fields are read
*   \param frequency_hz frequency in hertz
*   \return complex longitudinal power
*/
inline std::complex<double> ModePower
(
	const model::Model &model,
	const result::PortMode &mode,
	double frequency_hz
)
{
	if (mode.magnetic_t.real)
	{
		return PoyntingPower(mode.electric_t, mode.magnetic_t);
	}
	double epsilon_r = 1.0;
	double mu_r = 1.0;
	if (!SameLosslessFill(model, epsilon_r, mu_r))
	{
		throw std::runtime_error(
			"piecewise ports need a reconstructed magnetic field");
	}
	return TransverseElectricPower(
		mode.electric_t, mode.gamma, frequency_hz, mu_r);
}

/*****************************************************************************/

/*! \brief True when every material is the same lossless isotropic fill.
*   \param model markup
*   \param epsilon_r common permittivity
*   \param mu_r common permeability
*   \return false for a piecewise or lossy fill
*/
inline bool SameLosslessFill
(
	const model::Model &model,
	double &epsilon_r,
	double &mu_r
)
{
	const auto &mesh = model.Mesh();
	bool first = true;
	for (int element = 0; element < mesh.GetNE(); ++element)
	{
		const auto &law = model.Material(mesh.GetAttribute(element));
		const auto epsilon = law.EpsilonRelative(0.0);
		const auto mu = law.MuRelative(0.0);
		if (epsilon.imag() != 0.0 || mu.imag() != 0.0)
		{
			return false;
		}
		if (first)
		{
			epsilon_r = epsilon.real();
			mu_r = mu.real();
			first = false;
		}
		else if (epsilon.real() != epsilon_r || mu.real() != mu_r)
		{
			return false;
		}
	}
	return !first;
}

/*****************************************************************************/

} // namespace femem::post
