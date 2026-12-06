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

/*! \brief Cartesian moment of the strongest component of a transverse field.
*   \param field transverse electric field
*   \return integral of that component, used to fix the phase
*/
inline std::complex<double> DominantMoment(const result::ComplexField &field)
{
	if (!field.real)
	{
		return {};
	}
	auto &mesh = *field.real->ParFESpace()->GetParMesh();
	auto &space = *field.real->ParFESpace();
	double moment_real[3] = {0.0, 0.0, 0.0};
	double moment_imag[3] = {0.0, 0.0, 0.0};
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
			const double weight = integration.weight * transformation->Weight();
			const int components = std::min(real.Size(), 3);
			for (int component = 0; component < components; ++component)
			{
				moment_real[component] += weight * real(component);
				moment_imag[component] += weight * imag(component);
			}
		}
	}
	MPI_Allreduce(
		MPI_IN_PLACE, moment_real, 3, MPI_DOUBLE, MPI_SUM, mesh.GetComm());
	MPI_Allreduce(
		MPI_IN_PLACE, moment_imag, 3, MPI_DOUBLE, MPI_SUM, mesh.GetComm());

	int best = 0;
	double best_magnitude = -1.0;
	for (int component = 0; component < 3; ++component)
	{
		const double magnitude = std::hypot(
			moment_real[component], moment_imag[component]);
		if (magnitude > best_magnitude)
		{
			best_magnitude = magnitude;
			best = component;
		}
	}
	return {moment_real[best], moment_imag[best]};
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
