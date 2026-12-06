/*! \file PortForm.hpp
*   \brief Shared helpers for the port formulations.
*/

#pragma once

#include "femem/model/Model.hpp"

#include "mfem.hpp"

#include <stdexcept>
#include <string>

namespace femem::formulation
{

/*****************************************************************************/

/*! \brief Essential-boundary marker: PEC is essential, PMC is natural.
*   \param model attribute tables
*   \param mesh mesh whose boundary attributes are marked
*   \param essential output marker, 1 on PEC attributes
*/
inline void MarkElectricWalls
(
	const model::Model &model,
	const mfem::Mesh &mesh,
	mfem::Array<int> &essential
)
{
	essential.SetSize(0);
	if (mesh.bdr_attributes.Size() == 0)
	{
		return;
	}

	essential.SetSize(mesh.bdr_attributes.Max());
	essential = 0;
	for (int index = 0; index < mesh.bdr_attributes.Size(); ++index)
	{
		const int attribute = mesh.bdr_attributes[index];
		const auto kind = model.Boundary(attribute);
		if (kind == model::BoundaryKind::pec)
		{
			essential[attribute - 1] = 1;
		}
		else if (kind == model::BoundaryKind::pmc)
		{
			essential[attribute - 1] = 0;
		}
		else if (kind == model::BoundaryKind::open_boundary)
		{
			throw std::invalid_argument(
				"open boundaries are not assembled in this version");
		}
		else if (kind == model::BoundaryKind::impedance)
		{
			throw std::invalid_argument(
				"impedance walls are not assembled in this version");
		}
		else
		{
			throw std::invalid_argument(
				"a port boundary belongs on a three-dimensional face, "
				"not on the outline of a cross-section");
		}
	}
}

/*****************************************************************************/

/*! \brief Fill a piecewise coefficient from the real part of a material law.
*   \param model attribute tables
*   \param mesh mesh whose volume attributes are visited
*   \param frequency frequency passed to the material law
*   \param permeability when true, read mu_r; otherwise epsilon_r
*   \param values output, indexed by attribute - 1
*   \param any_loss set when a loss tangent is nonzero
*/
inline void FillRealCoefficient
(
	const model::Model &model,
	const mfem::Mesh &mesh,
	double frequency,
	bool permeability,
	mfem::Vector &values,
	bool &any_loss
)
{
	any_loss = false;
	if (mesh.attributes.Size() == 0)
	{
		throw std::invalid_argument("mesh has no volume attributes");
	}
	values.SetSize(mesh.attributes.Max());
	values = 0.0;
	for (int index = 0; index < mesh.attributes.Size(); ++index)
	{
		const int attribute = mesh.attributes[index];
		const auto &law = model.Material(attribute);
		const auto value = permeability
			? law.MuRelative(frequency)
			: law.EpsilonRelative(frequency);
		if (value.imag() != 0.0)
		{
			any_loss = true;
		}
		values(attribute - 1) = value.real();
	}
}

/*****************************************************************************/

/*! \brief True when every volume attribute shares one lossless isotropic fill.
*   \param model attribute tables
*   \param epsilon_r filled with the common relative permittivity
*   \param mu_r filled with the common relative permeability
*   \return false when the fill is piecewise or lossy
*/
inline bool HomogeneousLossless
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

} // namespace femem::formulation
