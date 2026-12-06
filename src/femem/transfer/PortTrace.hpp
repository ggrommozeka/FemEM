/*! \file PortTrace.hpp
*   \brief How a port mode becomes a tangential field on a volume face.
*
*   SubmeshTrace copies degrees of freedom when the cross-section is the
*   face submesh. ProjectionTrace is the mass-matrix projection used when
*   the cross-section was meshed on its own. Neither lift is implemented
*   in this version; the waveguide tests still use their geometric transfer.
*/

#pragma once

#include "femem/result/PortMode.hpp"

#include "mfem.hpp"

#include <stdexcept>
#include <string>

namespace femem::transfer
{

/*****************************************************************************/

/*! \struct PortBinding
*   \brief One port face and the spectrum computed on it.
*/
struct PortBinding
{
	std::string port_name; //!< port name in the model
	int boundary_attribute = 0; //!< face attribute
	const result::PortSpectrum *spectrum = nullptr; //!< not owned
	double length_to_reference_m = 0.0; //!< reference plane, metres
};

/*****************************************************************************/

/*! \class PortTrace
*   \brief Lift one mode into a volume Nedelec space. Zero off the face.
*/
class PortTrace
{
	public:

	/*! \brief Destructor. */
	virtual ~PortTrace() = default;

	/*! \brief Tangential trace of one mode.
	*   \param mode port mode
	*   \param volume volume Nedelec space
	*   \return complex field supported on the port face
	*/
	virtual result::ComplexField Lift
	(
		const result::PortMode &mode,
		mfem::ParFiniteElementSpace &volume
	) const = 0;
};

/*****************************************************************************/

/*! \class SubmeshTrace
*   \brief Degree-of-freedom copy from a face submesh. Not implemented yet.
*/
class SubmeshTrace final : public PortTrace
{
	public:

	using Parent = PortTrace;

	result::ComplexField Lift
	(
		const result::PortMode &,
		mfem::ParFiniteElementSpace &
	) const override
	{
		throw std::logic_error("SubmeshTrace is not implemented in this version");
	}
};

/*****************************************************************************/

/*! \class ProjectionTrace
*   \brief L2 projection of a separately meshed cross-section. Not implemented.
*/
class ProjectionTrace final : public PortTrace
{
	public:

	using Parent = PortTrace;

	result::ComplexField Lift
	(
		const result::PortMode &,
		mfem::ParFiniteElementSpace &
	) const override
	{
		throw std::logic_error(
			"ProjectionTrace is not implemented in this version");
	}
};

/*****************************************************************************/

} // namespace femem::transfer
