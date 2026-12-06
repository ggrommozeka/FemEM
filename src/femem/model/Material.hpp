/*! \file Material.hpp
*   \brief Frequency-aware isotropic material law.
*/

#pragma once

#include <complex>
#include <string>
#include <string_view>

namespace femem::model
{

/*****************************************************************************/

/*! \class MaterialLaw
*   \brief Permittivity and permeability of one mesh attribute.
*
*   The first implementation is piecewise constant. A tensor or a
*   dispersive law replaces the whole object; assembly does not grow
*   a branch for that case.
*/
class MaterialLaw
{
	public:

	/*! \brief Destructor. */
	virtual ~MaterialLaw() = default;

	/*! \brief Mesh attribute this law fills. */
	virtual int Attribute() const = 0;

	/*! \brief Unique material name. */
	virtual std::string_view Name() const = 0;

	/*! \brief True when the coefficients themselves depend on frequency.
	*
	*   A constant loss tangent does not. A skin-effect impedance does.
	*/
	virtual bool DependsOnFrequency() const = 0;

	/*! \brief Relative permittivity, possibly complex.
	*   \param frequency frequency in hertz
	*/
	virtual std::complex<double> EpsilonRelative(double frequency) const = 0;

	/*! \brief Relative permeability, possibly complex.
	*   \param frequency frequency in hertz
	*/
	virtual std::complex<double> MuRelative(double frequency) const = 0;
};

/*****************************************************************************/

} // namespace femem::model
