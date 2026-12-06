/*! \file Constants.hpp
*   \brief SI constants shared by every solver.
*
*   One source for c, mu0, epsilon0 and eta0. Frequency enters the
*   discrete problem only through Wavenumber and AngularFrequency.
*/

#pragma once

#include <cmath>
#include <numbers>

namespace femem::constants
{

/*****************************************************************************/

inline constexpr double Pi = std::numbers::pi;
inline constexpr double SpeedOfLight = 299792458.0;
inline constexpr double Mu0 = 4.0e-7 * Pi;
inline constexpr double Epsilon0 = 1.0 / (Mu0 * SpeedOfLight * SpeedOfLight);
inline constexpr double Eta0 = Mu0 * SpeedOfLight;

/*****************************************************************************/

/*! \brief Free-space wavenumber k0 = 2 pi f / c, rad/m.
*   \param frequency_hz frequency in hertz
*   \return k0
*/
inline double Wavenumber(double frequency_hz)
{
	return 2.0 * Pi * frequency_hz / SpeedOfLight;
}

/*****************************************************************************/

/*! \brief Angular frequency omega = 2 pi f, rad/s.
*   \param frequency_hz frequency in hertz
*   \return omega
*/
inline double AngularFrequency(double frequency_hz)
{
	return 2.0 * Pi * frequency_hz;
}

/*****************************************************************************/

} // namespace femem::constants
