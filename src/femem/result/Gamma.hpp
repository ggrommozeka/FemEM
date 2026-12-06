/*! \file Gamma.hpp
*   \brief Outgoing propagation sheet gamma = alpha + j beta.
*
*   Time dependence is e^{+j omega t}. A wave leaving the port along the
*   outward normal s behaves as e^{-gamma s}, with alpha >= 0 and, on the
*   imaginary axis, beta >= 0. A real beta is not a substitute for gamma.
*/

#pragma once

#include <cmath>
#include <complex>

namespace femem::result
{

/*****************************************************************************/

/*! \brief Outgoing gamma from a cutoff eigenvalue.
*
*   kc2 is the geometric eigenvalue of curl curl, independent of frequency.
*   Homogeneous epsilon_r and mu_r enter only here:
*   gamma = j sqrt(k0^2 eps mu - kc2) above cutoff and
*   gamma = +sqrt(kc2 - k0^2 eps mu) below cutoff.
*   std::sqrt of a negative real is not used; the branch is explicit.
*
*   \param k0 free-space wavenumber
*   \param kc2 geometric cutoff eigenvalue
*   \param epsilon_r relative permittivity, real and positive
*   \param mu_r relative permeability, real and positive
*   \return outgoing gamma
*/
inline std::complex<double> OutgoingFromCutoff
(
	double k0,
	double kc2,
	double epsilon_r = 1.0,
	double mu_r = 1.0
)
{
	const double gap = k0 * k0 * epsilon_r * mu_r - kc2;
	if (gap >= 0.0)
	{
		return {0.0, std::sqrt(gap)};
	}
	return {std::sqrt(-gap), 0.0};
}

/*****************************************************************************/

/*! \brief Outgoing gamma from a mixed-form eigenvalue lambda = gamma^2.
*
*   The principal square root already has a non-negative real part.
*   A purely imaginary result is flipped so the imaginary part is
*   non-negative (propagating sheet +j beta, not -j beta).
*
*   \param lambda eigenvalue of the mixed eigenproblem
*   \return outgoing gamma
*/
inline std::complex<double> OutgoingGamma(std::complex<double> lambda)
{
	std::complex<double> gamma = std::sqrt(lambda);
	if (gamma.real() < 0.0)
	{
		gamma = -gamma;
	}
	if (gamma.real() == 0.0 && gamma.imag() < 0.0)
	{
		gamma = -gamma;
	}
	return gamma;
}

/*****************************************************************************/

} // namespace femem::result
