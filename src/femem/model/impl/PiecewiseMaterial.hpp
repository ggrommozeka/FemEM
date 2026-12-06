/*! \file PiecewiseMaterial.hpp
*   \brief Isotropic piecewise-constant material.
*
*   epsilon_c = epsilon0 * epsilon_r * (1 - j tan_delta) for e^{+j omega t}.
*   A constant loss tangent does not depend on frequency, so the mass
*   matrix that uses it may stay in the constant cache.
*/

#pragma once

#include "femem/model/Material.hpp"

#include <complex>
#include <stdexcept>
#include <string>
#include <utility>

namespace femem::model
{

/*****************************************************************************/

/*! \class PiecewiseMaterial
*   \brief One constant isotropic material on one volume attribute.
*/
class PiecewiseMaterial final : public MaterialLaw
{
	public:

	using Parent = MaterialLaw;

	/*! \brief Constructor.
	*   \param attribute volume attribute
	*   \param name material name
	*   \param epsilon_r relative permittivity, real
	*   \param mu_r relative permeability, real
	*   \param tan_delta loss tangent, non-negative
	*/
	PiecewiseMaterial
	(
		int attribute_,
		std::string name_,
		double epsilon_r_,
		double mu_r_,
		double tan_delta_
	)
	:
	attribute(attribute_),
	name(std::move(name_)),
	epsilon_r(epsilon_r_),
	mu_r(mu_r_),
	tan_delta(tan_delta_)
	{
		if (attribute <= 0)
		{
			throw std::invalid_argument("material attribute must be positive");
		}
		if (name.empty())
		{
			throw std::invalid_argument("material name is empty");
		}
		if (!(epsilon_r > 0.0) || !(mu_r > 0.0) || tan_delta < 0.0)
		{
			throw std::invalid_argument(
				"permittivity, permeability and loss tangent are out of range");
		}
	}

	int Attribute() const override
	{
		return attribute;
	}

	std::string_view Name() const override
	{
		return name;
	}

	bool DependsOnFrequency() const override
	{
		return false;
	}

	std::complex<double> EpsilonRelative(double) const override
	{
		return {epsilon_r, -epsilon_r * tan_delta};
	}

	std::complex<double> MuRelative(double) const override
	{
		return {mu_r, 0.0};
	}

	private:

	int attribute; //!< volume attribute
	std::string name; //!< material name
	double epsilon_r; //!< real relative permittivity
	double mu_r; //!< real relative permeability
	double tan_delta; //!< electric loss tangent
};

/*****************************************************************************/

} // namespace femem::model
