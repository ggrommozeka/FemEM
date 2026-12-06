/*! \file PortBoundaryTerm.hpp
*   \brief Outgoing port boundary terms for a later driven solver.
*
*   Three operators, with no boolean switch between them. None of them
*   is applied to a volume system in this version. FirstOrderTerm is the
*   +gamma mass that the existing waveguide tests already assemble by
*   hand. The sign stays positive: gamma is the outgoing sheet.
*/

#pragma once

#include <complex>
#include <stdexcept>
#include <string_view>

namespace femem::formulation
{

/*****************************************************************************/

/*! \class PortBoundaryTerm
*   \brief One outgoing condition on a port face.
*/
class PortBoundaryTerm
{
	public:

	/*! \brief Destructor. */
	virtual ~PortBoundaryTerm() = default;

	/*! \brief Short name of the operator. */
	virtual std::string_view Name() const = 0;
};

/*****************************************************************************/

/*! \class FirstOrderTerm
*   \brief Boundary mass with coefficient +gamma of one mode.
*/
class FirstOrderTerm final : public PortBoundaryTerm
{
	public:

	using Parent = PortBoundaryTerm;

	/*! \brief Constructor.
	*   \param gamma outgoing propagation constant
	*/
	explicit FirstOrderTerm(std::complex<double> gamma)
	:
	gamma(gamma)
	{
	}

	std::string_view Name() const override
	{
		return "first-order";
	}

	/*! \brief Outgoing gamma. The boundary mass uses this value, not -gamma. */
	std::complex<double> Gamma() const
	{
		return gamma;
	}

	private:

	std::complex<double> gamma; //!< outgoing sheet
};

/*****************************************************************************/

/*! \class TransverseOperatorTerm
*   \brief (1/gamma) (rot_t rot_t - k0^2 epsilon) on one homogeneous mode.
*/
class TransverseOperatorTerm final : public PortBoundaryTerm
{
	public:

	using Parent = PortBoundaryTerm;

	explicit TransverseOperatorTerm(std::complex<double> gamma)
	:
	gamma(gamma)
	{
		if (std::norm(gamma) == 0.0)
		{
			throw std::invalid_argument(
				"the transverse port operator needs a nonzero gamma");
		}
	}

	std::string_view Name() const override
	{
		return "transverse-operator";
	}

	/*! \brief 1/gamma, the coefficient in front of the transverse operator. */
	std::complex<double> InverseGamma() const
	{
		return 1.0 / gamma;
	}

	private:

	std::complex<double> gamma;
};

/*****************************************************************************/

/*! \class ModalTerm
*   \brief Sum of gamma_m times the projector onto mode m.
*
*   Not applied in this version. The type is here so the driven solver
*   does not grow a boolean in its place.
*/
class ModalTerm final : public PortBoundaryTerm
{
	public:

	using Parent = PortBoundaryTerm;

	std::string_view Name() const override
	{
		return "modal";
	}
};

/*****************************************************************************/

} // namespace femem::formulation
