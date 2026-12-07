/*! \file PortMode.hpp
*   \brief Port spectrum, one mode, and the result object a solver returns.
*
*   Fields are pairs of parallel grid functions because this stack has no
*   complex grid function. The grid functions borrow the discretization's
*   finite-element spaces; those spaces must outlive the result.
*/

#pragma once

#include "femem/model/Model.hpp"

#include "mfem.hpp"

#include <complex>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace femem::result
{

/*****************************************************************************/

/*! \struct ComplexField
*   \brief Real and imaginary parts of one field.
*/
struct ComplexField
{
	std::unique_ptr<mfem::ParGridFunction> real; //!< real part, may be empty
	std::unique_ptr<mfem::ParGridFunction> imag; //!< imaginary part
};

/*****************************************************************************/

/*! \struct TerminalValue
*   \brief Voltage and current of one terminal on one mode.
*/
struct TerminalValue
{
	std::string terminal; //!< terminal name
	std::complex<double> voltage; //!< path integral of Et, zero if no path
	std::complex<double> current; //!< loop integral of Ht, zero if no loop
};

/*****************************************************************************/

/*! \struct ImpedanceValue
*   \brief Whichever of Zpi, Zpv and Zvi the markup can support.
*
*   A definition whose path was not provided is absent. It is not zero.
*/
struct ImpedanceValue
{
	std::complex<double> pi; //!< 2 P / |I|^2
	std::complex<double> pv; //!< (1/2) |V|^2 / conj(P)
	std::complex<double> vi; //!< V / I
	bool has_pi = false; //!< current loop was available
	bool has_pv = false; //!< voltage path was available
	bool has_vi = false; //!< both voltage and current were available
};

/*****************************************************************************/

/*! \enum NormalizationKind
*   \brief How a mode was scaled after its phase was fixed.
*/
enum class NormalizationKind
{
	none,
	field_l2,
	power
};

/*****************************************************************************/

/*! \struct PortMode
*   \brief One outgoing port mode.
*
*   gamma is always the outgoing sheet. lambda is the raw eigenvalue
*   (kc^2 for the cutoff formulation, gamma^2 for the mixed formulation)
*   so the filter can tell a TEM mode from the curl kernel.
*/
struct PortMode
{
	int index = -1; //!< stable across a sweep after tracking
	std::complex<double> lambda; //!< raw eigenvalue
	std::complex<double> gamma; //!< outgoing alpha + j beta
	double kc2 = 0.0; //!< geometric cutoff, filled for the cutoff formulation
	model::ModeKind kind = model::ModeKind::hybrid; //!< classified by the filter
	bool propagating = false; //!< false when the mode is below cutoff
	NormalizationKind normalization = NormalizationKind::none;
	double residual = 0.0; //!< relative eigen-residual

	ComplexField electric_t; //!< transverse electric field
	ComplexField electric_z; //!< longitudinal electric field
	ComplexField magnetic_t; //!< transverse magnetic field
	ComplexField magnetic_z; //!< longitudinal magnetic field

	std::complex<double> power; //!< (1/2) integral (Et x Ht*) · n
	std::vector<TerminalValue> terminals; //!< one entry per terminal
	ImpedanceValue impedance; //!< definitions the markup supports
};

/*****************************************************************************/

/*! \struct PortSpectrum
*   \brief Every mode kept at one frequency.
*
*   This is the object a later FullwaveSolver consumes. It needs gamma,
*   the normalization kind, and Et. Longitudinal fields are for impedance
*   and export.
*/
struct PortSpectrum
{
	model::Frequency frequency; //!< frequency the operators were combined at
	int order = 0; //!< finite-element order
	std::string formulation; //!< "cutoff" or "mixed"
	std::vector<PortMode> modes; //!< kept modes
};

/*****************************************************************************/

/*! \struct DrivenSolution
*   \brief Placeholder for a three-dimensional driven solution.
*
*   FullwaveSolver is not implemented in this version. The type is part
*   of the contract so the port result and the driven result share Result.
*/
struct DrivenSolution
{
	model::Frequency frequency;
	std::string excited_port;
	std::string excited_mode;
	ComplexField electric;
};

/*****************************************************************************/

/*! \struct Scattering
*   \brief Scattering matrix at one frequency, on the reference planes.
*
*   Not filled until the driven solver exists. length_to_reference_m is
*   the de-embedding distance stored beside S so a later shift is explicit.
*/
struct Scattering
{
	model::Frequency frequency;
	std::vector<std::string> ports;
	std::vector<std::string> modes;
	std::vector<std::complex<double>> matrix; //!< row-major, ports times modes
	double length_to_reference_m = 0.0; //!< reference-plane shift, metres
};

/*****************************************************************************/

/*! \class Result
*   \brief What Solver::Result reports. At most one of each payload.
*/
class Result
{
	public:

	/*! \brief Port spectrum, or null when this solve was not a port solve. */
	const PortSpectrum *Spectrum() const
	{
		return spectrum ? &*spectrum : nullptr;
	}

	/*! \brief Driven field of the last column, or null. */
	const DrivenSolution *Driven() const
	{
		return driven ? &*driven : nullptr;
	}

	/*! \brief Scattering matrix, or null when only a port was solved. */
	const Scattering *S() const
	{
		return scattering ? &*scattering : nullptr;
	}

	/*! \brief Replace the port spectrum. */
	void SetSpectrum(PortSpectrum value)
	{
		spectrum = std::move(value);
	}

	/*! \brief Replace the driven field. */
	void SetDriven(DrivenSolution value)
	{
		driven = std::move(value);
	}

	/*! \brief Replace the scattering matrix. */
	void SetScattering(Scattering value)
	{
		scattering = std::move(value);
	}

	private:

	std::optional<PortSpectrum> spectrum; //!< owned spectrum
	std::optional<DrivenSolution> driven; //!< last driven column
	std::optional<Scattering> scattering; //!< two-port matrix when computed
};

/*****************************************************************************/

} // namespace femem::result
