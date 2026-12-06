/*! \file FullwaveCurlFormulation.hpp
*   \brief Contract for the three-dimensional curl-curl operator.
*
*   The volume operator is rot(1/mu rot E) - k0^2 epsilon E. The port
*   boundary term is not part of this assembly: the mode set and the
*   outgoing sheet come from a PortSpectrum. This version does not
*   assemble the operator. The type exists so FullwaveSolver can be
*   added without changing the port solver.
*/

#pragma once

#include "femem/formulation/Formulation.hpp"

#include <stdexcept>
#include <string_view>

namespace femem::formulation
{

/*****************************************************************************/

/*! \class FullwaveCurlFormulation
*   \brief Driven curl-curl formulation. Not assembled in this version.
*/
class FullwaveCurlFormulation final : public Formulation
{
	public:

	using Parent = Formulation;

	void AssembleConstant() override
	{
		throw std::logic_error(
			"FullwaveCurlFormulation is a contract in this version");
	}

	void Assemble(model::Frequency) override
	{
		throw std::logic_error(
			"FullwaveCurlFormulation is a contract in this version");
	}

	bool DependsOnFrequency() const override
	{
		return true;
	}

	const OperatorCache &Cache() const override
	{
		return cache;
	}

	std::string_view Name() const override
	{
		return "fullwave";
	}

	OperatorLayout Layout() const override
	{
		return {};
	}

	const mfem::PetscParMatrix *MatrixA() const override
	{
		return nullptr;
	}

	const mfem::PetscParMatrix *MatrixB() const override
	{
		return nullptr;
	}

	private:

	OperatorCache cache; //!< empty until the driven assembly exists
};

/*****************************************************************************/

} // namespace femem::formulation
