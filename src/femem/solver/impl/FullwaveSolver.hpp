/*! \file FullwaveSolver.hpp
*   \brief Contract of the driven solver. Solve is not implemented.
*
*   The class is final and accepts port spectra so the call shape is
*   fixed. A volume solution, a modal source and de-embedding belong to
*   a later stage. The existing three-dimensional tests stay on their
*   current path until that stage replaces them.
*/

#pragma once

#include "femem/discretization/Discretization.hpp"
#include "femem/formulation/impl/FullwaveCurlFormulation.hpp"
#include "femem/model/Model.hpp"
#include "femem/result/PortMode.hpp"
#include "femem/solver/Solver.hpp"
#include "femem/solver/impl/MumpsComplex.hpp"

#include <memory>
#include <stdexcept>
#include <vector>

namespace femem::solver
{

/*****************************************************************************/

/*! \class FullwaveSolver
*   \brief Three-dimensional driven solver. Contract only, in this version.
*/
class FullwaveSolver final : public Solver
{
	public:

	using Parent = Solver;

	/*! \brief Constructor. Nothing is assembled.
	*   \param model three-dimensional markup, not owned
	*   \param space volume Nedelec space, not owned
	*   \param form curl-curl formulation
	*   \param linear MUMPS strategy
	*   \param ports one spectrum per port face, at the solve frequency
	*/
	FullwaveSolver
	(
		const model::Model &model,
		discretization::Discretization &space,
		std::unique_ptr<formulation::FullwaveCurlFormulation> form,
		std::unique_ptr<MumpsComplex> linear,
		const std::vector<result::PortSpectrum> &ports
	)
	:
	model(&model),
	space(&space),
	form(std::move(form)),
	linear(std::move(linear)),
	ports(&ports)
	{
	}

	void Solve(model::Frequency) override
	{
		throw std::logic_error(
			"FullwaveSolver is not implemented in this version");
	}

	const result::Result &Result() const override
	{
		return result;
	}

	private:

	const model::Model *model; //!< not owned
	discretization::Discretization *space; //!< not owned
	std::unique_ptr<formulation::FullwaveCurlFormulation> form;
	std::unique_ptr<MumpsComplex> linear;
	const std::vector<result::PortSpectrum> *ports; //!< not owned
	result::Result result; //!< empty until Solve exists
};

/*****************************************************************************/

} // namespace femem::solver
