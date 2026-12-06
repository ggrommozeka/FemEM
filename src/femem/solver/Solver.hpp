/*! \file Solver.hpp
*   \brief Shared solver: a formulation, a strategy and a result.
*
*   PortSolver and FullwaveSolver are the two implementations. The driven
*   solver is only a contract in this version.
*/

#pragma once

#include "femem/model/Model.hpp"
#include "femem/result/PortMode.hpp"

namespace femem::solver
{

/*****************************************************************************/

/*! \class Solver
*   \brief One frequency in, one result out.
*/
class Solver
{
	public:

	/*! \brief Destructor. */
	virtual ~Solver() = default;

	/*! \brief Solve at one frequency.
	*   \param frequency frequency sample
	*/
	virtual void Solve(model::Frequency frequency) = 0;

	/*! \brief Result of the last solve. */
	virtual const result::Result &Result() const = 0;
};

/*****************************************************************************/

} // namespace femem::solver
