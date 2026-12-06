/*! \file Boundary.hpp
*   \brief Boundary condition kind attached to a mesh attribute.
*/

#pragma once

namespace femem::model
{

/*****************************************************************************/

/*! \enum BoundaryKind
*   \brief Meaning of one boundary attribute in the E formulation.
*/
enum class BoundaryKind
{
	pec,
	pmc,
	port,
	impedance,
	open_boundary
};

/*****************************************************************************/

} // namespace femem::model
