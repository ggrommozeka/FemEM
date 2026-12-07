/*! \file TerminalPaths.hpp
*   \brief Port-local terminal paths: primitives and conductor loops.
*/

#pragma once

#include "femem/model/Model.hpp"

#include "mfem.hpp"

#include <array>
#include <string>
#include <vector>

namespace femem::project
{

/*****************************************************************************/

/*! \enum PathKind
*   \brief How a voltage path or a current loop is described.
*/
enum class PathKind
{
	none,
	segment, //!< straight line from one point to another
	rectangle, //!< closed rectangle
	circle, //!< closed circle
	polyline, //!< explicit vertices
	around, //!< offset loop around a conductor
	between //!< segment between two conductors
};

/*****************************************************************************/

/*! \struct PathSpec
*   \brief One path in the port-local frame, already scaled to metres.
*
*   Coordinates are (u, v) in the port frame. The frame maps them onto
*   every port face the terminal applies to.
*/
struct PathSpec
{
	PathKind kind = PathKind::none;
	std::array<double, 2> from{}; //!< segment start, or rectangle min
	std::array<double, 2> to{}; //!< segment end, or rectangle max
	std::array<double, 2> center{}; //!< circle centre
	double radius = 0.0; //!< circle radius, metres
	double offset = -1.0; //!< around-loop offset; negative selects the default
	int segments = 0; //!< circle samples; 0 selects the default
	std::string from_conductor; //!< between / around
	std::string to_conductor; //!< between
	std::vector<std::array<double, 2>> polyline; //!< explicit vertices
};

/*****************************************************************************/

/*! \struct TerminalSpec
*   \brief A terminal described once, then stamped on every port.
*/
struct TerminalSpec
{
	std::string name;
	std::string conductor; //!< signal conductor
	PathSpec voltage;
	PathSpec current;
};

/*****************************************************************************/

/*! \struct NamedPathSpec
*   \brief A free integration path, also port-local.
*/
struct NamedPathSpec
{
	std::string name;
	PathSpec path;
};

/*****************************************************************************/

/*! \struct PortFrame
*   \brief Orthonormal frame of one port face.
*
*   A point (u, v) is origin + u axis_u + v axis_v. When the face is
*   perpendicular to a global axis the local coordinates are the other
*   two global coordinates, so a waveguide port keeps global x and y.
*/
struct PortFrame
{
	std::array<double, 3> origin{};
	std::array<double, 3> axis_u{{1.0, 0.0, 0.0}};
	std::array<double, 3> axis_v{{0.0, 1.0, 0.0}};

	std::array<double, 3> ToGlobal(double u, double v) const;
};

/*****************************************************************************/

/*! \brief Frame of a planar port. Uses a per-port override when one was given.
*   \param port port face mesh
*   \param override optional frame; a null axis length means "derive"
*   \return the frame
*/
PortFrame FrameOf
(
	const mfem::ParMesh &port,
	const PortFrame *override_frame
);

/*****************************************************************************/

/*! \brief Turn every terminal and free path into mesh polylines on this face.
*   \param terminals port-local terminal descriptions
*   \param paths port-local free paths
*   \param markup volume markup, used for conductor attributes
*   \param port port face
*   \param frame frame of that face
*   \param resolved_terminals filled terminal records
*   \param resolved_paths filled integration paths
*/
void RealizeTerminals
(
	const std::vector<TerminalSpec> &terminals,
	const std::vector<NamedPathSpec> &paths,
	const model::Model &markup,
	const mfem::ParMesh &port,
	const PortFrame &frame,
	std::vector<model::Terminal> &resolved_terminals,
	std::vector<model::IntegrationPath> &resolved_paths
);

/*****************************************************************************/

} // namespace femem::project
