/*! \file Terminal.hpp
*   \brief Conductors, voltage paths, current loops and port faces.
*/

#pragma once

#include <array>
#include <string>
#include <vector>

namespace femem::model
{

/*****************************************************************************/

/*! \struct Conductor
*   \brief Equipotential PEC contour: one or more boundary attributes.
*/
struct Conductor
{
	std::string name; //!< unique conductor name
	std::vector<int> boundary_attributes; //!< PEC attributes of this conductor
	std::string reference; //!< name of the return conductor, may be empty
};

/*****************************************************************************/

/*! \struct Polyline
*   \brief Polyline in the mesh coordinates, metres.
*/
struct Polyline
{
	std::vector<std::array<double, 3>> points; //!< vertices, at least two
};

/*****************************************************************************/

/*! \struct Terminal
*   \brief Signal conductor with an optional voltage path and current loop.
*
*   The current loop of a zero-thickness slit is offset into the dielectric.
*   The solver checks that the loop does not lie on the slit.
*/
struct Terminal
{
	std::string name; //!< unique terminal name
	std::string conductor; //!< signal conductor
	Polyline voltage_path; //!< empty when voltage is not requested
	Polyline current_loop; //!< empty when current is not requested
};

/*****************************************************************************/

/*! \struct IntegrationPath
*   \brief Named voltage path that is not tied to a signal conductor.
*
*   The TE10 path down the guide centre is this object. Zpv is reported
*   only when at least one such path, or a terminal voltage path, exists.
*/
struct IntegrationPath
{
	std::string name; //!< unique path name
	Polyline path; //!< integration polyline
};

/*****************************************************************************/

/*! \struct PortFace
*   \brief A three-dimensional boundary that carries a port spectrum.
*
*   The port cross-section solver does not use this record. FullwaveSolver
*   will. length_to_reference_m is zero when the reference plane is the
*   mesh face.
*/
struct PortFace
{
	std::string name; //!< unique port name
	int boundary_attribute = 0; //!< boundary attribute of the face
	double length_to_reference_m = 0.0; //!< de-embedding distance, metres
	std::vector<std::string> excited_modes; //!< mode names to drive
};

/*****************************************************************************/

} // namespace femem::model
