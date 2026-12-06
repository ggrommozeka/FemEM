/*! \file Model.hpp
*   \brief Mesh plus the tables that give attributes a meaning.
*
*   Attribute integers stay MFEM attributes. The same integer may be a
*   volume material and a boundary condition; those are different tables.
*   An attribute that is missing from the table is a model error.
*/

#pragma once

#include "femem/model/Boundary.hpp"
#include "femem/model/Material.hpp"
#include "femem/model/Terminal.hpp"

#include "mfem.hpp"

#include <string>
#include <vector>

namespace femem::model
{

/*****************************************************************************/

/*! \enum ModeKind
*   \brief Physical class of one port mode.
*/
enum class ModeKind
{
	tem,
	quasi_tem,
	te,
	tm,
	hybrid
};

/*****************************************************************************/

/*! \struct Frequency
*   \brief One frequency sample, hertz.
*/
struct Frequency
{
	double hz = 0.0; //!< frequency in hertz
};

/*****************************************************************************/

/*! \struct Sweep
*   \brief Ordered frequency list.
*
*   The first version accepts one value, an explicit list, or a uniform
*   step. A logarithmic sweep is not part of this version.
*/
struct Sweep
{
	std::vector<Frequency> points; //!< samples in solve order
};

/*****************************************************************************/

/*! \brief Uniform frequency grid from start to stop inclusive.
*   \param start_hz first frequency
*   \param stop_hz last frequency
*   \param step_hz positive step
*   \return sweep
*/
inline Sweep UniformSweep(double start_hz, double stop_hz, double step_hz)
{
	Sweep sweep;
	for (double frequency = start_hz;
		frequency <= stop_hz + 1.0e-12;
		frequency += step_hz)
	{
		sweep.points.push_back(Frequency{frequency});
	}
	return sweep;
}

/*****************************************************************************/

/*! \class Model
*   \brief Read-only description of a mesh and its markup.
*
*   The solver does not take ownership of the mesh.
*/
class Model
{
	public:

	/*! \brief Destructor. */
	virtual ~Model() = default;

	/*! \brief Sequential mesh the tables refer to. */
	virtual const mfem::Mesh &Mesh() const = 0;

	/*! \brief Material of one volume attribute.
	*   \param attribute volume attribute, 1-based as in MFEM
	*   \exception std::invalid_argument if the attribute is not in the table
	*/
	virtual const MaterialLaw &Material(int attribute) const = 0;

	/*! \brief Kind of one boundary attribute.
	*   \param attribute boundary attribute
	*   \exception std::invalid_argument if the attribute is not in the table
	*/
	virtual BoundaryKind Boundary(int attribute) const = 0;

	/*! \brief Name stored for a boundary attribute. */
	virtual std::string BoundaryName(int attribute) const = 0;

	/*! \brief Conductors, possibly empty. */
	virtual const std::vector<Conductor> &Conductors() const = 0;

	/*! \brief Terminals, possibly empty. */
	virtual const std::vector<Terminal> &Terminals() const = 0;

	/*! \brief Voltage paths that are not terminals. */
	virtual const std::vector<IntegrationPath> &Paths() const = 0;

	/*! \brief Port faces of a three-dimensional model. */
	virtual const std::vector<PortFace> &Ports() const = 0;

	/*! \brief Check the tables against the mesh.
	*   \exception std::invalid_argument when the markup is inconsistent
	*/
	virtual void Validate() const
	{
	}
};

/*****************************************************************************/

} // namespace femem::model
