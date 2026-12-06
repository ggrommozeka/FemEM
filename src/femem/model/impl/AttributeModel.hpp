/*! \file AttributeModel.hpp
*   \brief In-memory model built by tests and, later, by a file reader.
*
*   No schema file is parsed. Callers fill the tables in code.
*/

#pragma once

#include "femem/model/Model.hpp"
#include "femem/model/impl/PiecewiseMaterial.hpp"

#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace femem::model
{

/*****************************************************************************/

/*! \class AttributeModel
*   \brief Model whose meaning lives in attribute tables.
*/
class AttributeModel final : public Model
{
	public:

	using Parent = Model;

	/*! \brief Constructor. The mesh is not owned and must outlive the model.
	*   \param mesh sequential mesh
	*/
	explicit AttributeModel(const mfem::Mesh &mesh);

	/*! \brief Register one piecewise material.
	*   \param attribute volume attribute
	*   \param name unique name
	*   \param epsilon_r relative permittivity
	*   \param mu_r relative permeability
	*   \param tan_delta loss tangent
	*/
	void SetMaterial
	(
		int attribute,
		std::string name,
		double epsilon_r,
		double mu_r = 1.0,
		double tan_delta = 0.0
	);

	/*! \brief Register one boundary attribute.
	*   \param attribute boundary attribute
	*   \param name unique name
	*   \param kind boundary kind
	*/
	void SetBoundary
	(
		int attribute,
		std::string name,
		BoundaryKind kind
	);

	/*! \brief Append a conductor. Names must be unique. */
	void AddConductor(Conductor conductor);

	/*! \brief Append a terminal. */
	void AddTerminal(Terminal terminal);

	/*! \brief Append a voltage path. */
	void AddPath(IntegrationPath path);

	/*! \brief Append a port face. */
	void AddPort(PortFace port);

	/*! \brief Check that every mesh attribute is tabulated and names link.
	*   \exception std::invalid_argument when the model is inconsistent
	*/
	void Validate() const override;

	const mfem::Mesh &Mesh() const override;

	const MaterialLaw &Material(int attribute) const override;

	BoundaryKind Boundary(int attribute) const override;

	std::string BoundaryName(int attribute) const override;

	const std::vector<Conductor> &Conductors() const override;

	const std::vector<Terminal> &Terminals() const override;

	const std::vector<IntegrationPath> &Paths() const override;

	const std::vector<PortFace> &Ports() const override;

	private:

	const mfem::Mesh *mesh; //!< not owned
	std::map<int, std::unique_ptr<PiecewiseMaterial>> materials;
	std::map<int, BoundaryKind> boundaries;
	std::map<int, std::string> boundary_names;
	std::vector<Conductor> conductors;
	std::vector<Terminal> terminals;
	std::vector<IntegrationPath> paths;
	std::vector<PortFace> ports;
};

/*****************************************************************************/

} // namespace femem::model
