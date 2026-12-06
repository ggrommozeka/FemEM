/*! \file AttributeModel.cpp
*   \brief Validation of an attribute-table model.
*/

#include "femem/model/impl/AttributeModel.hpp"

#include <set>
#include <stdexcept>

namespace femem::model
{

/*****************************************************************************/

AttributeModel::AttributeModel(const mfem::Mesh &mesh_)
:
mesh(&mesh_)
{
}

/*****************************************************************************/

void AttributeModel::SetMaterial
(
	int attribute,
	std::string name,
	double epsilon_r,
	double mu_r,
	double tan_delta
)
{
	materials[attribute] = std::make_unique<PiecewiseMaterial>
	(
		attribute, std::move(name), epsilon_r, mu_r, tan_delta
	);
}

/*****************************************************************************/

void AttributeModel::SetBoundary
(
	int attribute,
	std::string name,
	BoundaryKind kind
)
{
	if (attribute <= 0 || name.empty())
	{
		throw std::invalid_argument("boundary attribute or name is invalid");
	}
	boundaries[attribute] = kind;
	boundary_names[attribute] = std::move(name);
}

/*****************************************************************************/

void AttributeModel::AddConductor(Conductor conductor)
{
	conductors.push_back(std::move(conductor));
}

/*****************************************************************************/

void AttributeModel::AddTerminal(Terminal terminal)
{
	terminals.push_back(std::move(terminal));
}

/*****************************************************************************/

void AttributeModel::AddPath(IntegrationPath path)
{
	paths.push_back(std::move(path));
}

/*****************************************************************************/

void AttributeModel::AddPort(PortFace port)
{
	ports.push_back(std::move(port));
}

/*****************************************************************************/

void AttributeModel::Validate() const
{
	if (mesh == nullptr)
	{
		throw std::invalid_argument("model has no mesh");
	}

	if (mesh->GetNE() == 0)
	{
		throw std::invalid_argument("model mesh has no elements");
	}

	for (int element = 0; element < mesh->GetNE(); ++element)
	{
		const int attribute = mesh->GetAttribute(element);
		if (attribute <= 0 || materials.find(attribute) == materials.end())
		{
			throw std::invalid_argument(
				"volume attribute has no material (attribute "
				+ std::to_string(attribute) + ")");
		}
	}

	for (int element = 0; element < mesh->GetNBE(); ++element)
	{
		const int attribute = mesh->GetBdrAttribute(element);
		if (attribute <= 0 || boundaries.find(attribute) == boundaries.end())
		{
			throw std::invalid_argument(
				"boundary attribute has no kind (attribute "
				+ std::to_string(attribute) + ")");
		}
	}

	auto names = std::set<std::string>{};
	auto claim = [&names](const std::string &name)
	{
		if (name.empty() || !names.insert(name).second)
		{
			throw std::invalid_argument("model names must be unique and non-empty");
		}
	};

	for (const auto &entry : materials)
	{
		claim(std::string(entry.second->Name()));
	}
	for (const auto &entry : boundary_names)
	{
		claim(entry.second);
	}

	auto conductor_names = std::set<std::string>{};
	for (const auto &conductor : conductors)
	{
		claim(conductor.name);
		conductor_names.insert(conductor.name);
		if (conductor.boundary_attributes.empty())
		{
			throw std::invalid_argument(
				"conductor " + conductor.name + " has no boundary");
		}
		for (int attribute : conductor.boundary_attributes)
		{
			const auto found = boundaries.find(attribute);
			if (found == boundaries.end() || found->second != BoundaryKind::pec)
			{
				throw std::invalid_argument(
					"conductor boundary is missing or is not PEC");
			}
		}
	}

	for (const auto &conductor : conductors)
	{
		if (!conductor.reference.empty() &&
			conductor_names.find(conductor.reference) == conductor_names.end())
		{
			throw std::invalid_argument(
				"conductor reference is unknown: " + conductor.reference);
		}
	}

	for (const auto &terminal : terminals)
	{
		claim(terminal.name);
		if (conductor_names.find(terminal.conductor) == conductor_names.end())
		{
			throw std::invalid_argument(
				"terminal conductor is unknown: " + terminal.conductor);
		}
	}

	for (const auto &path : paths)
	{
		claim(path.name);
		if (path.path.points.size() < 2)
		{
			throw std::invalid_argument("integration path needs two points");
		}
	}

	for (const auto &port : ports)
	{
		claim(port.name);
		const auto found = boundaries.find(port.boundary_attribute);
		if (found == boundaries.end() || found->second != BoundaryKind::port)
		{
			throw std::invalid_argument(
				"port face attribute is not marked as a port");
		}
	}
}

/*****************************************************************************/

const mfem::Mesh &AttributeModel::Mesh() const
{
	return *mesh;
}

/*****************************************************************************/

const MaterialLaw &AttributeModel::Material(int attribute) const
{
	const auto found = materials.find(attribute);
	if (found == materials.end())
	{
		throw std::invalid_argument(
			"unknown material attribute " + std::to_string(attribute));
	}
	return *found->second;
}

/*****************************************************************************/

BoundaryKind AttributeModel::Boundary(int attribute) const
{
	const auto found = boundaries.find(attribute);
	if (found == boundaries.end())
	{
		throw std::invalid_argument(
			"unknown boundary attribute " + std::to_string(attribute));
	}
	return found->second;
}

/*****************************************************************************/

std::string AttributeModel::BoundaryName(int attribute) const
{
	const auto found = boundary_names.find(attribute);
	if (found == boundary_names.end())
	{
		throw std::invalid_argument(
			"unknown boundary attribute " + std::to_string(attribute));
	}
	return found->second;
}

/*****************************************************************************/

const std::vector<Conductor> &AttributeModel::Conductors() const
{
	return conductors;
}

/*****************************************************************************/

const std::vector<Terminal> &AttributeModel::Terminals() const
{
	return terminals;
}

/*****************************************************************************/

const std::vector<IntegrationPath> &AttributeModel::Paths() const
{
	return paths;
}

/*****************************************************************************/

const std::vector<PortFace> &AttributeModel::Ports() const
{
	return ports;
}

/*****************************************************************************/

} // namespace femem::model
