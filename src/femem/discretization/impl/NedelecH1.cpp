/*! \file NedelecH1.cpp
*   \brief Build Nedelec and H1 spaces on a parallel mesh.
*/

#include "femem/discretization/Discretization.hpp"

#include <stdexcept>

namespace femem::discretization
{

/*****************************************************************************/

Discretization::Discretization
(
	mfem::ParMesh &mesh_,
	int order_,
	SpaceKind kind_
)
:
mesh(&mesh_),
order(order_),
kind(kind_)
{
	if (order < 1)
	{
		throw std::invalid_argument("element order must be at least 1");
	}

	const int dimension = mesh->Dimension();
	if (kind == SpaceKind::nedelec || kind == SpaceKind::product_nedelec_h1)
	{
		nd_collection = std::make_unique<mfem::ND_FECollection>(order, dimension);
		nd_space = std::make_unique<mfem::ParFiniteElementSpace>(
			mesh, nd_collection.get());
	}
	if (kind == SpaceKind::h1 || kind == SpaceKind::product_nedelec_h1)
	{
		h1_collection = std::make_unique<mfem::H1_FECollection>(order, dimension);
		h1_space = std::make_unique<mfem::ParFiniteElementSpace>(
			mesh, h1_collection.get());
	}
}

/*****************************************************************************/

mfem::ParMesh &Discretization::Mesh()
{
	return *mesh;
}

/*****************************************************************************/

mfem::ParFiniteElementSpace &Discretization::Nedelec()
{
	if (!nd_space)
	{
		throw std::logic_error("this discretization has no Nedelec space");
	}
	return *nd_space;
}

/*****************************************************************************/

mfem::ParFiniteElementSpace &Discretization::H1()
{
	if (!h1_space)
	{
		throw std::logic_error("this discretization has no H1 space");
	}
	return *h1_space;
}

/*****************************************************************************/

bool Discretization::HasNedelec() const
{
	return static_cast<bool>(nd_space);
}

/*****************************************************************************/

bool Discretization::HasH1() const
{
	return static_cast<bool>(h1_space);
}

/*****************************************************************************/

int Discretization::Order() const
{
	return order;
}

/*****************************************************************************/

SpaceKind Discretization::Kind() const
{
	return kind;
}

/*****************************************************************************/

} // namespace femem::discretization
