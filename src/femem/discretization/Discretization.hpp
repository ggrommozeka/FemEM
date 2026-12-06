/*! \file Discretization.hpp
*   \brief Nedelec and H1 spaces on a parallel mesh.
*
*   The port cross-section uses Nedelec of dimension 2 for Et and H1 of
*   the same order for Ez. The cutoff formulation of a hollow guide does
*   not build H1. A three-dimensional driven problem uses Nedelec only.
*   This object does not own the parallel mesh.
*/

#pragma once

#include "mfem.hpp"

#include <memory>

namespace femem::discretization
{

/*****************************************************************************/

/*! \enum SpaceKind
*   \brief Which spaces a formulation needs.
*/
enum class SpaceKind
{
	nedelec,
	h1,
	product_nedelec_h1
};

/*****************************************************************************/

/*! \class Discretization
*   \brief Finite-element spaces for one mesh and one order.
*/
class Discretization
{
	public:

	/*! \brief Constructor.
	*   \param mesh parallel mesh, not owned
	*   \param order polynomial order, at least 1
	*   \param kind which spaces to build
	*/
	Discretization(mfem::ParMesh &mesh, int order, SpaceKind kind);

	/*! \brief Parallel mesh. */
	mfem::ParMesh &Mesh();

	/*! \brief Nedelec space. Empty when the kind is h1 only. */
	mfem::ParFiniteElementSpace &Nedelec();

	/*! \brief H1 space. Empty when the kind is nedelec only. */
	mfem::ParFiniteElementSpace &H1();

	/*! \brief True when the Nedelec space exists. */
	bool HasNedelec() const;

	/*! \brief True when the H1 space exists. */
	bool HasH1() const;

	/*! \brief Polynomial order. */
	int Order() const;

	/*! \brief Which spaces were built. */
	SpaceKind Kind() const;

	private:

	mfem::ParMesh *mesh; //!< not owned
	int order; //!< polynomial order
	SpaceKind kind; //!< which spaces exist
	std::unique_ptr<mfem::ND_FECollection> nd_collection;
	std::unique_ptr<mfem::H1_FECollection> h1_collection;
	std::unique_ptr<mfem::ParFiniteElementSpace> nd_space;
	std::unique_ptr<mfem::ParFiniteElementSpace> h1_space;
};

/*****************************************************************************/

} // namespace femem::discretization
