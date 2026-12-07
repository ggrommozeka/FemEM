/*! \file FullwaveSolver.hpp
*   \brief Driven 3D solver fed by PortSpectrum.
*
*   Every port face gets the outgoing mass +gamma of its excited mode.
*   The incident mode of one port enters only the right-hand side,
*   2 gamma integral v · Einc. PEC walls are essential. The volume
*   matrix does not depend on which port is driven, so one MUMPS
*   factorization serves every column.
*/

#pragma once

#include "femem/discretization/Discretization.hpp"
#include "femem/model/Model.hpp"
#include "femem/result/PortMode.hpp"
#include "femem/solver/Solver.hpp"
#include "femem/solver/impl/MumpsComplex.hpp"

#include "mfem.hpp"

#include <memory>
#include <string>
#include <vector>

namespace femem::solver
{

/*****************************************************************************/

/*! \struct PortCoupling
*   \brief One port face, its submesh, and the mode that drives or terminates it.
*
*   The submesh and the port space are not owned. They must outlive the solve.
*/
struct PortCoupling
{
	std::string name; //!< port name
	int boundary_attribute = 0; //!< volume boundary attribute
	mfem::ParSubMesh *submesh = nullptr; //!< face submesh
	mfem::ParFiniteElementSpace *port_space = nullptr; //!< trace Nedelec space
	const result::PortMode *mode = nullptr; //!< excited or observed mode
};

/*****************************************************************************/

/*! \class FullwaveSolver
*   \brief Modal excitation of a 3D model from port spectra.
*/
class FullwaveSolver final : public Solver
{
	public:

	using Parent = Solver;

	/*! \brief Constructor.
	*   \param model volume markup, not owned
	*   \param space volume Nedelec space, not owned
	*   \param couplings one entry per port, not owned
	*   \param linear MUMPS strategy, not owned
	*/
	FullwaveSolver
	(
		const model::Model &model,
		discretization::Discretization &space,
		const std::vector<PortCoupling> &couplings,
		MumpsComplex &linear
	);

	/*! \brief Assemble at this frequency and fill the two-port scattering matrix.
	*   \param frequency operating frequency
	*/
	void Solve(model::Frequency frequency) override;

	const result::Result &Result() const override;

	private:

	const model::Model *model; //!< not owned
	discretization::Discretization *space; //!< not owned
	const std::vector<PortCoupling> *couplings; //!< not owned
	MumpsComplex *linear; //!< not owned
	result::Result result; //!< spectrum unused; scattering is filled
};

/*****************************************************************************/

} // namespace femem::solver
