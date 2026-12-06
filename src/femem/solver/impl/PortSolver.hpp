/*! \file PortSolver.hpp
*   \brief Port cross-section solver: formulation, SLEPc, post-processors.
*
*   Solve(Sweep) walks the frequencies in order and hands the previous
*   spectrum to ModeTracker. A cutoff formulation is factored once; later
*   frequencies only rebuild gamma. The mixed formulation recombines the
*   cached blocks at every frequency.
*/

#pragma once

#include "femem/discretization/Discretization.hpp"
#include "femem/formulation/Formulation.hpp"
#include "femem/model/Model.hpp"
#include "femem/post/PostProcessor.hpp"
#include "femem/solver/Solver.hpp"
#include "femem/solver/impl/SlepcShiftInvert.hpp"

#include <memory>
#include <vector>

namespace femem::solver
{

/*****************************************************************************/

/*! \brief Default post-processor chain, in the required order.
*   \param model markup, not owned by the returned objects
*   \param space spaces, not owned
*   \param normalization power for a propagating mode, with L2 below cutoff
*   \return field recovery, filter, tracker, normalization, impedance, export
*/
std::vector<std::unique_ptr<post::PostProcessor>> DefaultPortPostprocessors
(
	const model::Model &model,
	discretization::Discretization &space,
	result::NormalizationKind normalization
);

/*****************************************************************************/

/*! \class PortSolver
*   \brief Full port analysis at one frequency or along a sweep.
*/
class PortSolver final : public Solver
{
	public:

	using Parent = Solver;

	/*! \brief Constructor. The model and the space are not owned.
	*   \param model markup
	*   \param space finite-element spaces
	*   \param form cutoff or mixed formulation
	*   \param eigen shift-invert strategy
	*   \param post processors in application order
	*   \param request how many modes and which target
	*/
	PortSolver
	(
		const model::Model &model,
		discretization::Discretization &space,
		std::unique_ptr<formulation::Formulation> form,
		std::unique_ptr<SlepcShiftInvert> eigen,
		std::vector<std::unique_ptr<post::PostProcessor>> post,
		EigenRequest request = {}
	);

	void Solve(model::Frequency frequency) override;

	/*! \brief Solve each frequency in order.
	*   \param sweep ordered samples
	*/
	void Solve(const model::Sweep &sweep);

	const result::Result &Result() const override;

	/*! \brief Port spectrum of the last frequency.
	*   \exception std::logic_error when Solve has not been called
	*/
	const result::PortSpectrum &Spectrum() const;

	/*! \brief Replace the eigen request before the next solve. */
	void SetRequest(const EigenRequest &request);

	private:

	result::PortSpectrum BuildSpectrum
	(
		model::Frequency frequency,
		const std::vector<EigenPair> &pairs
	) const;

	const model::Model *model; //!< not owned
	discretization::Discretization *space; //!< not owned
	std::unique_ptr<formulation::Formulation> form;
	std::unique_ptr<SlepcShiftInvert> eigen;
	std::vector<std::unique_ptr<post::PostProcessor>> post;
	EigenRequest request;
	std::vector<EigenPair> cached_pairs; //!< reused when the operator is frozen
	bool have_pairs = false; //!< cached_pairs is valid
	bool validated = false; //!< model.Validate has succeeded
	result::Result result; //!< last spectrum
};

/*****************************************************************************/

} // namespace femem::solver
