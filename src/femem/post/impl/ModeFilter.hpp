/*! \file ModeFilter.hpp
*   \brief Drop the curl kernel, duplicates and unconverged pairs.
*
*   A below-cutoff mode is kept and marked not propagating. A TEM mode
*   with kc = 0 is kept when the cross-section has two conductors and a
*   nonzero voltage or current; otherwise a near-zero eigenvalue is the
*   gradient kernel.
*/

#pragma once

#include "femem/model/Model.hpp"
#include "femem/post/PostProcessor.hpp"

namespace femem::post
{

/*****************************************************************************/

/*! \struct ModeFilterOptions
*   \brief Thresholds of the port mode filter.
*/
struct ModeFilterOptions
{
	double residual = 1.0e-8; //!< drop a pair above this relative residual
	double zero_relative = 1.0e-4; //!< |lambda| below this times k0^2 is "zero"
	double alpha_switch = 0.1; //!< propagating when alpha is below this fraction
	double duplicate = 1.0e-6; //!< overlap above 1 - duplicate is the same mode
	double longitudinal = 1.0e-2; //!< Ez energy fraction treated as "small"
};

/*****************************************************************************/

/*! \class ModeFilter
*   \brief Classifies and thins a raw spectrum.
*/
class ModeFilter final : public PostProcessor
{
	public:

	using Parent = PostProcessor;

	/*! \brief Constructor.
	*   \param model markup used for the TEM exception, not owned
	*   \param options thresholds
	*/
	explicit ModeFilter
	(
		const model::Model &model,
		ModeFilterOptions options = {}
	);

	void Apply(result::PortSpectrum &spectrum) const override;

	private:

	const model::Model *model; //!< not owned
	ModeFilterOptions options; //!< thresholds
};

/*****************************************************************************/

} // namespace femem::post
