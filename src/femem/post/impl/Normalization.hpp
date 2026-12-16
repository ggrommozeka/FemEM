/*! \file Normalization.hpp
*   \brief Fix the phase, then scale to unit power or unit L2.
*
*   Phase uses the first voltage path when one exists, otherwise the
*   dominant polynomial moment of Et (constant, x, y). Propagating modes
*   requested as unit power are scaled so Re(P) = 1. Below-cutoff modes,
*   and an explicit field_l2 request, use integral |Et|^2 = 1.
*/

#pragma once

#include "femem/model/Model.hpp"
#include "femem/post/PostProcessor.hpp"
#include "femem/result/PortMode.hpp"

namespace femem::post
{

/*****************************************************************************/

/*! \class Normalization
*   \brief Phase and scale of every mode.
*/
class Normalization final : public PostProcessor
{
	public:

	using Parent = PostProcessor;

	/*! \brief Constructor.
	*   \param model paths used for the phase reference, not owned
	*   \param kind requested scale; power falls back to L2 below cutoff
	*/
	Normalization
	(
		const model::Model &model,
		result::NormalizationKind kind
	);

	void Apply(result::PortSpectrum &spectrum) const override;

	private:

	const model::Model *model; //!< not owned
	result::NormalizationKind kind; //!< requested scale
};

/*****************************************************************************/

} // namespace femem::post
