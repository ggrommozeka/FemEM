/*! \file FieldRecovery.hpp
*   \brief Physical Et, Ez and Ht from a raw eigenpair.
*
*   The mixed eigenvector stores (et, ez) with Ez_physical = gamma ez and
*   Et_physical = et. Dividing Et by gamma is the legacy scale and is off
*   by default. Ht comes from Faraday,
*   j omega mu Ht = z-hat x grad Ez + gamma z-hat x Et,
*   with one mass matrix per spectrum.
*/

#pragma once

#include "femem/discretization/Discretization.hpp"
#include "femem/model/Model.hpp"
#include "femem/post/PostProcessor.hpp"

namespace femem::post
{

/*****************************************************************************/

/*! \class FieldRecovery
*   \brief Turns raw coefficients into physical E and H.
*/
class FieldRecovery final : public PostProcessor
{
	public:

	using Parent = PostProcessor;

	/*! \brief Constructor.
	*   \param model material tables, not owned
	*   \param space spaces the fields live in, not owned
	*   \param legacy_scale divide Et by gamma instead of scaling Ez
	*/
	FieldRecovery
	(
		const model::Model &model,
		discretization::Discretization &space,
		bool legacy_scale = false
	);

	void Apply(result::PortSpectrum &spectrum) const override;

	private:

	const model::Model *model; //!< not owned
	discretization::Discretization *space; //!< not owned
	bool legacy_scale; //!< repeat the historical Et / gamma scale
};

/*****************************************************************************/

} // namespace femem::post
