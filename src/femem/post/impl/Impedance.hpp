/*! \file Impedance.hpp
*   \brief Zpi, Zpv and Zvi for the paths the model actually has.
*
*   Zpi = 2 P / |I|^2, Zpv = (1/2) |V|^2 / conj(P), Zvi = V / I.
*   The scalar values use the first terminal and the first voltage path.
*   Per-terminal voltage and current are always stored.
*/

#pragma once

#include "femem/model/Model.hpp"
#include "femem/post/PostProcessor.hpp"

namespace femem::post
{

/*****************************************************************************/

/*! \class Impedance
*   \brief Characteristic impedances of one spectrum.
*/
class Impedance final : public PostProcessor
{
	public:

	using Parent = PostProcessor;

	/*! \brief Constructor.
	*   \param model terminals and paths, not owned
	*/
	explicit Impedance(const model::Model &model);

	void Apply(result::PortSpectrum &spectrum) const override;

	private:

	const model::Model *model; //!< not owned
};

/*****************************************************************************/

} // namespace femem::post
