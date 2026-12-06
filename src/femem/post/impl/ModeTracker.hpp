/*! \file ModeTracker.hpp
*   \brief Keep mode indices stable from one frequency to the next.
*
*   The first frequency is sorted by decreasing beta, with below-cutoff
*   modes after that by increasing alpha. Later frequencies are matched
*   by the normalized overlap of Et. A degenerate cluster is orthogonalized
*   by the complex power inner product.
*/

#pragma once

#include "femem/post/PostProcessor.hpp"

#include <complex>
#include <vector>

namespace femem::post
{

/*****************************************************************************/

/*! \class ModeTracker
*   \brief Matches modes to the previous frequency.
*
*   Apply is const in the post-processor contract, so the previous spectrum
*   is mutable state updated by SetPrevious after each solve. The overlap
*   itself does not change the caller's previous spectrum.
*/
class ModeTracker final : public PostProcessor
{
	public:

	using Parent = PostProcessor;

	void Apply(result::PortSpectrum &spectrum) const override;

	/*! \brief Remember a spectrum for the next frequency.
	*   \param previous spectrum that was just accepted
	*/
	void SetPrevious(const result::PortSpectrum &previous);

	private:

	struct Snapshot
	{
		int index = -1;
		std::complex<double> gamma;
		result::ComplexField electric_t;
		result::ComplexField magnetic_t;
	};

	std::vector<Snapshot> previous; //!< copies of the last accepted modes
};

/*****************************************************************************/

} // namespace femem::post
