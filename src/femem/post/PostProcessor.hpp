/*! \file PostProcessor.hpp
*   \brief One step that updates a port spectrum in place.
*
*   The order is fixed by the caller: fields, filter, tracker,
*   normalization, impedance, export. Normalization before the magnetic
*   field, or impedance before normalization, changes the scale.
*/

#pragma once

#include "femem/result/PortMode.hpp"

namespace femem::post
{

/*****************************************************************************/

/*! \class PostProcessor
*   \brief Mutates a PortSpectrum.
*/
class PostProcessor
{
	public:

	/*! \brief Destructor. */
	virtual ~PostProcessor() = default;

	/*! \brief Update the spectrum.
	*   \param spectrum spectrum being built
	*/
	virtual void Apply(result::PortSpectrum &spectrum) const = 0;
};

/*****************************************************************************/

} // namespace femem::post
