/*! \file Exporter.hpp
*   \brief Optional CSV dump of a port spectrum.
*
*   An empty path does nothing, so the processor can sit on the default
*   chain without writing. The columns are the quantities the propagation
*   plot already consumes, plus the impedances that were computed.
*/

#pragma once

#include "femem/post/PostProcessor.hpp"

#include <string>

namespace femem::post
{

/*****************************************************************************/

/*! \class Exporter
*   \brief Writes one spectrum when a path was configured.
*/
class Exporter final : public PostProcessor
{
	public:

	using Parent = PostProcessor;

	/*! \brief Constructor.
	*   \param path output file, empty to skip
	*/
	explicit Exporter(std::string path = {});

	void Apply(result::PortSpectrum &spectrum) const override;

	private:

	std::string path; //!< destination, empty when export is off
};

/*****************************************************************************/

} // namespace femem::post
