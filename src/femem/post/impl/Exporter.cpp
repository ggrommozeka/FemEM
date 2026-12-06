/*! \file Exporter.cpp
*   \brief Append one spectrum to a CSV file.
*/

#include "femem/post/impl/Exporter.hpp"

#include <fstream>
#include <iomanip>
#include <stdexcept>

namespace femem::post
{

/*****************************************************************************/

Exporter::Exporter(std::string path_)
:
path(std::move(path_))
{
}

/*****************************************************************************/

void Exporter::Apply(result::PortSpectrum &spectrum) const
{
	if (path.empty())
	{
		return;
	}
	int rank = 0;
	MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	if (rank != 0)
	{
		return;
	}

	auto file = std::ofstream(path, std::ios::app);
	if (!file)
	{
		throw std::runtime_error("cannot open the spectrum export " + path);
	}
	file << std::setprecision(16);
	for (const auto &mode : spectrum.modes)
	{
		file << spectrum.frequency.hz << ','
			<< mode.index << ','
			<< mode.gamma.real() << ','
			<< mode.gamma.imag() << ','
			<< mode.kc2 << ','
			<< mode.power.real() << ','
			<< mode.power.imag() << ','
			<< static_cast<int>(mode.kind) << ','
			<< mode.impedance.has_pi << ','
			<< mode.impedance.pi.real() << ','
			<< mode.impedance.has_pv << ','
			<< mode.impedance.pv.real() << ','
			<< mode.impedance.has_vi << ','
			<< mode.impedance.vi.real() << '\n';
	}
}

/*****************************************************************************/

} // namespace femem::post
