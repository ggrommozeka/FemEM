/*! \file ModeTracker.cpp
*   \brief Overlap matching and a power orthogonalization of degenerate clusters.
*/

#include "femem/post/impl/ModeTracker.hpp"

#include "femem/constants/Constants.hpp"
#include "femem/post/Auxiliary.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace femem::post
{

namespace
{

/*****************************************************************************/

bool HigherBeta(const result::PortMode &left, const result::PortMode &right)
{
	if (left.propagating != right.propagating)
	{
		return left.propagating;
	}
	if (left.propagating)
	{
		return left.gamma.imag() > right.gamma.imag();
	}
	return left.gamma.real() < right.gamma.real();
}

/*****************************************************************************/

void OrthogonalizeCluster(std::vector<result::PortMode *> &cluster)
{
	if (cluster.size() < 2)
	{
		return;
	}
	for (std::size_t index = 0; index < cluster.size(); ++index)
	{
		if (!cluster[index]->magnetic_t.real)
		{
			return;
		}
	}
	for (std::size_t column = 1; column < cluster.size(); ++column)
	{
		for (std::size_t row = 0; row < column; ++row)
		{
			const auto diagonal = PoyntingPower(
				cluster[row]->electric_t, cluster[row]->magnetic_t);
			if (!(std::abs(diagonal) > 0.0))
			{
				continue;
			}
			// Cross power P_row,column = 1/2 integral E_row x conj(H_column).
			// The self power uses the same quadrature with both fields of
			// one mode. The cross term reuses that quadrature by reading
			// E from one mode and H from the other.
			const auto cross = PoyntingPower(
				cluster[row]->electric_t, cluster[column]->magnetic_t);
			const auto coefficient = cross / diagonal;
			AddScaledField(
				cluster[column]->electric_t,
				cluster[row]->electric_t,
				-coefficient);
			AddScaledField(
				cluster[column]->electric_z,
				cluster[row]->electric_z,
				-coefficient);
			AddScaledField(
				cluster[column]->magnetic_t,
				cluster[row]->magnetic_t,
				-coefficient);
			AddScaledField(
				cluster[column]->magnetic_z,
				cluster[row]->magnetic_z,
				-coefficient);
		}
	}
}

/*****************************************************************************/

} // namespace

/*****************************************************************************/

void ModeTracker::SetPrevious(const result::PortSpectrum &previous_spectrum)
{
	previous.clear();
	previous.reserve(previous_spectrum.modes.size());
	for (const auto &mode : previous_spectrum.modes)
	{
		Snapshot snapshot;
		snapshot.index = mode.index;
		snapshot.gamma = mode.gamma;
		snapshot.electric_t = CloneField(mode.electric_t);
		snapshot.magnetic_t = CloneField(mode.magnetic_t);
		previous.push_back(std::move(snapshot));
	}
}

/*****************************************************************************/

void ModeTracker::Apply(result::PortSpectrum &spectrum) const
{
	if (spectrum.modes.empty())
	{
		return;
	}
	if (previous.empty())
	{
		std::stable_sort(
			spectrum.modes.begin(), spectrum.modes.end(), HigherBeta);
		for (int index = 0; index < static_cast<int>(spectrum.modes.size());
			++index)
		{
			spectrum.modes[static_cast<std::size_t>(index)].index = index;
		}
		return;
	}

	const int rows = static_cast<int>(previous.size());
	const int columns = static_cast<int>(spectrum.modes.size());
	struct Candidate
	{
		double overlap = 0.0;
		double beta_gap = 0.0;
		int row = 0;
		int column = 0;
	};
	auto candidates = std::vector<Candidate>{};
	for (int row = 0; row < rows; ++row)
	{
		const double row_norm = std::sqrt(
			VectorNorm2(previous[static_cast<std::size_t>(row)].electric_t));
		for (int column = 0; column < columns; ++column)
		{
			const double column_norm = std::sqrt(VectorNorm2(
				spectrum.modes[static_cast<std::size_t>(column)].electric_t));
			Candidate candidate;
			candidate.row = row;
			candidate.column = column;
			if (row_norm > 0.0 && column_norm > 0.0)
			{
				const auto product = VectorInner(
					previous[static_cast<std::size_t>(row)].electric_t,
					spectrum.modes[static_cast<std::size_t>(column)].electric_t);
				candidate.overlap = std::abs(product) / (row_norm * column_norm);
			}
			candidate.beta_gap = std::abs(
				previous[static_cast<std::size_t>(row)].gamma.imag() -
				spectrum.modes[static_cast<std::size_t>(column)].gamma.imag());
			candidates.push_back(candidate);
		}
	}
	std::sort(
		candidates.begin(),
		candidates.end(),
		[](const Candidate &left, const Candidate &right)
		{
			if (left.overlap != right.overlap)
			{
				return left.overlap > right.overlap;
			}
			return left.beta_gap < right.beta_gap;
		});

	auto row_used = std::vector<char>(static_cast<std::size_t>(rows), 0);
	auto column_used = std::vector<char>(static_cast<std::size_t>(columns), 0);
	for (const auto &candidate : candidates)
	{
		if (row_used[static_cast<std::size_t>(candidate.row)] ||
			column_used[static_cast<std::size_t>(candidate.column)])
		{
			continue;
		}
		spectrum.modes[static_cast<std::size_t>(candidate.column)].index =
			previous[static_cast<std::size_t>(candidate.row)].index;
		row_used[static_cast<std::size_t>(candidate.row)] = 1;
		column_used[static_cast<std::size_t>(candidate.column)] = 1;
	}

	int next_index = 0;
	for (const auto &snapshot : previous)
	{
		next_index = std::max(next_index, snapshot.index + 1);
	}
	for (int column = 0; column < columns; ++column)
	{
		if (column_used[static_cast<std::size_t>(column)])
		{
			continue;
		}
		spectrum.modes[static_cast<std::size_t>(column)].index = next_index;
		++next_index;
	}

	const double k0 = constants::Wavenumber(spectrum.frequency.hz);
	auto cluster = std::vector<result::PortMode *>{};
	for (std::size_t index = 0; index < spectrum.modes.size(); ++index)
	{
		cluster.clear();
		cluster.push_back(&spectrum.modes[index]);
		const double beta = spectrum.modes[index].gamma.imag();
		for (std::size_t other = index + 1; other < spectrum.modes.size(); ++other)
		{
			const double other_beta = spectrum.modes[other].gamma.imag();
			const double scale = std::max({std::abs(beta), std::abs(other_beta), k0, 1.0});
			if (std::abs(beta - other_beta) / scale < 1.0e-4)
			{
				cluster.push_back(&spectrum.modes[other]);
			}
		}
		if (cluster.size() >= 2)
		{
			OrthogonalizeCluster(cluster);
		}
	}

	std::stable_sort(
		spectrum.modes.begin(),
		spectrum.modes.end(),
		[](const result::PortMode &left, const result::PortMode &right)
		{
			return left.index < right.index;
		});
}

/*****************************************************************************/

} // namespace femem::post
