/*! \file ModeFilter.cpp
*   \brief Kernel, duplicate and class rules for a raw spectrum.
*/

#include "femem/post/impl/ModeFilter.hpp"

#include "femem/constants/Constants.hpp"
#include "femem/post/Auxiliary.hpp"

#include <cmath>
#include <vector>

namespace femem::post
{

namespace
{

/*****************************************************************************/

bool HasSignal(const result::PortMode &mode, const model::Model &model)
{
	for (const auto &terminal : model.Terminals())
	{
		if (terminal.voltage_path.points.size() >= 2)
		{
			const auto voltage = IntegrateTangent(
				mode.electric_t, terminal.voltage_path);
			if (std::abs(voltage) > 1.0e-8)
			{
				return true;
			}
		}
		if (terminal.current_loop.points.size() >= 2 && mode.magnetic_t.real)
		{
			const auto current = IntegrateTangent(
				mode.magnetic_t, terminal.current_loop);
			if (std::abs(current) > 1.0e-8)
			{
				return true;
			}
		}
	}
	for (const auto &path : model.Paths())
	{
		if (path.path.points.size() < 2)
		{
			continue;
		}
		const auto voltage = IntegrateTangent(mode.electric_t, path.path);
		if (std::abs(voltage) > 1.0e-8)
		{
			return true;
		}
	}
	return false;
}

/*****************************************************************************/

void Classify
(
	result::PortMode &mode,
	const model::Model &model,
	double frequency,
	double longitudinal_fraction
)
{
	const double electric_t = VectorNorm2(mode.electric_t);
	const double electric_z = ScalarNorm2(mode.electric_z);
	const double fraction = electric_z / (electric_t + electric_z + 1.0e-30);
	const bool small_longitudinal = fraction < longitudinal_fraction;

	double epsilon_r = 1.0;
	double mu_r = 1.0;
	const bool homogeneous = SameLosslessFill(model, epsilon_r, mu_r);
	const double k0 = constants::Wavenumber(frequency);
	const double beta = mode.gamma.imag();

	if (!homogeneous && small_longitudinal)
	{
		mode.kind = model::ModeKind::quasi_tem;
		return;
	}
	if (homogeneous && small_longitudinal && model.Conductors().size() >= 2)
	{
		const double index = std::sqrt(epsilon_r * mu_r);
		const double beta_over_k = k0 > 0.0 ? beta / k0 : 0.0;
		if (std::abs(beta_over_k - index) <= 0.05 * std::max(index, 1.0e-12))
		{
			mode.kind = model::ModeKind::tem;
			return;
		}
	}
	if (small_longitudinal)
	{
		mode.kind = model::ModeKind::te;
		return;
	}
	mode.kind = homogeneous ? model::ModeKind::tm : model::ModeKind::hybrid;
}

/*****************************************************************************/

} // namespace

/*****************************************************************************/

ModeFilter::ModeFilter(const model::Model &model_, ModeFilterOptions options_)
:
model(&model_),
options(options_)
{
}

/*****************************************************************************/

void ModeFilter::Apply(result::PortSpectrum &spectrum) const
{
	const double k0 = constants::Wavenumber(spectrum.frequency.hz);
	const double zero_level =
		options.zero_relative * std::max(k0 * k0, 1.0);

	auto kept = std::vector<result::PortMode>{};
	for (auto &mode : spectrum.modes)
	{
		if (mode.residual > options.residual)
		{
			continue;
		}
		const bool near_zero = std::abs(mode.lambda) < zero_level;
		if (near_zero)
		{
			const bool tem_mode =
				model->Conductors().size() >= 2 && HasSignal(mode, *model);
			if (!tem_mode)
			{
				continue;
			}
		}
		// The switch fraction is a per-filter option. Classify reads it
		// through the propagating flag computed with the same number.
		const double beta = mode.gamma.imag();
		const double alpha = std::abs(mode.gamma.real());
		mode.propagating =
			alpha < options.alpha_switch * std::max(std::abs(beta), k0);
		Classify(mode, *model, spectrum.frequency.hz, options.longitudinal);
		kept.push_back(std::move(mode));
	}

	auto drop = std::vector<char>(kept.size(), 0);
	for (std::size_t left = 0; left < kept.size(); ++left)
	{
		if (drop[left])
		{
			continue;
		}
		const double left_norm = std::sqrt(VectorNorm2(kept[left].electric_t));
		for (std::size_t right = left + 1; right < kept.size(); ++right)
		{
			if (drop[right] || !(left_norm > 0.0))
			{
				continue;
			}
			const double right_norm =
				std::sqrt(VectorNorm2(kept[right].electric_t));
			if (!(right_norm > 0.0))
			{
				drop[right] = 1;
				continue;
			}
			const auto product = VectorInner(
				kept[left].electric_t, kept[right].electric_t);
			const double overlap =
				std::abs(product) / (left_norm * right_norm);
			const double lambda_scale =
				std::max(1.0, std::abs(kept[left].lambda));
			const double lambda_gap =
				std::abs(kept[left].lambda - kept[right].lambda);
			if (overlap > 1.0 - options.duplicate &&
				lambda_gap <= 1.0e-6 * lambda_scale)
			{
				drop[right] = 1;
			}
		}
	}

	spectrum.modes.clear();
	int index = 0;
	for (std::size_t mode = 0; mode < kept.size(); ++mode)
	{
		if (drop[mode])
		{
			continue;
		}
		kept[mode].index = index;
		++index;
		spectrum.modes.push_back(std::move(kept[mode]));
	}
}

/*****************************************************************************/

} // namespace femem::post
