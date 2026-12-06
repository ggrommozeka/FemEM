/*! \file Normalization.cpp
*   \brief One phase rule and one scale for every mode of a spectrum.
*/

#include "femem/post/impl/Normalization.hpp"

#include "femem/post/Auxiliary.hpp"

#include <cmath>

namespace femem::post
{

namespace
{

/*****************************************************************************/

void ScaleMode(result::PortMode &mode, std::complex<double> scale)
{
	ScaleField(mode.electric_t, scale);
	ScaleField(mode.electric_z, scale);
	ScaleField(mode.magnetic_t, scale);
	ScaleField(mode.magnetic_z, scale);
}

/*****************************************************************************/

const model::Polyline *PhasePath(const model::Model &model)
{
	for (const auto &terminal : model.Terminals())
	{
		if (terminal.voltage_path.points.size() >= 2)
		{
			return &terminal.voltage_path;
		}
	}
	for (const auto &path : model.Paths())
	{
		if (path.path.points.size() >= 2)
		{
			return &path.path;
		}
	}
	return nullptr;
}

/*****************************************************************************/

} // namespace

/*****************************************************************************/

Normalization::Normalization
(
	const model::Model &model_,
	result::NormalizationKind kind_
)
:
model(&model_),
kind(kind_)
{
}

/*****************************************************************************/

void Normalization::Apply(result::PortSpectrum &spectrum) const
{
	const auto *path = PhasePath(*model);
	for (auto &mode : spectrum.modes)
	{
		auto moment = path
			? IntegrateTangent(mode.electric_t, *path)
			: DominantMoment(mode.electric_t);
		if (std::abs(moment) > 0.0)
		{
			ScaleMode(mode, std::conj(moment) / std::abs(moment));
		}

		if (kind == result::NormalizationKind::none)
		{
			mode.normalization = result::NormalizationKind::none;
			continue;
		}

		const auto power = ModePower(*model, mode, spectrum.frequency.hz);
		const double norm2 = VectorNorm2(mode.electric_t);
		const bool unit_power =
			kind == result::NormalizationKind::power &&
			mode.propagating &&
			power.real() > 0.0;
		double scale = 1.0;
		if (unit_power)
		{
			scale = 1.0 / std::sqrt(power.real());
		}
		else if (norm2 > 0.0)
		{
			scale = 1.0 / std::sqrt(norm2);
		}
		ScaleMode(mode, scale);
		mode.normalization = unit_power
			? result::NormalizationKind::power
			: result::NormalizationKind::field_l2;
		mode.power = ModePower(*model, mode, spectrum.frequency.hz);
	}
}

/*****************************************************************************/

} // namespace femem::post
