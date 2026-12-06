/*! \file Impedance.cpp
*   \brief Power-current, power-voltage and voltage-current impedances.
*/

#include "femem/post/impl/Impedance.hpp"

#include "femem/post/Auxiliary.hpp"

#include <cmath>

namespace femem::post
{

/*****************************************************************************/

Impedance::Impedance(const model::Model &model_)
:
model(&model_)
{
}

/*****************************************************************************/

void Impedance::Apply(result::PortSpectrum &spectrum) const
{
	for (auto &mode : spectrum.modes)
	{
		const auto power = ModePower(*model, mode, spectrum.frequency.hz);
		mode.power = power;
		mode.terminals.clear();
		mode.impedance = {};

		auto voltage = std::complex<double>{};
		auto current = std::complex<double>{};
		bool have_voltage = false;
		bool have_current = false;

		for (const auto &terminal : model->Terminals())
		{
			auto value = result::TerminalValue{};
			value.terminal = terminal.name;
			if (terminal.voltage_path.points.size() >= 2)
			{
				value.voltage = IntegrateTangent(
					mode.electric_t, terminal.voltage_path);
				if (!have_voltage)
				{
					voltage = value.voltage;
					have_voltage = true;
				}
			}
			if (terminal.current_loop.points.size() >= 2 && mode.magnetic_t.real)
			{
				value.current = IntegrateTangent(
					mode.magnetic_t, terminal.current_loop);
				if (!have_current)
				{
					current = value.current;
					have_current = true;
				}
			}
			mode.terminals.push_back(value);
		}

		if (!have_voltage)
		{
			for (const auto &path : model->Paths())
			{
				if (path.path.points.size() < 2)
				{
					continue;
				}
				voltage = IntegrateTangent(mode.electric_t, path.path);
				have_voltage = true;
				break;
			}
		}

		if (have_current && std::norm(current) > 0.0)
		{
			mode.impedance.pi = 2.0 * power / std::norm(current);
			mode.impedance.has_pi = true;
		}
		if (have_voltage && std::abs(power) > 0.0)
		{
			const double voltage_abs = std::abs(voltage);
			mode.impedance.pv =
				0.5 * voltage_abs * voltage_abs / std::conj(power);
			mode.impedance.has_pv = true;
		}
		if (have_voltage && have_current && std::abs(current) > 0.0)
		{
			mode.impedance.vi = voltage / current;
			mode.impedance.has_vi = true;
		}
	}
}

/*****************************************************************************/

} // namespace femem::post
