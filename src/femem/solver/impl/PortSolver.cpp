/*! \file PortSolver.cpp
*   \brief Build a spectrum from raw eigenpairs and run the post chain.
*/

#include "femem/solver/impl/PortSolver.hpp"

#include "femem/constants/Constants.hpp"
#include "femem/post/impl/Exporter.hpp"
#include "femem/post/impl/FieldRecovery.hpp"
#include "femem/post/impl/Impedance.hpp"
#include "femem/post/impl/ModeFilter.hpp"
#include "femem/post/impl/ModeTracker.hpp"
#include "femem/post/impl/Normalization.hpp"
#include "femem/result/Gamma.hpp"

#include <stdexcept>

namespace femem::solver
{

namespace
{

/*****************************************************************************/

void LoadTrueDofs
(
	mfem::ParGridFunction &real_field,
	mfem::ParGridFunction &imag_field,
	const std::vector<double> &real_values,
	const std::vector<double> &imag_values,
	int offset,
	int count
)
{
	auto real = mfem::Vector(count);
	auto imag = mfem::Vector(count);
	for (int index = 0; index < count; ++index)
	{
		real(index) = real_values[static_cast<std::size_t>(offset + index)];
		imag(index) = imag_values.empty()
			? 0.0
			: imag_values[static_cast<std::size_t>(offset + index)];
	}
	real_field.SetFromTrueDofs(real);
	imag_field.SetFromTrueDofs(imag);
}

/*****************************************************************************/

} // namespace

/*****************************************************************************/

std::vector<std::unique_ptr<post::PostProcessor>> DefaultPortPostprocessors
(
	const model::Model &model,
	discretization::Discretization &space,
	result::NormalizationKind normalization
)
{
	auto steps = std::vector<std::unique_ptr<post::PostProcessor>>{};
	steps.push_back(std::make_unique<post::FieldRecovery>(model, space, false));
	steps.push_back(std::make_unique<post::ModeFilter>(model));
	steps.push_back(std::make_unique<post::ModeTracker>());
	steps.push_back(
		std::make_unique<post::Normalization>(model, normalization));
	steps.push_back(std::make_unique<post::Impedance>(model));
	steps.push_back(std::make_unique<post::Exporter>());
	return steps;
}

/*****************************************************************************/

PortSolver::PortSolver
(
	const model::Model &model_,
	discretization::Discretization &space_,
	std::unique_ptr<formulation::Formulation> form_,
	std::unique_ptr<SlepcShiftInvert> eigen_,
	std::vector<std::unique_ptr<post::PostProcessor>> post_,
	EigenRequest request_
)
:
model(&model_),
space(&space_),
form(std::move(form_)),
eigen(std::move(eigen_)),
post(std::move(post_)),
request(request_)
{
	if (!form || !eigen)
	{
		throw std::invalid_argument("the port solver needs a formulation and SLEPc");
	}
}

/*****************************************************************************/

void PortSolver::SetRequest(const EigenRequest &request_)
{
	request = request_;
	have_pairs = false;
}

/*****************************************************************************/

result::PortSpectrum PortSolver::BuildSpectrum
(
	model::Frequency frequency,
	const std::vector<EigenPair> &pairs
) const
{
	const auto layout = form->Layout();
	const double wavenumber = constants::Wavenumber(frequency.hz);
	result::PortSpectrum spectrum;
	spectrum.frequency = frequency;
	spectrum.order = space->Order();
	spectrum.formulation = std::string(form->Name());

	for (const auto &pair : pairs)
	{
		result::PortMode mode;
		mode.lambda = pair.lambda;
		mode.residual = pair.residual;
		if (form->Name() == "cutoff")
		{
			mode.kc2 = pair.lambda.real();
			mode.gamma = result::OutgoingFromCutoff(
				wavenumber,
				mode.kc2,
				form->HomogeneousEpsilon(),
				form->HomogeneousMu());
		}
		else
		{
			mode.gamma = result::OutgoingGamma(pair.lambda);
		}

		if (!space->HasNedelec())
		{
			throw std::logic_error("a port mode needs a Nedelec space");
		}
		auto &nd = space->Nedelec();
		mode.electric_t.real = std::make_unique<mfem::ParGridFunction>(&nd);
		mode.electric_t.imag = std::make_unique<mfem::ParGridFunction>(&nd);

		if (layout.packed_complex)
		{
			const int count = layout.transverse;
			if (static_cast<int>(pair.real.size()) != 2 * count)
			{
				throw std::logic_error(
					"packed eigenvector length does not match the Nedelec space");
			}
			auto imag_half = std::vector<double>(
				pair.real.begin() + count, pair.real.end());
			auto real_half = std::vector<double>(pair.real.begin(), pair.real.begin() + count);
			LoadTrueDofs(
				*mode.electric_t.real,
				*mode.electric_t.imag,
				real_half,
				imag_half,
				0,
				count);
		}
		else
		{
			if (static_cast<int>(pair.real.size()) <
				layout.transverse + layout.longitudinal)
			{
				throw std::logic_error(
					"eigenvector length does not match the mixed space");
			}
			LoadTrueDofs(
				*mode.electric_t.real,
				*mode.electric_t.imag,
				pair.real,
				pair.imag,
				0,
				layout.transverse);
			if (layout.longitudinal > 0)
			{
				if (!space->HasH1())
				{
					throw std::logic_error("the mixed layout needs an H1 space");
				}
				auto &h1 = space->H1();
				mode.electric_z.real = std::make_unique<mfem::ParGridFunction>(&h1);
				mode.electric_z.imag = std::make_unique<mfem::ParGridFunction>(&h1);
				LoadTrueDofs(
					*mode.electric_z.real,
					*mode.electric_z.imag,
					pair.real,
					pair.imag,
					layout.transverse,
					layout.longitudinal);
			}
		}
		spectrum.modes.push_back(std::move(mode));
	}
	return spectrum;
}

/*****************************************************************************/

void PortSolver::Solve(model::Frequency frequency)
{
	if (!validated)
	{
		model->Validate();
		validated = true;
	}
	if (!(frequency.hz > 0.0))
	{
		throw std::invalid_argument("frequency must be positive");
	}

	const bool frozen = !form->DependsOnFrequency();
	if (!form->Cache().Ready())
	{
		form->AssembleConstant();
	}
	if (!(frozen && have_pairs))
	{
		form->Assemble(frequency);
		cached_pairs = eigen->Solve(*form, request);
		have_pairs = frozen;
	}

	auto spectrum = BuildSpectrum(frequency, cached_pairs);
	for (const auto &step : post)
	{
		step->Apply(spectrum);
	}
	result.SetSpectrum(std::move(spectrum));
	for (const auto &step : post)
	{
		if (auto *tracker = dynamic_cast<post::ModeTracker *>(step.get()))
		{
			tracker->SetPrevious(*result.Spectrum());
		}
	}
}

/*****************************************************************************/

void PortSolver::Solve(const model::Sweep &sweep)
{
	for (const auto &point : sweep.points)
	{
		Solve(point);
	}
}

/*****************************************************************************/

const result::Result &PortSolver::Result() const
{
	return result;
}

/*****************************************************************************/

const result::PortSpectrum &PortSolver::Spectrum() const
{
	const auto *spectrum = result.Spectrum();
	if (spectrum == nullptr)
	{
		throw std::logic_error("the port solver has not been run");
	}
	return *spectrum;
}

/*****************************************************************************/

} // namespace femem::solver
