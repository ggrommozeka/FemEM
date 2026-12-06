/*! \file tm11_field_ratio.cpp
*   \brief TM11 of a hollow rectangular guide locks Ez = gamma ez.
*
*   TE11 and TM11 share a cutoff. The test keeps every mixed mode near
*   that cutoff and asks for a combination whose Ez matches sin sin.
*   The same combination must reproduce Et = -gamma / kc^2 grad Ez.
*   A missing factor of gamma, or the legacy division of Et only, misses
*   this ratio by that factor.
*/

#include "femem/constants/Constants.hpp"
#include "femem/discretization/Discretization.hpp"
#include "femem/formulation/impl/PortMixedFormulation.hpp"
#include "femem/model/impl/AttributeModel.hpp"
#include "femem/result/Gamma.hpp"
#include "femem/solver/impl/PortSolver.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

using namespace mfem;

namespace
{

constexpr double kWidth = 0.02286;
constexpr double kHeight = 0.01016;
constexpr double kFrequency = 20.0e9;
constexpr int kOrder = 2;

std::complex<double> Sample(
	const femem::result::ComplexField &field,
	ParMesh &mesh,
	double x,
	double y,
	bool scalar,
	int component)
{
	auto points = DenseMatrix(mesh.SpaceDimension(), 1);
	points(0, 0) = x;
	points(1, 0) = y;
	if (mesh.SpaceDimension() > 2)
	{
		points(2, 0) = 0.0;
	}
	Array<int> elements;
	Array<IntegrationPoint> integrations;
	mesh.FindPoints(points, elements, integrations, false);
	EXPECT_GE(elements[0], 0);
	if (elements[0] < 0)
	{
		return {};
	}
	if (scalar)
	{
		return {
			field.real->GetValue(elements[0], integrations[0]),
			field.imag->GetValue(elements[0], integrations[0])
		};
	}
	Vector real;
	Vector imag;
	field.real->GetVectorValue(elements[0], integrations[0], real);
	field.imag->GetVectorValue(elements[0], integrations[0], imag);
	return {real(component), imag(component)};
}

} // namespace

TEST(Port, Tm11ElectricRatio)
{
	auto mesh = Mesh::MakeCartesian2D(
		24, 12, Element::QUADRILATERAL, false, kWidth, kHeight);
	for (int vertex = 0; vertex < mesh.GetNV(); ++vertex)
	{
		double *coordinates = mesh.GetVertex(vertex);
		coordinates[0] -= 0.5 * kWidth;
		coordinates[1] -= 0.5 * kHeight;
	}
	auto parallel = ParMesh(MPI_COMM_WORLD, mesh);
	auto model = femem::model::AttributeModel(parallel);
	for (int index = 0; index < parallel.attributes.Size(); ++index)
	{
		const int attribute = parallel.attributes[index];
		model.SetMaterial(attribute, "air", 1.0);
	}
	for (int index = 0; index < parallel.bdr_attributes.Size(); ++index)
	{
		const int attribute = parallel.bdr_attributes[index];
		model.SetBoundary(
			attribute, "wall" + std::to_string(attribute),
			femem::model::BoundaryKind::pec);
	}

	const double kc2 =
		std::pow(M_PI / kWidth, 2) + std::pow(M_PI / kHeight, 2);
	const double k0 = femem::constants::Wavenumber(kFrequency);
	const auto gamma = femem::result::OutgoingFromCutoff(k0, kc2);
	auto space = femem::discretization::Discretization(
		parallel, kOrder, femem::discretization::SpaceKind::product_nedelec_h1);
	auto request = femem::solver::EigenRequest{};
	request.modes = 4;
	request.buffer = 8;
	request.smallest_real = false;
	request.target = -std::norm(gamma);
	auto solver = femem::solver::PortSolver(
		model,
		space,
		std::make_unique<femem::formulation::PortMixedFormulation>(model, space),
		std::make_unique<femem::solver::SlepcShiftInvert>(),
		femem::solver::DefaultPortPostprocessors(
			model, space, femem::result::NormalizationKind::field_l2),
		request);
	solver.Solve({kFrequency});

	double beta_error = 1.0e300;
	std::vector<const femem::result::PortMode *> nearby;
	for (const auto &mode : solver.Spectrum().modes)
	{
		const double numeric_kc2 = k0 * k0 + mode.lambda.real();
		std::cout << std::setprecision(8)
			<< "mode gamma=" << mode.gamma
			<< " kc2=" << numeric_kc2
			<< " kind=" << static_cast<int>(mode.kind) << std::endl;
		if (std::abs(numeric_kc2 - kc2) / kc2 < 5.0e-3)
		{
			nearby.push_back(&mode);
			beta_error = std::min(
				beta_error, std::abs(mode.gamma - gamma) / std::abs(gamma));
		}
	}
	ASSERT_GE(nearby.size(), 1u);
	EXPECT_LT(beta_error, 1.0e-3);

	constexpr int samples = 5;
	struct Point
	{
		double x;
		double y;
		double ez;
		std::complex<double> tx;
		std::complex<double> ty;
	};
	std::vector<Point> points;
	for (int ix = 1; ix <= samples; ++ix)
	{
		for (int iy = 1; iy <= samples; ++iy)
		{
			const double x = -0.5 * kWidth + kWidth * ix / (samples + 1.0);
			const double y = -0.5 * kHeight + kHeight * iy / (samples + 1.0);
			const double u = M_PI * (x + 0.5 * kWidth) / kWidth;
			const double v = M_PI * (y + 0.5 * kHeight) / kHeight;
			const double ez = std::sin(u) * std::sin(v);
			const double dez_dx = (M_PI / kWidth) * std::cos(u) * std::sin(v);
			const double dez_dy = (M_PI / kHeight) * std::sin(u) * std::cos(v);
			points.push_back({
				x, y, ez, -gamma / kc2 * dez_dx, -gamma / kc2 * dez_dy});
		}
	}

	// TE11 and TM11 share a cutoff, so each vector may mix them. The analytic
	// TM field, including Et = -gamma/kc^2 grad Ez, has to lie in that span.
	const int columns = std::min(2, static_cast<int>(nearby.size()));
	auto gram = std::vector<std::complex<double>>(
		static_cast<std::size_t>(columns * columns));
	auto rhs = std::vector<std::complex<double>>(
		static_cast<std::size_t>(columns));
	auto sample_mode = [&](const femem::result::PortMode *mode, const Point &point)
	{
		return std::array<std::complex<double>, 3>{
			Sample(mode->electric_z, parallel, point.x, point.y, true, 0),
			Sample(mode->electric_t, parallel, point.x, point.y, false, 0),
			Sample(mode->electric_t, parallel, point.x, point.y, false, 1)
		};
	};
	for (const auto &point : points)
	{
		const std::array<std::complex<double>, 3> analytic = {
			point.ez, point.tx, point.ty};
		std::vector<std::array<std::complex<double>, 3>> numeric(
			static_cast<std::size_t>(columns));
		for (int column = 0; column < columns; ++column)
		{
			numeric[static_cast<std::size_t>(column)] = sample_mode(
				nearby[static_cast<std::size_t>(column)], point);
		}
		for (int row = 0; row < columns; ++row)
		{
			for (int component = 0; component < 3; ++component)
			{
				rhs[static_cast<std::size_t>(row)] += std::conj(
					numeric[static_cast<std::size_t>(row)][
						static_cast<std::size_t>(component)]) *
					analytic[static_cast<std::size_t>(component)];
			}
			for (int column = 0; column < columns; ++column)
			{
				std::complex<double> product = 0.0;
				for (int component = 0; component < 3; ++component)
				{
					product += std::conj(
						numeric[static_cast<std::size_t>(row)][
							static_cast<std::size_t>(component)]) *
						numeric[static_cast<std::size_t>(column)][
							static_cast<std::size_t>(component)];
				}
				gram[static_cast<std::size_t>(row + columns * column)] += product;
			}
		}
	}
	std::complex<double> c0 = 0.0;
	std::complex<double> c1 = 0.0;
	if (columns == 1)
	{
		c0 = rhs[0] / gram[0];
	}
	else
	{
		const auto determinant = gram[0] * gram[3] - gram[1] * gram[2];
		ASSERT_GT(std::abs(determinant), 1.0e-30);
		c0 = (gram[3] * rhs[0] - gram[2] * rhs[1]) / determinant;
		c1 = (-gram[1] * rhs[0] + gram[0] * rhs[1]) / determinant;
	}
	double residual = 0.0;
	double reference = 0.0;
	for (const auto &point : points)
	{
		const auto first = sample_mode(nearby[0], point);
		auto combined = std::array<std::complex<double>, 3>{
			c0 * first[0], c0 * first[1], c0 * first[2]};
		if (columns == 2)
		{
			const auto second = sample_mode(nearby[1], point);
			for (int component = 0; component < 3; ++component)
			{
				combined[static_cast<std::size_t>(component)] +=
					c1 * second[static_cast<std::size_t>(component)];
			}
		}
		const std::array<std::complex<double>, 3> analytic = {
			point.ez, point.tx, point.ty};
		for (int component = 0; component < 3; ++component)
		{
			residual += std::norm(
				combined[static_cast<std::size_t>(component)] -
				analytic[static_cast<std::size_t>(component)]);
			reference += std::norm(analytic[static_cast<std::size_t>(component)]);
		}
	}
	const double relative = std::sqrt(residual / reference);
	std::cout << "TM11 subspace error " << relative << std::endl;
	EXPECT_LT(relative, 0.05);
}

int main(int argc, char **argv)
{
	MPI_Init(&argc, &argv);
	Hypre::Init();
	MFEMInitializeSlepc();
	::testing::InitGoogleTest(&argc, argv);
	const int result = RUN_ALL_TESTS();
	MFEMFinalizeSlepc();
	MPI_Finalize();
	return result;
}
