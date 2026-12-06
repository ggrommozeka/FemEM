/*! \file coax_tem_impedance.cpp
*   \brief TEM coax: beta = k0 and Zpi, Zpv, Zvi agree.
*
*   Geometry chosen for question 4 of the port-solver design, which had
*   no accepted dimensions: air filled, inner radius 1 mm, outer radius
*   e times the inner radius so ln(b/a) = 1. Then
*   Z = eta0 / (2 pi). Frequency 2 GHz. Two meshes, and the finer one
*   is not less accurate.
*/

#include "femem/constants/Constants.hpp"
#include "femem/discretization/Discretization.hpp"
#include "femem/formulation/impl/PortMixedFormulation.hpp"
#include "femem/model/impl/AttributeModel.hpp"
#include "femem/solver/impl/PortSolver.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <iomanip>
#include <iostream>
#include <memory>
#include <vector>

using namespace mfem;

namespace
{

constexpr double kInner = 1.0e-3;
constexpr double kOuter = kInner * 2.718281828459045;
constexpr double kFrequency = 2.0e9;
constexpr int kOrder = 2;

struct ImpedanceError
{
	double beta = 0.0;
	double pi = 0.0;
	double pv = 0.0;
	double vi = 0.0;
};

Mesh BuildCoax(int radial, int angular)
{
	const int vertices = (radial + 1) * angular;
	auto mesh = Mesh(2, vertices, radial * angular, 2 * angular, 2);
	for (int ring = 0; ring <= radial; ++ring)
	{
		const double radius = kInner +
			(kOuter - kInner) * static_cast<double>(ring) / radial;
		for (int angle = 0; angle < angular; ++angle)
		{
			const double theta =
				2.0 * M_PI * static_cast<double>(angle) / angular;
			mesh.AddVertex(radius * std::cos(theta), radius * std::sin(theta));
		}
	}
	for (int ring = 0; ring < radial; ++ring)
	{
		for (int angle = 0; angle < angular; ++angle)
		{
			const int next = (angle + 1) % angular;
			mesh.AddQuad(
				ring * angular + angle,
				(ring + 1) * angular + angle,
				(ring + 1) * angular + next,
				ring * angular + next,
				1);
		}
	}
	for (int angle = 0; angle < angular; ++angle)
	{
		const int next = (angle + 1) % angular;
		mesh.AddBdrSegment(angle, next, 1);
		mesh.AddBdrSegment(
			radial * angular + next,
			radial * angular + angle,
			2);
	}
	mesh.FinalizeTopology(false);
	mesh.Finalize();
	return mesh;
}

femem::model::Polyline CurrentLoop(int segments)
{
	femem::model::Polyline loop;
	const double radius = 0.5 * (kInner + kOuter);
	for (int segment = 0; segment <= segments; ++segment)
	{
		const double theta =
			2.0 * M_PI * static_cast<double>(segment) / segments;
		loop.points.push_back({
			radius * std::cos(theta),
			radius * std::sin(theta),
			0.0});
	}
	return loop;
}

ImpedanceError SolveCoax(int radial, int angular)
{
	auto mesh = BuildCoax(radial, angular);
	auto parallel = ParMesh(MPI_COMM_WORLD, mesh);
	auto model = femem::model::AttributeModel(parallel);
	model.SetMaterial(1, "air", 1.0);
	model.SetBoundary(1, "inner_wall", femem::model::BoundaryKind::pec);
	model.SetBoundary(2, "outer_wall", femem::model::BoundaryKind::pec);
	model.AddConductor({"inner", {1}, "outer"});
	model.AddConductor({"outer", {2}, {}});
	auto terminal = femem::model::Terminal{};
	terminal.name = "signal";
	terminal.conductor = "inner";
	terminal.voltage_path.points = {{kInner, 0.0, 0.0}, {kOuter, 0.0, 0.0}};
	terminal.current_loop = CurrentLoop(std::max(48, angular));
	model.AddTerminal(std::move(terminal));

	auto space = femem::discretization::Discretization(
		parallel,
		kOrder,
		femem::discretization::SpaceKind::product_nedelec_h1);
	const double beta = femem::constants::Wavenumber(kFrequency);
	auto request = femem::solver::EigenRequest{};
	request.modes = 2;
	request.buffer = 6;
	request.smallest_real = false;
	request.target = -beta * beta;
	auto solver = femem::solver::PortSolver(
		model,
		space,
		std::make_unique<femem::formulation::PortMixedFormulation>(model, space),
		std::make_unique<femem::solver::SlepcShiftInvert>(),
		femem::solver::DefaultPortPostprocessors(
			model, space, femem::result::NormalizationKind::power),
		request);
	solver.Solve({kFrequency});

	const auto &mode = solver.Spectrum().modes.at(0);
	const double analytic = femem::constants::Eta0 / (2.0 * M_PI);
	ImpedanceError error;
	error.beta = std::abs(mode.gamma.imag() - beta) / beta;
	error.pi = std::abs(mode.impedance.pi.real() - analytic) / analytic;
	error.pv = std::abs(mode.impedance.pv.real() - analytic) / analytic;
	error.vi = std::abs(mode.impedance.vi.real() - analytic) / analytic;
	std::cout << std::setprecision(8)
		<< "coax " << radial << "x" << angular
		<< " beta/k0=" << mode.gamma.imag() / beta
		<< " Zpi=" << mode.impedance.pi
		<< " Zpv=" << mode.impedance.pv
		<< " Zvi=" << mode.impedance.vi
		<< " kind=" << static_cast<int>(mode.kind)
		<< std::endl;
	EXPECT_TRUE(mode.impedance.has_pi);
	EXPECT_TRUE(mode.impedance.has_pv);
	EXPECT_TRUE(mode.impedance.has_vi);
	EXPECT_EQ(mode.kind, femem::model::ModeKind::tem);
	EXPECT_NEAR(mode.gamma.real(), 0.0, 1.0e-3 * beta);
	return error;
}

} // namespace

TEST(Coax, TemImpedancesAgree)
{
	const auto coarse = SolveCoax(4, 24);
	const auto fine = SolveCoax(8, 48);
	constexpr double z_tolerance = 0.01;
	constexpr double beta_tolerance = 1.0e-3;
	EXPECT_LT(fine.beta, beta_tolerance);
	EXPECT_LT(fine.pi, z_tolerance);
	EXPECT_LT(fine.pv, z_tolerance);
	EXPECT_LT(fine.vi, z_tolerance);
	EXPECT_LE(fine.beta, coarse.beta + 1.0e-4);
	EXPECT_LE(fine.pi, coarse.pi + 2.0e-3);
	EXPECT_LE(fine.pv, coarse.pv + 2.0e-3);
	EXPECT_LE(fine.vi, coarse.vi + 2.0e-3);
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
