/*! \file part_filled_waveguide_sparam.cpp
 *   \brief S-parameter sweep for a partially-filled rectangular waveguide.
 *
 *   Two-stage pipeline:
 *
 *     A. Extract standalone 2D port meshes (materials + PEC perimeter),
 *        save MFEM .mesh, then load them from disk and solve the port
 *        eigenproblem independently of the 3D mesh.
 *     B. Map the dominant mode onto the 3D Nédélec space (ModeTo3D) and
 *        solve the driven 3D problem per port / frequency.
 *
 *   Tests:
 *     - AirEquivalent: WR-90, same mesh/sweep as te10_sweep, εr = 1
 *     - SlabDielectric: tracked dominant mode / OpenParEM3D
 *       a=0.02, b=0.009, L=0.1, slab=0.0045, epsr={2.45, 1.0}
 *     - RunPartFilledClone: OpenParEM2D PartFilled (Harrington) on
 *       one extracted port: mixed ND+H1 eigenproblem, β/k₀, Et field
 */

#include "../Auxiliary.hpp"

#include <array>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include <gtest/gtest.h>
#include <mpi.h>
#include <slepc.h>

using namespace mfem;

/*****************************************************************************/

namespace
{

int CountMaterialTris(const mfem::Mesh &mesh, int attr)
{
	int c = 0;
	for (int e = 0; e < mesh.GetNE(); e++)
	{
		if (mesh.GetAttribute(e) == attr) c++;
	}
	return c;
}

/*****************************************************************************/

struct BaselineRow
{
	double freq_ghz = 0.0;
	double s11 = 0.0;
	double s21 = 0.0;
	double s12 = 0.0;
	double s22 = 0.0;
};

std::map<int, BaselineRow> LoadBaselineMagnitudes(const std::string &path)
{
	std::map<int, BaselineRow> rows;
	std::ifstream in(path);
	if (!in) return rows;

	std::string line;
	std::getline(in, line);
	while (std::getline(in, line))
	{
		if (line.find_first_not_of(" \t\r\n") == std::string::npos) continue;
		std::string cleaned;
		cleaned.reserve(line.size());
		for (char ch : line)
		{
			if (ch != ' ' && ch != '\t') cleaned.push_back(ch);
		}
		std::stringstream ss(cleaned);
		std::string tok;
		std::vector<double> vals;
		while (std::getline(ss, tok, ','))
		{
			if (tok.empty()) continue;
			vals.push_back(std::stod(tok));
		}
		if (vals.size() < 9) continue;
		BaselineRow row;
		row.freq_ghz = vals[0];
		auto mag = [](double re, double im)
		{
			return std::sqrt(re * re + im * im);
		};
		row.s11 = mag(vals[1], vals[2]);
		row.s12 = mag(vals[3], vals[4]);
		row.s21 = mag(vals[5], vals[6]);
		row.s22 = mag(vals[7], vals[8]);
		int key = (int)std::lround(row.freq_ghz * 100.0);
		rows[key] = row;
	}
	return rows;
}

/*****************************************************************************/

/*! OpenParEM2D / Harrington β/k₀ for the dominant LSM mode. */
double HarringtonBetaOverK0(double freq)
{
	const double f9 = 9e9;
	const double f10 = 10e9;
	const double b9 = 0.92086938922494;
	const double b10 = 1.00607466939121;
	return b9 + (freq - f9) / (f10 - f9) * (b10 - b9);
}

/*****************************************************************************/

/*! OpenParEM2D field.point |E| including transverse and longitudinal fields. */
double PortTotalFieldMag
(
	const mfem::ParGridFunction &et_r,
	const mfem::ParGridFunction &et_i,
	const mfem::ParGridFunction &ez_r,
	const mfem::ParGridFunction &ez_i,
	mfem::ParMesh &port,
	double x,
	double y,
	double z
)
{
	mfem::DenseMatrix pts(3, 1);
	pts(0, 0) = x;
	pts(1, 0) = y;
	pts(2, 0) = z;
	mfem::Array<int> elem_id;
	mfem::Array<mfem::IntegrationPoint> ip;
	port.FindPoints(pts, elem_id, ip);
	if (elem_id.Size() == 0 || elem_id[0] < 0)
	{
		return 0.0;
	}
	mfem::Vector vr(3), vi(3);
	et_r.GetVectorValue(elem_id[0], ip[0], vr);
	et_i.GetVectorValue(elem_id[0], ip[0], vi);
	double mag2 = ez_r.GetValue(elem_id[0], ip[0]);
	mag2 *= mag2;
	double ezi = ez_i.GetValue(elem_id[0], ip[0]);
	mag2 += ezi * ezi;
	for (int d = 0; d < 3; d++)
	{
		mag2 += vr[d] * vr[d] + vi[d] * vi[d];
	}
	return std::sqrt(mag2);
}

/*****************************************************************************/

/*! \brief Solve Mode 1 independently at the current frequency. */
bool SolveDominantPortMode
(
	PortModeResult &result,
	double freq,
	int mode_count,
	int buffer,
	double propagation_guess,
	mfem::Coefficient &epsilonr,
	mfem::ParFiniteElementSpace &fes_nd,
	mfem::ParFiniteElementSpace &fes_h1,
	mfem::ParMesh &port
)
{
	auto kz = std::vector<std::complex<double>>{};
	auto vectors = std::vector<mfem::PetscParVector *>{};
	PatternAnalysisMixed
	(
		kz, mode_count, buffer, propagation_guess, freq, epsilonr, vectors,
		fes_nd, fes_h1,
		port
	);

	int selected = -1;
	const double target = propagation_guess > 0.0
		? -propagation_guess * propagation_guess
		: propagation_guess * propagation_guess;
	double best_distance = std::numeric_limits<double>::max();
	for (int i = 0; i < static_cast<int>(kz.size()); ++i)
	{
		const auto lambda = -kz[i] * kz[i];
		if (!std::isfinite(lambda.real()) || !std::isfinite(lambda.imag()))
		{
			continue;
		}
		const double distance = std::abs(lambda - target);
		if (distance < best_distance)
		{
			best_distance = distance;
			selected = i;
		}
	}

	if (selected < 0)
	{
		for (auto *vector : vectors) delete vector;
		return false;
	}

	result = PortModeResult{};
	result.mode_index = selected;
	result.beta = kz[selected];
	result.e_r = std::make_unique<ParGridFunction>(&fes_nd);
	result.e_i = std::make_unique<ParGridFunction>(&fes_nd);
	*result.e_r = 0.0;
	*result.e_i = 0.0;
	ExtractModeFromEigenvector
	(
		fes_nd, vectors[selected], *result.e_r, *result.e_i
	);
	for (auto *vector : vectors) delete vector;
	return true;
}

/*****************************************************************************/

struct SweepConfig
{
	double wg_a = 0.02286;
	double wg_b = 0.01016;
	double wg_L = 0.04;
	double slab_thickness = 0.00508;
	std::array<double, 3> step = {0.002, 0.002, 0.002};
	double freq_start = 4e9;
	double freq_end = 15e9;
	double freq_step = 0.25e9;
	double eps1 = 1.0;
	double eps2 = 1.0;
	std::string out_name;
	bool compare_te10 = false;
	bool compare_openparem = false;
	bool use_homogeneous_mesh = false;
	int mode_count = 1;
};

/*****************************************************************************/

void RunPartFilledSweep(const SweepConfig &cfg)
{
	MPI_Comm comm = MPI_COMM_WORLD;
	int rank;
	MPI_Comm_rank(comm, &rank);

	const int order = 1;
	const bool homogeneous_air =
		(std::abs(cfg.eps1 - 1.0) < 1e-14 &&
		 std::abs(cfg.eps2 - 1.0) < 1e-14);
	const int nev = cfg.mode_count;
	const int buffer = homogeneous_air ? 7 : 14;
	const double tanloss = 0.0;

	const double wg_a = cfg.wg_a;
	const double wg_b = cfg.wg_b;
	const double wg_L = cfg.wg_L;
	const double slab_thickness = cfg.slab_thickness;

	const std::array<double, 3> size = {wg_a, wg_b, wg_L};
	const std::array<double, 3> step = cfg.step;

	const std::string out_root =
		std::string(TEST_SOURCE_DIR) + "/" + cfg.out_name;
	const std::string ports_dir = out_root + "/ports";
	const std::string eigen_dir = out_root + "/eigen";
	const std::string dir_3d = out_root + "/3d";

	if (rank == 0)
	{
		EnsureDirectory(ports_dir);
		EnsureDirectory(eigen_dir);
		EnsureDirectory(dir_3d);
		std::cout << "\n=== Part-filled S-param: εr={"
		          << cfg.eps1 << ", " << cfg.eps2 << "} ===\n"
		          << "a x b x L = " << wg_a << " x " << wg_b << " x "
		          << wg_L << " m, slab = " << slab_thickness << " m\n"
		          << "output: " << out_root << std::endl;
	}
	MPI_Barrier(comm);

	Mesh mesh = cfg.use_homogeneous_mesh
		? WaveguideMeshTet(size, step)
		: PartiallyFilledWaveguideMesh(size, step, slab_thickness);
	if (cfg.use_homogeneous_mesh)
	{
		WaveguideBoundsMarkup(mesh);
	}

	std::map<int, mfem::Mesh> extracted = ExtractPortMeshes(mesh);
	ASSERT_TRUE(extracted.count(1));
	ASSERT_TRUE(extracted.count(2));

	if (!cfg.use_homogeneous_mesh)
	{
		EXPECT_GT(CountMaterialTris(extracted.at(1), 1), 0);
		EXPECT_GT(CountMaterialTris(extracted.at(1), 2), 0);
		EXPECT_GT(CountMaterialTris(extracted.at(2), 1), 0);
		EXPECT_GT(CountMaterialTris(extracted.at(2), 2), 0);
	}

	const std::string port_path[2] =
	{
		ports_dir + "/port1.mesh",
		ports_dir + "/port2.mesh"
	};
	if (rank == 0)
	{
		SaveMeshMFEM(extracted.at(1), port_path[0]);
		SaveMeshMFEM(extracted.at(2), port_path[1]);
	}
	MPI_Barrier(comm);

	{
		Mesh check1(port_path[0].c_str());
		Mesh check2(port_path[1].c_str());
		EXPECT_GT(check1.GetNE(), 0);
		EXPECT_GT(check2.GetNE(), 0);
	}

	ParMesh *pmesh = new ParMesh(comm, mesh);

	FiniteElementCollection *fec3 =
		new ND_FECollection(order, pmesh->Dimension());
	ParFiniteElementSpace *fespace =
		new ParFiniteElementSpace(pmesh, fec3);

	auto standalone_mesh1 = std::make_unique<Mesh>(port_path[0].c_str());
	auto standalone_mesh2 = std::make_unique<Mesh>(port_path[1].c_str());
	auto standalone_port1 =
		std::make_unique<ParMesh>(comm, *standalone_mesh1);
	auto standalone_port2 =
		std::make_unique<ParMesh>(comm, *standalone_mesh2);
	ND_FECollection standalone_nd_collection(order, 2);
	H1_FECollection standalone_h1_collection(order, 2);
	ParFiniteElementSpace standalone_nd1
	(
		standalone_port1.get(), &standalone_nd_collection
	);
	ParFiniteElementSpace standalone_nd2
	(
		standalone_port2.get(), &standalone_nd_collection
	);
	ParFiniteElementSpace standalone_h1_1
	(
		standalone_port1.get(), &standalone_h1_collection
	);
	ParFiniteElementSpace standalone_h1_2
	(
		standalone_port2.get(), &standalone_h1_collection
	);
	auto pairing1 = PairPortFaces(*pmesh, *standalone_port1, 1);
	auto pairing2 = PairPortFaces(*pmesh, *standalone_port2, 2);

	if (rank == 0)
	{
		std::cout << "3D mesh DOFs: " << fespace->GlobalTrueVSize()
		          << std::endl;
	}

	mfem::Vector eps_vals(2);
	eps_vals[0] = cfg.eps1;
	eps_vals[1] = cfg.eps2;
	mfem::PWConstCoefficient epsr_vol(eps_vals);
	mfem::ConstantCoefficient epsr_air(1.0);

	const double MU0 = 4.0 * M_PI * 1e-7;
	const double EPSILON0 = 8.854187817e-12;
	const double K0_TE10 = 2.0 * M_PI * std::sqrt(MU0 * EPSILON0);
	const double kc2_ana = M_PI * M_PI / (wg_a * wg_a);

	std::vector<double> freqs = LinspaceFreqs
	(
		cfg.freq_start, cfg.freq_end, cfg.freq_step
	);

	std::string csv_path = out_root + "/sparam_results.csv";
	std::ofstream csv(csv_path);
	csv << "freq_GHz,"
	    << "S11_real,S11_imag,"
	    << "S12_real,S12_imag,"
	    << "S21_real,S21_imag,"
	    << "S22_real,S22_imag,"
	    << "alpha1,alpha2,beta1,beta2\n";

	std::string baseline_path =
		std::string(TEST_SOURCE_DIR) +
		"/../rectangular_waveguide_te10_sweep/WR90_sparam_results.csv";
	auto baseline = LoadBaselineMagnitudes(baseline_path);
	if (rank == 0 && cfg.compare_te10 && baseline.empty())
	{
		std::cout << "WARNING: baseline CSV not loaded from "
		          << baseline_path << std::endl;
	}

	int cycle = 0;
	for (double freq : freqs)
	{
		double k0 = homogeneous_air
			? freq * K0_TE10
			: FreeSpaceK0(freq);
		const std::string ftag = FrequencyTag(freq);

		ParGridFunction mode_r_3d[2] =
		{
			ParGridFunction(fespace), ParGridFunction(fespace)
		};
		ParGridFunction mode_i_3d[2] =
		{
			ParGridFunction(fespace), ParGridFunction(fespace)
		};
		double beta_port[2] = {0.0, 0.0};
		auto gamma_port = std::array<std::complex<double>, 2>{};
		auto port_modes = std::array<std::unique_ptr<PortModeResult>, 2>{};

		for (int ip = 0; ip < 2; ip++)
		{
			const int port_attr = ip + 1;
			ParMesh &port_mesh = ip == 0
				? *standalone_port1 : *standalone_port2;
			ParFiniteElementSpace &fes_port = ip == 0
				? standalone_nd1 : standalone_nd2;
			ParFiniteElementSpace &fes_h1 = ip == 0
				? standalone_h1_1 : standalone_h1_2;

			mfem::Vector eps_port(2);
			eps_port[0] = cfg.eps1;
			eps_port[1] = cfg.eps2;
			mfem::PWConstCoefficient epsr_port(eps_port);

			PortModeResult pm;
			bool ok = false;
			if (homogeneous_air)
			{
				ok = SolvePortModesCutoff
				(
					pm, freq, nev, buffer, kc2_ana, 1.0, tanloss,
					wg_a, fes_port, port_mesh
				);
				beta_port[ip] = k0 * k0 > pm.kc2
					? std::sqrt(k0 * k0 - pm.kc2) : 0.0;
				gamma_port[ip] = k0 * k0 > pm.kc2
					? std::complex<double>{0.0, beta_port[ip]}
					: std::complex<double>{std::sqrt(pm.kc2 - k0 * k0), 0.0};
			}
			else
			{
				const double effective_epsilon =
					0.5 * (cfg.eps1 + cfg.eps2);
				const double lambda_guess = kc2_ana -
					k0 * k0 * effective_epsilon;
				const double propagation_guess = lambda_guess <= 0.0
					? std::sqrt(-lambda_guess) : -std::sqrt(lambda_guess);
				ok = SolveDominantPortMode
				(
					pm, freq, nev, buffer, propagation_guess, epsr_port,
					fes_port, fes_h1, port_mesh
				);
				beta_port[ip] = pm.beta.real();
				gamma_port[ip] =
					{std::abs(pm.beta.imag()), pm.beta.real()};
			}
			ASSERT_TRUE(ok) << "no Mode 1 at f=" << freq
			                << " on port " << port_attr;

			if (homogeneous_air)
			{
				AlignPortModePhase(*pm.e_r, *pm.e_i, port_mesh);
			}

			SavePortModeResult
			(
				eigen_dir + "/" + ftag + "/port" +
					std::to_string(port_attr),
				pm, port_mesh, cycle, freq, order, true
			);

			ModeTo3D
			(
				*pmesh, *fespace, port_mesh, fes_port,
				ip == 0 ? pairing1 : pairing2, *pm.e_r, *pm.e_i,
				mode_r_3d[ip], mode_i_3d[ip]
			);
			port_modes[ip] =
				std::make_unique<PortModeResult>(std::move(pm));
		}

		const bool propagating = beta_port[0] / k0 > 1e-5 &&
			beta_port[1] / k0 > 1e-5;

		std::complex<double> S[2][2];

		for (int id = 0; id < 2; id++)
		{
			const int drive_attr = id + 1;
			const int abc_attr = 2 - id;
			const auto gamma_abc = gamma_port[1 - id];

			DriveResult drive;
			if (homogeneous_air)
			{
				SolveDriven3D
				(
					drive, *fespace, *pmesh, k0, 1.0, gamma_abc,
					drive_attr, abc_attr, mode_r_3d[id],
					mode_i_3d[id], 3, false
				);
			}
			else
			{
				SolveDriven3D
				(
					drive, *fespace, *pmesh, k0, epsr_vol, gamma_abc,
					drive_attr, abc_attr, mode_r_3d[id],
					mode_i_3d[id], 3, true
				);
			}

			ParGridFunction trace1_r(&standalone_nd1);
			ParGridFunction trace1_i(&standalone_nd1);
			ParGridFunction trace2_r(&standalone_nd2);
			ParGridFunction trace2_i(&standalone_nd2);
			ModeFrom3D
			(
				*pmesh, *fespace, *standalone_port1, standalone_nd1,
				pairing1, *drive.e_r, *drive.e_i, trace1_r, trace1_i
			);
			ModeFrom3D
			(
				*pmesh, *fespace, *standalone_port2, standalone_nd2,
				pairing2, *drive.e_r, *drive.e_i, trace2_r, trace2_i
			);
			std::complex<double> amp1 = ProjectOnPortMode
			(
				trace1_r, trace1_i, *port_modes[0]->e_r,
				*port_modes[0]->e_i, standalone_nd1, *standalone_port1
			);
			std::complex<double> amp2 = ProjectOnPortMode
			(
				trace2_r, trace2_i, *port_modes[1]->e_r,
				*port_modes[1]->e_i, standalone_nd2, *standalone_port2
			);

			if (drive_attr == 1)
			{
				S[0][0] = amp1 - 1.0;
				S[1][0] = amp2;
			}
			else
			{
				S[1][1] = amp2 - 1.0;
				S[0][1] = amp1;
			}

			SaveDriveResult
			(
				dir_3d + "/" + ftag + "/drive" +
					std::to_string(drive_attr),
				drive, *pmesh, cycle, freq, order, true
			);
		}

		std::complex<double> S11 = S[0][0];
		std::complex<double> S21 = S[1][0];
		std::complex<double> S12 = S[0][1];
		std::complex<double> S22 = S[1][1];

		double row1_power = std::norm(S11) + std::norm(S12);
		double row2_power = std::norm(S21) + std::norm(S22);
		double column1_power = std::norm(S11) + std::norm(S21);
		double column2_power = std::norm(S12) + std::norm(S22);
		double recip_mag = std::abs(std::abs(S21) - std::abs(S12));
		if (rank == 0)
		{
			std::cout << "f=" << freq / 1e9 << " GHz"
			          << "  α1=" << gamma_port[0].real()
			          << "  α2=" << gamma_port[1].real()
			          << "  β1=" << beta_port[0]
			          << "  β2=" << beta_port[1]
			          << "  |S11|=" << std::abs(S11)
			          << "  |S21|=" << std::abs(S21)
			          << "  row1=" << row1_power
			          << "  row2=" << row2_power
			          << "  ||S21|-|S12||=" << recip_mag << "\n";
		}

		if (homogeneous_air && !propagating)
		{
			const double decay = std::exp(-gamma_port[0].real() * wg_L);
			EXPECT_NEAR(std::abs(S21), decay, 0.03)
				<< "evanescent |S21| at " << freq / 1e9 << " GHz"
				<< " e^{-alpha L}=" << decay;
			EXPECT_NEAR(std::abs(S12), decay, 0.03)
				<< "evanescent |S12| at " << freq / 1e9 << " GHz";
			EXPECT_LE(column1_power, 1.0 + 0.05)
				<< "passivity below cutoff at " << freq / 1e9 << " GHz";
			EXPECT_LE(column2_power, 1.0 + 0.05)
				<< "passivity below cutoff at " << freq / 1e9 << " GHz";
		}

		if (homogeneous_air && propagating)
		{
			const double phase_err = std::remainder
			(
				std::arg(S21) + gamma_port[0].imag() * wg_L, 2.0 * M_PI
			);
			const double sheet = std::abs
			(
				std::remainder(2.0 * gamma_port[0].imag() * wg_L, 2.0 * M_PI)
			);
			if (sheet > 1.0)
			{
				EXPECT_NEAR(phase_err, 0.0, 0.15)
					<< "arg(S21)+beta*L at " << freq / 1e9 << " GHz";
			}
			if (rank == 0)
			{
				std::cout << "  phase_err=" << phase_err << "\n";
			}
		}

		if (propagating)
		{
			EXPECT_NEAR(row1_power, 1.0, 0.08)
				<< "row 1 power at f=" << freq / 1e9 << " GHz";
			EXPECT_NEAR(row2_power, 1.0, 0.08)
				<< "row 2 power at f=" << freq / 1e9 << " GHz";
			EXPECT_NEAR(column1_power, 1.0, 0.08)
				<< "column 1 power at f=" << freq / 1e9 << " GHz";
			EXPECT_NEAR(column2_power, 1.0, 0.08)
				<< "column 2 power at f=" << freq / 1e9 << " GHz";
			EXPECT_NEAR(recip_mag, 0.0, 0.08)
				<< "reciprocity |S| at f=" << freq / 1e9 << " GHz";
		}

		if (cfg.compare_te10 && propagating)
		{
			int key = (int)std::lround((freq / 1e9) * 100.0);
			auto it = baseline.find(key);
			if (it != baseline.end())
			{
				const BaselineRow &bl = it->second;
				EXPECT_NEAR(std::abs(S11), bl.s11, 0.05)
					<< " |S11| vs te10_sweep @ " << freq / 1e9 << " GHz";
				EXPECT_NEAR(std::abs(S21), bl.s21, 0.05)
					<< " |S21| vs te10_sweep @ " << freq / 1e9 << " GHz";
				EXPECT_NEAR(std::abs(S12), bl.s12, 0.05)
					<< " |S12| vs te10_sweep @ " << freq / 1e9 << " GHz";
				EXPECT_NEAR(std::abs(S22), bl.s22, 0.05)
					<< " |S22| vs te10_sweep @ " << freq / 1e9 << " GHz";
			}
		}

		if (cfg.compare_openparem && propagating)
		{
			auto deg = [](std::complex<double> z)
			{
				return std::arg(z) * 180.0 / M_PI;
			};
			if (std::abs(freq - 9e9) < 1.0)
			{
				EXPECT_LT(std::abs(S11), 0.15) << "|S11| OpenParEM3D 9 GHz";
				EXPECT_NEAR(std::abs(S21), 1.0, 0.08)
					<< "|S21| OpenParEM3D 9 GHz";
				EXPECT_NEAR(deg(S21), 84.4711144799886, 20.0)
					<< "arg(S21) OpenParEM3D 9 GHz";
			}
			if (std::abs(freq - 11e9) < 1.0)
			{
				EXPECT_LT(std::abs(S11), 0.15) << "|S11| OpenParEM3D 11 GHz";
				EXPECT_NEAR(std::abs(S21), 1.0, 0.08)
					<< "|S21| OpenParEM3D 11 GHz";
				EXPECT_NEAR(deg(S21), 25.4540281402498, 20.0)
					<< "arg(S21) OpenParEM3D 11 GHz";
			}
		}

		csv << freq / 1e9 << ","
		    << S11.real() << "," << S11.imag() << ","
		    << S12.real() << "," << S12.imag() << ","
		    << S21.real() << "," << S21.imag() << ","
		    << S22.real() << "," << S22.imag() << ","
		    << gamma_port[0].real() << "," << gamma_port[1].real() << ","
		    << beta_port[0] << "," << beta_port[1] << "\n";

		++cycle;
	}

	csv.close();

	if (rank == 0)
	{
		std::cout << "Saved " << csv_path << std::endl;
		std::string cmd = "python3 " TEST_SCRIPTS_DIR
			"/plot_sparam.py " + csv_path;
		std::system(cmd.c_str());
	}

	delete fespace;
	delete fec3;
	delete pmesh;
}

} // namespace

/*****************************************************************************/

TEST(Sparam, PartFilledWaveguide_AirEquivalent_Sweep)
{
	SweepConfig cfg;
	cfg.wg_a = 0.02286;
	cfg.wg_b = 0.01016;
	cfg.wg_L = 0.04;
	cfg.slab_thickness = 0.00508;
	cfg.step = {0.002, 0.002, 0.002};
	cfg.freq_start = 4e9;
	cfg.freq_end = 15e9;
	cfg.freq_step = 0.25e9;
	cfg.eps1 = 1.0;
	cfg.eps2 = 1.0;
	cfg.out_name = "output_air";
	cfg.compare_te10 = true;
	cfg.use_homogeneous_mesh = true;
	cfg.mode_count = 1;
	RunPartFilledSweep(cfg);
}

/*****************************************************************************/

TEST(Sparam, PartFilledWaveguide_SlabDielectric_Sweep)
{
	SweepConfig cfg;
	cfg.wg_a = 0.02;
	cfg.wg_b = 0.009;
	cfg.wg_L = 0.1;
	cfg.slab_thickness = 0.0045;
	cfg.step = {0.001, 0.0005, 0.002};
	cfg.freq_start = 4e9;
	cfg.freq_end = 15e9;
	cfg.freq_step = 1e9;
	cfg.eps1 = 2.45;
	cfg.eps2 = 1.0;
	cfg.out_name = "output_slab";
	cfg.compare_openparem = true;
	cfg.use_homogeneous_mesh = false;
	cfg.mode_count = 1;
	RunPartFilledSweep(cfg);
}

/*****************************************************************************/

TEST(Sparam, RunPartFilledClone)
{
	MPI_Comm comm = MPI_COMM_WORLD;
	int rank;
	MPI_Comm_rank(comm, &rank);

	const int order = 3;
	const int nev = 5;
	const int buffer = 10;

	const double wg_a = 0.02;
	const double wg_b = 0.009;
	const double wg_L = 0.04;
	const double slab_thickness = 0.0045;
	const double eps1 = 2.45;
	const double eps2 = 1.0;

	const std::array<double, 3> size = {wg_a, wg_b, wg_L};
	const std::array<double, 3> step = {0.0005, 0.0005, 0.002};

	const std::string out_root =
		std::string(TEST_SOURCE_DIR) + "/output_clone";
	const std::string eigen_dir = out_root + "/eigen";

	if (rank == 0)
	{
		EnsureDirectory(out_root);
		EnsureDirectory(eigen_dir);
		std::cout << "\n=== RunPartFilledClone: OpenParEM2D PartFilled ===\n"
		          << "a x b = " << wg_a << " x " << wg_b
		          << " m, slab = " << slab_thickness << " m\n"
		          << "epsr = {" << eps1 << ", " << eps2 << "}\n"
		          << "mixed ND+H1, modes=" << nev
		          << ", buffer=" << buffer << "\n";
	}
	MPI_Barrier(comm);

	Mesh volume = PartiallyFilledWaveguideMesh(size, step, slab_thickness);
	std::map<int, Mesh> extracted = ExtractPortMeshes(volume);
	ASSERT_TRUE(extracted.count(1));
	EXPECT_GT(CountMaterialTris(extracted.at(1), 1), 0);
	EXPECT_GT(CountMaterialTris(extracted.at(1), 2), 0);

	const std::string port_path = out_root + "/port1.mesh";
	if (rank == 0)
	{
		SaveMeshMFEM(extracted.at(1), port_path);
	}
	MPI_Barrier(comm);

	Mesh port_serial(port_path.c_str());
	ParMesh port(comm, port_serial);

	ND_FECollection fec_nd(order, 2);
	H1_FECollection fec_h1(order, 2);
	ParFiniteElementSpace fes_nd(&port, &fec_nd);
	ParFiniteElementSpace fes_h1(&port, &fec_h1);

	mfem::Vector eps_port(2);
	eps_port[0] = eps1;
	eps_port[1] = eps2;
	mfem::PWConstCoefficient epsr_port(eps_port);

	const double z_port = port.GetVertex(0)[2];
	const double x_pt1 = 0.009 - wg_a / 2.0;
	const double y_pt1 = 0.003 - wg_b / 2.0;
	const double x_pt2 = 0.004 - wg_a / 2.0;
	const double y_pt2 = 0.002 - wg_b / 2.0;
	const double emag1_ref = 1.00119087971673;
	const double emag2_ref = 0.671868028141062;

	if (rank == 0)
	{
		std::cout << "port DOFs ND=" << fes_nd.GlobalTrueVSize()
		          << " H1=" << fes_h1.GlobalTrueVSize() << std::endl;
	}

	std::vector<double> freqs = LinspaceFreqs(9e9, 10e9, 1e9);

	std::string csv_path = out_root + "/PartFilled_results.csv";
	std::ofstream csv(csv_path);
	csv << "# freq_GHz,mode,beta,beta_over_k0,alpha,Emag_pt1,Emag_pt2\n";

	int cycle = 0;
	for (double freq : freqs)
	{
		double k0 = FreeSpaceK0(freq);
		double beta_guess = HarringtonBetaOverK0(freq) * k0;

		std::vector<std::complex<double>> kz;
		std::vector<PetscParVector*> space;
		std::vector<PetscParVector*> ez_space;
		PatternAnalysisMixed
		(
			kz, nev, buffer, beta_guess, freq, epsr_port, space,
			fes_nd, fes_h1, port, &ez_space
		);

		int idx = PickNearestBetaMode(kz, beta_guess);
		if (idx < 0) idx = PickFundamentalMode(kz);
		ASSERT_TRUE(idx >= 0) << "no mixed mode at f=" << freq;

		if (rank == 0)
		{
			std::cout << "f=" << freq / 1e9 << " GHz  modes:\n";
			for (int i = 0; i < (int)kz.size(); i++)
			{
				std::cout << "  [" << i << "] beta=" << kz[i].real()
				          << "  alpha=" << kz[i].imag()
				          << "  beta/k0=" << kz[i].real() / k0;
				if (i == idx) std::cout << "  *dominant";
				std::cout << "\n";
			}
		}

		for (int i = 0; i < (int)kz.size(); i++)
		{
			csv << freq / 1e9 << "," << i << ","
			    << kz[i].real() << "," << kz[i].real() / k0 << ","
			    << kz[i].imag() << ",,";
			if (i == idx)
			{
				csv << "# dominant";
			}
			csv << "\n";
		}

		ParGridFunction e_r(&fes_nd);
		ParGridFunction e_i(&fes_nd);
		ParGridFunction ez_r(&fes_h1);
		ParGridFunction ez_i(&fes_h1);
		e_r = 0.0;
		e_i = 0.0;
		ez_r = 0.0;
		ez_i = 0.0;
		ExtractModeFromEigenvector(fes_nd, space[idx], e_r, e_i);
		ExtractModeFromEigenvector(fes_h1, ez_space[idx], ez_r, ez_i);

		double mag1 = PortTotalFieldMag
		(
			e_r, e_i, ez_r, ez_i, port, x_pt1, y_pt1, z_port
		);
		double mag2 = PortTotalFieldMag
		(
			e_r, e_i, ez_r, ez_i, port, x_pt2, y_pt2, z_port
		);
		double ratio = (mag1 > 0.0) ? mag2 / mag1 : 0.0;
		double ratio_ref = emag2_ref / emag1_ref;

		const std::string mode_dir =
			eigen_dir + "/" + FrequencyTag(freq);
		EnsureDirectory(mode_dir);
		SaveGridFunctionMFEM(e_r, mode_dir + "/Et_real.gf");
		SaveGridFunctionMFEM(e_i, mode_dir + "/Et_imag.gf");
		SaveGridFunctionMFEM(ez_r, mode_dir + "/Ez_real.gf");
		SaveGridFunctionMFEM(ez_i, mode_dir + "/Ez_imag.gf");

		L2_FECollection fec_l2(0, 2);
		ParFiniteElementSpace fes_l2(&port, &fec_l2);
		ParGridFunction material(&fes_l2);
		for (int e = 0; e < port.GetNE(); e++)
		{
			material(e) = port.GetAttribute(e);
		}
		ParaViewDataCollection fields("OpenParEM2D_fields", &port);
		fields.SetPrefixPath(mode_dir + "/paraview");
		fields.SetHighOrderOutput(true);
		fields.SetLevelsOfDetail(order);
		fields.SetDataFormat(VTKFormat::BINARY);
		fields.SetCycle(cycle);
		fields.SetTime(freq / 1e9);
		fields.RegisterField("Et_real", &e_r);
		fields.RegisterField("Et_imag", &e_i);
		fields.RegisterField("Ez_real", &ez_r);
		fields.RegisterField("Ez_imag", &ez_i);
		fields.RegisterField("material", &material);
		fields.Save();

		std::ofstream meta_extra
		(
			mode_dir + "/openparem.txt"
		);
		meta_extra << std::setprecision(16);
		meta_extra << "source OpenParEM2D PartFilled / Harrington\n";
		meta_extra << "epsr1 " << eps1 << "\n";
		meta_extra << "epsr2 " << eps2 << "\n";
		meta_extra << "width " << wg_a << "\n";
		meta_extra << "height " << wg_b << "\n";
		meta_extra << "slab " << slab_thickness << "\n";
		meta_extra << "k0 " << k0 << "\n";
		meta_extra << "beta " << kz[idx].real() << "\n";
		meta_extra << "alpha " << kz[idx].imag() << "\n";
		meta_extra << "beta_over_k0 " << kz[idx].real() / k0 << "\n";
		meta_extra << "field.point 0.009 0.003 Emag " << mag1 << "\n";
		meta_extra << "field.point 0.004 0.002 Emag " << mag2 << "\n";
		meta_extra << "Emag_ratio " << ratio << "\n";
		meta_extra << "Emag_ratio_ref " << ratio_ref << "\n";

		if (rank == 0)
		{
			std::cout << "  |Et|(0.009,0.003)=" << mag1
			          << "  |Et|(0.004,0.002)=" << mag2
			          << "  ratio=" << ratio
			          << " (ref " << ratio_ref << ")\n";
		}

		const double bk = kz[idx].real() / k0;
		if (std::abs(freq - 9e9) < 1.0)
		{
			EXPECT_NEAR(bk, 0.92086938922494, 0.04)
				<< "β/k0 vs OpenParEM2D @ 9 GHz";
			EXPECT_NEAR(std::abs(kz[idx].imag()), 0.0, 1.0)
				<< "alpha @ 9 GHz";
			if (mag1 > 0.0)
			{
				EXPECT_NEAR(ratio, ratio_ref, 0.15)
					<< "Emag ratio vs OpenParEM2D @ 9 GHz";
			}
		}
		if (std::abs(freq - 10e9) < 1.0)
		{
			EXPECT_NEAR(bk, 1.00607466939121, 0.04)
				<< "β/k0 vs OpenParEM2D @ 10 GHz";
			EXPECT_NEAR(std::abs(kz[idx].imag()), 0.0, 1.0)
				<< "alpha @ 10 GHz";
			if (mag1 > 0.0)
			{
				EXPECT_NEAR(ratio, ratio_ref, 0.15)
					<< "Emag ratio vs OpenParEM2D @ 10 GHz";
			}
		}

		for (auto *v : space) delete v;
		for (auto *v : ez_space) delete v;
		++cycle;
	}

	csv.close();
	if (rank == 0)
	{
		std::cout << "Saved " << csv_path << std::endl;
	}
}

/*****************************************************************************/

int main(int argc, char** argv)
{
	MPI_Init(&argc, &argv);
	Hypre::Init();
	MFEMInitializeSlepc();

	::testing::InitGoogleTest(&argc, argv);
	int result = RUN_ALL_TESTS();

	MFEMFinalizeSlepc();
	MPI_Finalize();
	return result;
}

/*****************************************************************************/
