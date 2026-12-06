/*! \file Project.hpp
*   \brief A YAML project plus the MFEM mesh it points at.
*/

#pragma once

#include "femem/model/impl/AttributeModel.hpp"
#include "femem/project/TerminalPaths.hpp"

#include <array>
#include <memory>
#include <string>
#include <vector>

namespace femem::project
{

/*****************************************************************************/

/*! \struct SolverOptions
*   \brief How the port eigenproblem is requested.
*/
struct SolverOptions
{
	std::string formulation = "mixed"; //!< "cutoff" or "mixed"
	int modes = 1; //!< requested modes
	int buffer = 5; //!< extra SLEPc pairs
	double target = 0.0; //!< shift target; kc^2 for cutoff
	double beta_guess = 0.0; //!< mixed shift, 0 selects smallest real
	std::string normalization = "field_l2"; //!< field_l2 or power
	bool legacy_scale = false; //!< divide Et by gamma, historical fields
};

/*****************************************************************************/

/*! \struct ScatteringCheck
*   \brief Windows on the two-port matrix. Unset fields are not tested.
*/
struct ScatteringCheck
{
	bool s11_max_set = false;
	double s11_max = 0.0;
	bool s22_max_set = false;
	double s22_max = 0.0;
	bool s21_min_set = false;
	double s21_min = 0.0;
	bool s21_max_set = false;
	double s21_max = 0.0;
	bool s12_min_set = false;
	double s12_min = 0.0;
	bool s12_max_set = false;
	double s12_max = 0.0;
	bool power_abs_tol_set = false;
	double power_abs_tol = 0.0; //!< ||S|^2 column - 1|
	bool row_power_abs_tol_set = false;
	double row_power_abs_tol = 0.0; //!< ||S|^2 row - 1|
	bool reciprocity_tol_set = false;
	double reciprocity_tol = 0.0; //!< ||S21| - |S12||
	bool power_max_set = false;
	double power_max = 0.0; //!< column power ceiling
	bool phase_tol_set = false;
	double phase_tol = 0.0; //!< |arg(S21) + beta L|
	bool phase_tol_separated_set = false;
	double phase_tol_separated = 0.0; //!< used when 2 beta L is away from 2 pi
	double sheet_separation = 1.0; //!< radians
	double above_hz = 0.0; //!< strict |S21| window starts here; 0 means always
	bool below_s21_decay_tol_set = false;
	double below_s21_decay_tol = 0.0;
	bool below_s11_max_set = false;
	double below_s11_max = 0.0;
};

/*****************************************************************************/

/*! \struct FrequencyCheck
*   \brief Extra windows that apply only at one frequency.
*/
struct FrequencyCheck
{
	double hz = 0.0;
	bool beta_over_k0_set = false;
	double beta_over_k0 = 0.0;
	double beta_over_k0_tol = 0.0;
	bool s21_deg_set = false;
	double s21_deg = 0.0;
	double s21_deg_tol = 0.0;
	bool s11_max_set = false;
	double s11_max = 0.0;
	bool s21_abs_tol_set = false;
	double s21_abs_tol = 0.0; //!< | |S21| - 1 |
	double beta_guess = 0.0; //!< overrides the solver guess at this frequency
};

/*****************************************************************************/

/*! \struct PortCheck
*   \brief Reference values for one port spectrum.
*/
struct PortCheck
{
	std::string port = "port1";
	int mode = 0; //!< index after tracking
	bool kc2_set = false;
	double kc2 = 0.0;
	double kc2_rel_tol = 0.0;
	bool rectangular_set = false;
	double width = 0.0; //!< a, metres
	double height = 0.0; //!< b, metres
	int rectangular_count = 1; //!< how many TEmn, ordered by kc^2
	double rectangular_kc2_rel_tol = 1.0e-5;
	bool zpv_rel_tol_set = false;
	double zpv_rel_tol = 0.0;
	double zpv_im_abs_tol = 1.0e-6;
	bool eps_eff_set = false;
	double eps_eff = 0.0;
	double eps_eff_rel_tol = 0.0;
	bool zpi_set = false;
	double zpi = 0.0;
	double zpi_rel_tol = 0.0;
	double zpi_im_rel_tol = 0.0;
	bool zpv_value_set = false;
	double zpv_value = 0.0;
	bool zvi_set = false;
	double zvi = 0.0;
	double z_rel_tol = 0.0;
	bool tem_coax_set = false;
	double inner_radius = 0.0;
	double outer_radius = 0.0;
	double beta_rel_tol = 1.0e-3;
	bool alpha_over_beta_set = false;
	double alpha_over_beta_max = 0.0;
	bool alpha_abs_set = false;
	double alpha_abs_max = 0.0;
	bool field_ratio_set = false;
	std::array<double, 3> field_a{};
	std::array<double, 3> field_b{};
	double field_ratio = 0.0;
	double field_ratio_tol = 0.0;
	std::vector<int> required_materials; //!< volume attributes that must meet this port
};

/*****************************************************************************/

/*! \struct Tm11Check
*   \brief Subspace fit of the degenerate TE11/TM11 pair.
*/
struct Tm11Check
{
	bool set = false;
	double width = 0.0;
	double height = 0.0;
	double residual_tol = 0.05;
	double beta_rel_tol = 1.0e-3;
	double kc2_rel_tol = 5.0e-3;
	int samples = 5;
};

/*****************************************************************************/

/*! \class Project
*   \brief Markup, mesh, and the checks a ctest target evaluates.
*/
class Project
{
	public:

	/*! \brief Load a project file. The mesh path is relative to the YAML file.
	*   \param path path to project.yaml
	*   \exception std::runtime_error when the file or the markup is invalid
	*/
	explicit Project(const std::string &path);

	const std::string &Name() const;
	const std::string &Directory() const;
	const mfem::Mesh &Mesh() const;
	model::AttributeModel &Model();
	int Order() const;
	int VolumeOrder() const;
	const std::vector<model::Frequency> &Frequencies() const;
	const std::vector<double> &FullwaveHz() const;
	const SolverOptions &Solver() const;
	const ScatteringCheck &Scattering() const;
	const std::vector<PortCheck> &PortChecks() const;
	const std::vector<FrequencyCheck> &FrequencyChecks() const;
	const Tm11Check &Tm11() const;
	const std::vector<TerminalSpec> &Terminals() const;
	const std::vector<NamedPathSpec> &PathSpecs() const;
	const PortFrame *FrameOverride(const std::string &port) const;

	private:

	std::string name;
	std::string directory;
	std::unique_ptr<mfem::Mesh> mesh;
	std::unique_ptr<model::AttributeModel> model;
	int order = 1;
	int volume_order = 0;
	std::vector<model::Frequency> frequencies;
	std::vector<double> fullwave_hz;
	SolverOptions solver;
	ScatteringCheck scattering;
	std::vector<PortCheck> port_checks;
	std::vector<FrequencyCheck> frequency_checks;
	Tm11Check tm11;
	std::vector<TerminalSpec> terminals;
	std::vector<NamedPathSpec> path_specs;
	std::vector<std::pair<std::string, PortFrame>> frame_overrides;
};

/*****************************************************************************/

} // namespace femem::project
