// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "chem_coast_range_detail.hpp"
#include <array>
#include <filesystem>
#include <map>
#include <string>
#include <variant>
#include <vector>

namespace hundun::detail {

// A separate stream override keeps the original mechanism directory names.
struct CoastFuel {
  std::string basis;
  std::map<std::string,double> composition;
};

// Shared mixing controls in the research LES archives. The scalar
// mixing switch in the main deck is a preview for this family only.
struct SharedInput {
  enum Kind { none, jet, paired, bluff };
  Kind kind{none};
  int first{},refine{1},seed{},snapshot{},rounds{3};
  float dt{};
  double start_time{};
  bool tcr{};
  explicit operator bool() const {return kind!=none;}
};

// Analytical, zero-time initial conditions. Distances are metres, T is K.
// Paired streams use the inlet composition at the two specified radii.
struct CoastInitial {
  double center{},radius{},width{},temperature{},phi{};
  double lean{},rich{},sign{},consumed{};
  std::string fuel,progress;
};

struct CoastCase {
  SharedInput shared;
  CoastActivation activation;
  CoastInitial initial;
  // An archive supplies time levels. Fresh starts use the deck clock.
  std::filesystem::path input, root, runtime, decomp, restart, fuel, boundary, ibm, vtk, geometry;
  bool json{};
  std::string parameters;  // Typed main-deck values in solver consumption order.
  int ranks{}, blocks_x{}, blocks_z{};
  std::array<int,3> grid{};
  std::array<int,8> seed{};

  // Paths relative to the caller's output root. Restart input may be read-only.
  std::filesystem::path restart_out, stats_out, log_dir, info_dir, screen_file;
  bool read_restart{}, write_restart{}, read_pdf{}, write_pdf{};
  bool rank_info{}, parallel_info{}, performance_monitor{}, debug_mode{};
  bool debug_hooks{}, debug_io{}, debug_boundary{}, debug_ibm{}, debug_spray{};
  bool turbstat{}, turbread{}, phase_averaging{}, restart_phase_averaging{};
  int statistics_start_step{}, nskip{}, probe_step{};
  float frequency{}, start_time{};
  bool probe{}, spark{}, hot_seed{}, outlet_relaxation{};
  std::vector<std::array<double,3>> probes;
  bool read_probes{};
  float y_start{}, y_full{}, strength{};

  // lstep counts additional accepted steps. tlast in seconds, texec in hours.
  int lstep{}, itnum{}, stepsave{}, stepplot{};
  float tlast{}, texec{}, cflmin{}, cflmax{}, cfl_ok{};
  bool time_step_cap_enabled{};
  float time_step_max{}, time_step_growth_limit{};
  // Imported for reporting only. No artificial Mach clipping on this path.
  bool mach_velocity_limit_enabled{};
  float mach_velocity_limit{}, high_mach_tvd_threshold{};

  // SI units. Retain the original six transport controls and PDF control.
  float pressure{}, rhoair{}, rhojet{}, visco{}, sigma{}, length{}, cs0{};
  std::array<int,7> icycl{};
  std::array<float,7> tol{};
  std::string sgs_viscosity, pressure_solver_backend, pressure_solver_fallback;
  int pressure_solver_report_frequency{};
  bool form{}, load_bal{}, restart_regrid_replace_mesh{}, dyn_restart_stress{};
  double tcr_scale{}, tcr_da{}, tcr_weak{};
  bool compressible{}, burn{}, chemkin_format{}, pdf{}, noise_reduction{};
  bool read_heat_release_rate{}, radiate{}, ignite{};
  int fields{}, normal_mode{};
  bool wall_damping{}, export_decomp{}, validate_decomp_export{}, require_mesh_manifest_match{};
  float wall_target_cfl{}, wall_max_multiplier{};
  std::string fuel_name, mechanism, solver, species_output, mixing, cd_mode;
  CoastFuel feed;
  std::vector<std::string> species;
  std::string backend{"native"};
  float co2_content{}, h2_content{}, cd{};
  std::string acceleration, integrator, rhs_backend, jacobian_backend;
  int dvode_mf{}, vode_max_internal_steps{}, ode_detail_report_frequency{};
  bool dvode_fallback_mf22{};
  double vode_initial_step_fraction{};

  // Inactive model tuning and mesh-generation records kept for input audits.
  std::map<std::string,std::variant<bool,int,double,std::string>> inactive;
  std::map<std::string,std::string> mesh_options;

  bool spray() const noexcept {
    return !json && fuel_name=="kerosene" && mechanism=="4_step";
  }
  int target_step(int initial_step) const;
  bool save_due(int step, bool stop) const { return stop || (stepsave>0 && step%stepsave==0); }
  bool plot_due(int step, bool stop) const { return stop || (stepplot>0 && step%stepplot==0); }
  // Zero-based slots u,v,w,dp,Z,h, then the auxiliary and physical PDF fields.
  int cycles(int slot) const;
  float tolerance(int slot) const;
};

struct CaseSource {
  enum Kind { product, deck, partitions };
  std::filesystem::path input;
  Kind kind{product};
};
CaseSource case_source(const std::filesystem::path& root);

// These calls are rank local. The caller agrees on success and run controls
// before any collective mesh operation. Input errors include a field or record.
bool is_coast_json(const std::filesystem::path& file);
CoastCase read_coast_input(const std::filesystem::path& input);

}  // namespace hundun::detail
