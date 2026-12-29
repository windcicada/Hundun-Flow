// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#pragma once

#include "data_ports.hpp"
#include "product.hpp"

#include <mpi.h>

#include <array>
#include <cstddef>
#include <filesystem>
#include <cstdint>
#include <optional>
#include <iosfwd>
#include <vector>

namespace hundun {
namespace spray { class Observer; }

struct CaseValidationReport {
  PlanFingerprint case_model{};
  PlanFingerprint product{};
  PlanSummary summary{};
};

// A fresh thermal/composition zone, indexed on the global base grid.
// [lower, upper) uses cell indices, pressure and velocity are inherited.
struct DriverInitialRegion {
  Int3 lower{}, upper{};
  double temperature{};
  std::vector<double> transported_scalars;
};

struct DriverInitialState {
  double pressure_reference{101325.0};
  double temperature{300.0};
  Real3 velocity{};
  // Species are mass fractions in [0,1] (including an admissible balance
  // species); passive scalars are finite signed quantities, not fractions.
  Span<const double> transported_scalars{};
  double start_time{};
  Span<const DriverInitialRegion> regions{};
  // Borrowed directory of a prepared SI gas field, used on a fresh start.
  const std::filesystem::path* gas_field_root{};
};

// Seed a uniform inlet composition when all prescribed inflows agree.
// Cases with distinct inlet compositions retain the explicit initial-state
// option (and the zero-independent-species default).
std::vector<double> initial_scalar_values(const ValidatedModel& model);

// Root-owned run.json input, expanded and broadcast before CLI parsing.
Status expand_run_arguments(MPI_Comm communicator, int argc, char** argv,
                            std::vector<std::string>& arguments,
                            std::string* root_case_inputs = nullptr) noexcept;

struct ApplicationRunOptions {
  // Paths must refer to the same logical shared inputs/run/checkpoint across
  // ranks; local mount spellings are not compared as raw bytes. At the cold
  // run entry, steps, intervals, restart/initial-state presence and recovery
  // policies must agree. time_limits are rank-local physical candidates.
  std::filesystem::path case_root;
  std::filesystem::path run_directory;
  std::filesystem::path source_root;
  std::filesystem::path restart_directory;
  // Explicit cold Sutherland -> Perry transfer; requires method-history rebuild.
  // Source case is revalidated and bound before any source checkpoint is read.
  std::filesystem::path restart_source_case;
  std::uint64_t steps{};
  // Stop at the first accepted time at or above this positive bound.
  double end_time{};
  std::uint64_t output_interval{1U};
  std::uint64_t restart_interval{1U};
  // Caller-supplied operator time scales. The application tightens convection
  // from the accepted state; remaining entries are NOT automatic physical
  // diffusion/acoustic estimates. Fixed-dt control ignores those five scales;
  // maximum_dt is a separate explicit ceiling and must accommodate a fixed step.
  LocalTimeLimits time_limits{1.0, 1.0, 1.0, 1.0, 1.0};
  RestartStorageCompatibility restart_storage_compatibility{
      RestartStorageCompatibility::strict};
  // Explicit consumer policy. Unknown history remains rejected by default;
  // rebuilding never relaxes source integrity or physical compatibility.
  RestartHistoryPolicy restart_history_policy{
      RestartHistoryPolicy::require_compatible};
  // Synchronous borrowed scalar values, in the frozen catalog order. Fresh
  // application evidence starts at t=0. Mutually exclusive with a restart.
  // If absent, consistent boundary hints/defaults are used, never last-wins.
  std::optional<DriverInitialState> initial_state{};
  // Compile-generated identity of the final CLI target. Empty means the
  // library core manifest for callers embedding ApplicationService.
  std::string_view target_build_manifest{};
  // Optional small committed-state ledger, independent of Visit output.
  // Zero preserves the historical application output behavior.
  std::uint64_t diagnostics_interval{};
  // Accepted-state summaries are independent of volumetric field output.
  std::uint64_t monitor_interval{1U};
  VisitFormat visit_format{VisitFormat::legacy_binary};
  // Optional MG phase observation, reported after the timed advance.
  bool observe_mg_cost{};
  // Original coupled spray archive only. Replay one step with daughters
  // preceding each rank's first depleted slot. Default restores all live drops.
  bool spray_prefix{};
  // Experimental four-field spray archive only. Control the odd noise
  // contribution to the volume moment without changing reactor inputs.
  bool spray_volume_control{};
  bool acoustic{};  // finite pressure storage for explicit COAST archive runs
  bool mean_outlet{};  // evolve the mean outlet characteristic for a single gas exit
  bool reuse_amg{};    // reuse one IJ hierarchy per acoustic gas or spray sweep
  bool use_cuda{};     // request single-rank CUDA transport and pressure storage
  bool radiation_outlet{}; // signed convected acoustic outlet, reference rebuilt each step
  bool resident_cuda{}; // explicit single-GPU resident JL4 path, exclusive with use_cuda
  bool isentropic_outlet{}; // CPU, local characteristic tangent with signed return flow
  bool conservative_pdf{}; // JL4 CPU, transport the physical PDF mean with the pressure flux
  std::string_view initial_field{}; // verified gas digest for managed start and resume
};

inline constexpr std::size_t kNumericalFailureMassFractionCapacity = 64U;

enum class NumericalFailureField : std::uint8_t {
  none,
  density,
  enthalpy,
  temperature,
  species,
  passive_scalar,
  pressure
};

enum class NumericalFailureContributor : std::uint8_t {
  none,
  density_predictor,
  conservative_history,
  accepted_advection,
  accepted_nonadvective,
  previous_advection,
  previous_nonadvective,
  thermodynamic_inversion,
  derived_state_lifecycle
};

enum class NumericalCellRegion : std::uint8_t {
  unknown, fluid, solid_placeholder
};

struct NumericalFailureContext {
  bool valid{};
  NumericalFailureField field{NumericalFailureField::none};
  NumericalFailureContributor first_bad_contributor{
      NumericalFailureContributor::none};
  FieldId field_id{};
  Status failure{};
  StageId stage{};
  std::uint64_t global_cell{};
  Int3 global_index{};
  std::int32_t rank{-1};
  std::uint64_t attempted_step{};
  std::uint64_t generation{};
  double time{};
  double target_time{};
  double dt_before{};
  BdfCoefficients method_before{};
  StepOrigin origin_before{StepOrigin::fresh_start};
  bool retry_proposed{};
  double dt_after{};
  BdfCoefficients method_after{};
  StepOrigin origin_after{StepOrigin::fresh_start};

  double failed_value{};
  double allowed_minimum{};
  double allowed_maximum{};
  double pressure_absolute{};
  double temperature_before{};
  double temperature_estimate{};
  double density_before{};
  double density_previous{};
  double density_predicted{};
  double enthalpy_before{};
  double enthalpy_previous{};
  double cp_before{};
  std::array<double, kNumericalFailureMassFractionCapacity> mass_fractions{};
  std::size_t mass_fraction_count{};
  bool mass_fractions_truncated{};
  RevisionToken enthalpy_accepted_revision{};
  RevisionToken enthalpy_previous_revision{};
  RevisionToken nonadvective_accepted_revision{};
  RevisionToken nonadvective_previous_revision{};
  RevisionToken mass_flux_accepted_revision{};
  RevisionToken mass_flux_previous_revision{};
  RevisionToken temperature_accepted_revision{};
  RevisionToken conductivity_revision{};
  RevisionToken velocity_gradient_revision{};
  RevisionToken effective_viscosity_revision{};
  bool physical_boundary_stencil{};
  bool mpi_boundary_stencil{};

  double mass_divergence_accepted{};
  double mass_divergence_previous{};
  double advection_accepted{};
  double advection_previous{};
  double nonadvective_accepted{};
  double nonadvective_previous{};
  double conservative_history_value{};
  double accepted_advection_delta{};
  double accepted_nonadvective_delta{};
  double previous_advection_delta{};
  double previous_nonadvective_delta{};
  double reconstructed_value{};

  double diffusion_accepted{};
  double pressure_work_accepted{};
  double viscous_dissipation_accepted{};
  double explicit_source_accepted{};
  double implicit_sink_accepted{};
  bool rate_breakdown_complete{};
  bool immersed_interface_cell{};

  bool face_envelope_checked{};
  bool face_envelope_valid{};
  double maximum_face_envelope_violation{};
  double selected_face_value{};
  double selected_donor_minimum{};
  double selected_donor_maximum{};
  double counterfactual_be_density{};
  double counterfactual_be_enthalpy{};
  bool counterfactual_be_admissible{};
  NumericalCellRegion runtime_region{NumericalCellRegion::unknown};
  ThermoInversionDiagnostic inversion{};
};

// The caller owns the existing MPI failure boundary and prints on root only.
// A failed log is secondary: this function never changes the numerical record.
Status write_numerical_failure(std::ostream& stream,
                               const NumericalFailureContext& failure) noexcept;

// Failure-visible record of the exact frozen-momentum continuity--energy
// globalization.  Samples already contain global residual norms; copying
// them into the step report adds no diagnostic collective or mutable alias.
struct PressureEnergyCandidateWorkReport {
  std::uint32_t baseline_evaluations{};
  std::uint32_t extrapolation_evaluations{};
  std::uint32_t ladder_evaluations{};
  std::uint32_t incomplete_evaluations{};
  std::uint32_t rejected_extrapolations{};
  // Local inclusive evaluation time, not a rank maximum or complete step time.
  std::uint64_t local_evaluation_nanoseconds{};
  // Disjoint inclusive subphases: state copy/revision, velocity/correction
  // halo, thermophysics, state halo/boundary/derived transport, flux,
  // certificate, residual assembly/audit, final equivalence/hash. Not pure
  // kernel costs.
  std::array<std::uint64_t, 8U> local_phase_nanoseconds{};
};

struct PressureEnergyExtrapolationReport {
  bool attempted{};
  bool complete{};
  bool selection_attempted{};
  bool selected{};
  double alpha{};
  Status evaluation_status{};
  Status selection_status{};
  PressureEnergyGlobalizationSample sample{};
};

struct PressureEnergyGlobalizationIterationReport {
  bool valid{};
  std::uint8_t corrector{};
  std::uint8_t refinement_iteration{};
  double maximum_absolute_pressure_correction{};
  double maximum_absolute_enthalpy_correction{};
  PressureEnergyGlobalizationSample baseline{};
  PressureEnergyGlobalizationSample selected{};
  bool jacobian_scope_valid{};
  PressureEnergyJacobianScope jacobian_scope{
      PressureEnergyJacobianScope::generic_algebraic_quasi_newton};
  PressureEnergyCandidateWorkReport work{};
  PressureEnergyExtrapolationReport extrapolation{};
};

inline constexpr std::size_t kPressureEnergyGlobalizationTrajectoryCapacity =
    2U + kPressureEnergyRefinementCapacity;

enum class PressureEnergySolveKind : std::uint8_t {
  pressure_continuity, diagonal_schur, spatial_schur
};

// Compact rank-local delta for one pressure/energy solve, including failed
// applies. The six cycle phases are disjoint subsets of apply_nanoseconds;
// communication and finest smoothing are nested, not additional costs.
// Disabled by default. Incomplete/saturated telemetry never rejects a solve.
struct MgSolveProfile {
  bool enabled{};
  bool complete{true};
  std::uint64_t attempts{}, successes{}, failures{};
  std::uint64_t apply_nanoseconds{}, reduction_nanoseconds{};
  std::uint64_t halo_wait_nanoseconds{}, halo_control_nanoseconds{};
  std::uint64_t halo_control_calls{};
  MgPhaseProfile pre_smooth{}, residual{}, restriction{}, prolongation{};
  MgPhaseProfile post_smooth{}, terminal{}, direct_mpi{};
  std::uint64_t finest_pre_smooth_nanoseconds{};
  std::uint64_t finest_post_smooth_nanoseconds{};
};

struct PressureEnergySolveObservation {
  std::uint8_t corrector{};
  std::uint8_t refinement{};
  PressureEnergySolveKind kind{PressureEnergySolveKind::pressure_continuity};
  bool invoked{};
  std::array<std::uint64_t, 3U> local_nanoseconds{};
  std::uint64_t mg_refill_nanoseconds{}, mg_copy_nanoseconds{};
  std::uint64_t structured_wait_nanoseconds{}, structured_control_nanoseconds{};
  MgSolveProfile mg_apply{};
  FgmresRecoveryObservation fgmres_recovery{};
};

struct PressureEnergyGlobalizationAttemptReport {
  bool valid{};
  std::uint8_t corrector{};
  // Occupied legacy candidate slots in the latest nonstationary loop:
  // an accepted extrapolation, or the final backtracking ladder. Not total
  // work.
  std::uint8_t sample_count{};
  std::uint8_t trajectory_count{};
  double maximum_absolute_pressure_correction{};
  double maximum_absolute_enthalpy_correction{};
  PressureEnergyGlobalizationSample baseline{};
  std::array<PressureEnergyGlobalizationSample,
             kPressureEnergyGlobalizationCandidateCount>
      candidates{};
  std::array<PressureEnergyGlobalizationIterationReport,
             kPressureEnergyGlobalizationTrajectoryCapacity>
      trajectory{};
  // Includes unsuccessful evaluations and all loops in this numerical attempt.
  // A subsequent time-step retry starts a new attempt report.
  PressureEnergyCandidateWorkReport work{};
  PressureEnergyCandidateWorkReport last_loop_work{};
  PressureEnergyExtrapolationReport last_extrapolation{};
  // Disjoint local preparation, Krylov solve, and close/enthalpy recovery.
  // Includes all C1/C2/refinement solves in this numerical attempt.
  std::array<std::uint64_t, 3U> local_solve_nanoseconds{};
  std::uint8_t solve_observation_count{};
  std::array<PressureEnergySolveObservation,
             kPressureEnergyGlobalizationTrajectoryCapacity> solve_observations{};
  std::array<Status, kPressureEnergyGlobalizationCandidateCount>
      candidate_evaluation_status{};
};

enum class ApplicationFailurePhase : std::uint8_t {
  none,
  advance,
  visit,
  screen,
  monitor,
  restart,
  resources,
  evidence,
  input,
  case_compile,
  product_compile,
  driver_create,
  initialize,
  restart_load,
  runtime_identity,
  time_control
};

struct StepAttemptFailure {
  Status failure{};
  StageId stage{};
  std::uint32_t attempt{};  // One-based; zero means no failed attempt occurred.
  double dt{};
};

// Immutable observation at the start of each numerical candidate. Attempts
// and coupling sweeps are one-based; previous_failure.attempt == 0 marks the
// first candidate. Proposal time/step still describe the accepted state.
struct DriverAttemptProgress {
  StepTime proposal{};
  std::uint32_t attempt{};
  std::uint32_t coupling_sweep{};
  StepAttemptFailure previous_failure{};
};

// Rank-local synchronous observation only: no MPI, driver reentry, or model
// mutation. The caller owns context throughout advance and reports observer
// errors after advance returns; the callback cannot alter commit/rollback.
struct DriverAttemptObserver {
  void* context{};
  void (*notify)(void*, const DriverAttemptProgress&) noexcept{};
};

struct StepCompletionReport {
  Status outcome{};  // Exactly the status returned by advance.
  // The controller/commit decision, before preserving a legacy attempt error
  // in the return value. For example minimum_dt (454) or retry capacity (455).
  // Both outcome and stop_reason are OK after an accepted retry.
  Status stop_reason{};
  StepAttemptFailure first_failure{};
  StepAttemptFailure last_failure{};
};

Status write_step_completion_failure(std::ostream& stream,
                                     const StepCompletionReport& completion) noexcept;

struct ApplicationRunReport {
  PlanFingerprint case_model{};
  PlanFingerprint product{};
  std::uint64_t accepted_steps{};
  double final_time{};
  StageId failed_stage{};
  std::uint32_t attempts{};
  Status failure{};
  ApplicationFailurePhase failure_phase{ApplicationFailurePhase::none};
  StepCompletionReport step_completion{};
  // First proposal in this advance; subsequent retry dt remains in the
  // numerical attempt diagnostics. Present even for a minimum-dt rejection.
  TimeProposalDiagnostic initial_time_proposal{};
  BdfCoefficients requested_bdf{};
  BdfCoefficients effective_bdf{};
  std::uint8_t thermophysical_predictor_calls{};
  bool temporal_method_fallback{};
  PisoAttemptReport piso{};
  MomentumPredictorLimiterReport momentum_predictor_limiter{};
  MomentumPredictorSolveReport momentum_predictor_solve{};
  NumericalFailureContext numerical_failure{};
  ThermophysicalPredictorDiagnostics thermophysical_predictor{};
  PressureEnergyGlobalizationAttemptReport pressure_energy_globalization{};
  std::uint64_t predictor_limiter_activations{};
  std::uint64_t predictor_low_order_transport_passes{};
  std::uint64_t predictor_low_order_halo_exchanges{};
  double minimum_predictor_theta{1.0};
  double maximum_advective_convective_cfl_out{};
  double maximum_advective_convective_cfl_abs{};
  double advective_convective_cfl_limit{};
  double maximum_committed_convective_cfl_out{};
  double maximum_committed_convective_cfl_abs{};
  double committed_convective_cfl_limit{};
  bool restart_storage_migrated{};
  PlanFingerprint restart_source_plan{};
  PlanFingerprint restart_source_schema{};
  // Local complete ApplicationService::run interval, including setup, output,
  // evidence, and cleanup. Not the legacy advance-only evidence step timer.
  std::uint64_t local_run_nanoseconds{};
  // Disjoint totals: setup, time control, advance, bookkeeping, Visit,
  // screen/monitor, restart, resource sampling, evidence encoding/writing.
  std::array<std::uint64_t, 9U> local_phase_nanoseconds{};
  IoFailureContext io_failure{};
  RestartWriteReport restart_output{};
  bool block_pressure{};  // total-energy block run with pressure correction
};

class ApplicationService {
 public:
  static Status validate(MPI_Comm communicator,
                         const std::filesystem::path& case_root,
                         CaseValidationReport& out) noexcept;
  static Status initialize_case_directory(
      const std::filesystem::path& output_directory) noexcept;
  static Status validate_run_directories(
      const std::filesystem::path& case_root,
      const std::filesystem::path& run_directory,
      const std::filesystem::path& source_root) noexcept;
  static Status run(MPI_Comm communicator,
                    const ApplicationRunOptions& options,
                    ApplicationRunReport& report) noexcept;
};

struct DriverResourceReport {
  std::uint64_t structured_exchanges{};
  std::uint64_t structured_messages{};
  std::uint64_t structured_bytes{};
  std::uint64_t ibm_exchanges{};
  std::uint64_t ibm_messages{};
  std::uint64_t ibm_bytes{};
  std::uint64_t reduction_collectives{};
  std::uint64_t predictor_blocking_collectives{};
  std::uint64_t reduction_nanoseconds{};
  std::uint64_t reduction_logical_bytes{};
  std::uint64_t reduction_tree_messages{};
  std::uint64_t mg_blocking_collectives{};
  std::uint64_t mg_collective_logical_bytes{};
  std::uint64_t linear_iterations{};
  std::uint64_t exact_numeric_refills{};
  std::uint64_t hierarchy_rebuilds{};
  std::uint64_t preconditioner_applications{};
  std::uint64_t structured_control_collectives{};
  std::uint64_t ibm_control_collectives{};
  std::uint64_t structured_wait_nanoseconds{}, structured_control_nanoseconds{};
};

inline constexpr std::size_t kDriverTimedStageCapacity = 10U;

struct DriverStageTiming {
  StageId stage{};
  std::uint64_t nanoseconds{};
};

struct PressureEnergyPerformanceTotals {
  // Fixed local payload reserved for the coupled Schur workspace.
  std::uint64_t owned_payload_bytes{};
  // Sums across ALL numerical attempts in this advance, including rejected
  // attempts. Last-attempt trajectories above remain a separate diagnostic.
  PressureEnergyCandidateWorkReport candidate{};
  std::array<std::uint64_t, 3U> solve_nanoseconds{};
  std::array<std::uint64_t, 3U> calls_by_kind{};
  std::array<std::array<std::uint64_t, 3U>, 3U> nanoseconds_by_kind{};
  // A apply, M apply, main Arnoldi dot, reduction, update (local partial costs).
  std::array<std::uint64_t, 5U> krylov_nanoseconds{};
  // Fixed diagnostic storage, never grows RSS. Overflow is explicit and makes
  // the detailed observation unusable for attribution, not a solver failure.
  struct Loop {
    std::uint32_t attempt{};
    std::uint32_t scalar_coupling_sweep{1U};
    bool target_species_evaluated{};
    // This sample improved an uncommitted guess on a provisional flux.
    bool provisional_species_guess{};
    bool accelerated_species_guess{};
    double initial_species_residual{};
    std::uint32_t scalar_remap_iterations{};
    double dt{};
    Status attempt_status{};
    PressureEnergySolveObservation solve{};
    LinearSolveResult linear{};
    PressureEnergyGlobalizationIterationReport globalization{};
  };
  std::array<Loop, 64U> loops{};
  std::uint32_t loop_count{}, dropped_loops{};
  // Disjoint final momentum assembly, terminal metrics, boundary ledger costs.
  std::array<std::uint64_t, 3U> final_audit_nanoseconds{};
};

// Same-state, same-final-flux observations, not additional acceptance
// tolerances. Momentum values are cell-integrated forces (N), energy values
// are powers (W). The total-equation defect is R_E + U.R_m - |U|^2 R_C/2;
// it is not the physical boundary total-energy balance (discrete product-rule
// defects must be measured separately).
struct DriverTerminalEquationReport {
  bool valid{};
  RevisionToken final_flux{};
  std::array<double, 3U> momentum_linf{};
  std::array<double, 3U> momentum_l1{};
  double continuity_signed{};
  double energy_signed{};
  double energy_l1{};
  double total_equation_defect{};
  double mass{};
  double internal_energy{};
  double kinetic_energy{};
  // Normalization: |R_m|/(a0*rho*V*U_rms), U_rms=sqrt(2*K/M).
  // A temporal inertial-force reference, NOT a convergence gate/backward error.
  bool momentum_normalization_valid{};
  double momentum_reference_velocity{};
  std::array<ReductionMaximumLocation, 3U> momentum_worst{};
  std::array<double, 3U> momentum_normalized_linf{};
  // 0: active rows touching an IBM control link; 1: all other active rows.
  std::array<std::uint64_t, 2U> momentum_region_cells{};
  std::array<std::array<double, 3U>, 2U> momentum_region_normalized_linf{};
  std::array<std::array<double, 3U>, 2U> momentum_region_normalized_rms{};
};

// Physical boundary balance, including prescribed IBM inlets. Stationary
// adiabatic IBM walls perform no physical heat/work.
// All rates are positive outwards except heat/stress input (positive inwards).
// The cumulative defects compare inventory with a BDF-integrated boundary
// ledger. A restart starts a new explicitly labelled observation epoch.
struct DriverCompositionBalance {
  std::string name;
  // Species use kg and kg/s; elements use kmol(atoms) and kmol(atoms)/s.
  double accepted_inventory{}, current_inventory{}, temporal_rate{};
  double transport_outflow{}, pressure_outflow{};
  double noise_source{}, mixing_source{}, chemistry_source{}, phase_source{};
  double defect{}, relative_defect{};
  double storage_roundoff_bound{}; // Same rate units as defect.
  double advective_conversion{}, density_update{}, transport_equation_residual{};
  double unexplained_defect{}; // Physical defect minus the independently frozen split terms.
  bool roundoff_applied{};
  bool fuel_component{}; // Included once in net fuel consumption.
};

struct DriverConservationReport {
  bool valid{};
  std::uint64_t epoch_start_step{};
  double mass_outflow{};                 // kg/s
  double enthalpy_outflow{};             // W
  double kinetic_energy_outflow{};       // W
  double mechanical_pressure_work_outflow{}; // W, fixed-EOS pressure split
  double conductive_heat_input{};        // W, external and internal
  double solid_heat_input{};             // W, internal part only
  std::vector<WallHeat> internal_walls;   // accepted local contributions
  PortExchange local_port_exchange;
  std::vector<std::string> local_port_species; // independent order, closure last
  std::array<double,6> conductive_by_face{}; // W into gas, x-,x+,y-,y+,z-,z+
  double species_enthalpy_diffusion_input{};  // W, species-carried boundary heat
  double viscous_work_input{};           // W, including prescribed IBM inlets
  double statistical_enthalpy_outflow{}; // W, realized statistical face correction
  double statistical_enthalpy_source{};  // W, realized noise and implicit mixing
  double phase_mass_input{};            // kg/s, accepted-candidate interphase exchange
  double phase_energy_input{};          // W, thermochemical plus kinetic exchange
  double mass_bdf_rate{};                // kg/s
  double total_energy_bdf_rate{};        // W
  double mass_balance_defect{};          // kg/s
  double total_energy_balance_defect{};  // W
  double cumulative_mass_defect{};       // kg since epoch_start_step
  double cumulative_energy_defect{};     // J since epoch_start_step
  bool composition_valid{};
  RevisionToken composition_revision{};
  double composition_duration{};
  bool composition_after_parcel_exchange{};
  std::vector<DriverCompositionBalance> species_balance, element_balance;
};

struct DriverScalarTransportReport {
  bool active{};
  std::uint64_t owned_payload_bytes{}; // Separate from halo/MPI and RSS.
  std::uint32_t coupling_sweeps{};
  std::uint32_t provisional_coupling_sweeps{};
  std::uint32_t remap_iterations{};
  std::uint64_t remap_nanoseconds{};
  double final_species_residual{};
  double final_remap_residual{};
  double final_remap_convergence_residual{}; // Beyond binary64 quantization.
  double mass_pairing_residual{};
};

struct DriverCellTraceWindow {
  std::array<Int3, 2U> cells{};
  std::size_t count{}; // zero disables tracing
  std::uint64_t first_step{};
  std::uint64_t last_step{};
};

struct DriverCellTraceSample {
  Int3 global_index{};
  std::uint64_t step{};
  std::uint32_t attempt{}, composition_sweep{};
  StageId stage{};
  std::uint8_t active{};
  double rho{}, h{}, temperature{}, pressure{}, rate{};
  double rho_accepted{}, rho_previous{}, h_accepted{}, h_previous{};
};

struct DriverCellTrace {
  std::array<DriverCellTraceSample, 96U> samples{};
  std::size_t count{};
  std::size_t dropped{};
};

// Disjoint elapsed intervals inside the CN/BE outer-correction attempt.
// Each rank accumulates every candidate and retry; communication is included.
inline constexpr std::array<const char*, 10> kCnPhaseNames{
    "preparation", "scalars", "state", "momentum_assembly", "momentum_solve",
    "pressure_assembly", "pressure_setup", "pressure_solve", "correction", "audit"};

// Inclusive module intervals, accumulated over all candidates and retries.
// These overlap CN phases and communication counters; they are not additive
// components of advance wall time. Initialization lies outside this scope.
inline constexpr std::array<const char*, 4> kPhysicsPhaseNames{
    "reaction_sources", "mean_reaction", "esf_reaction", "tcr_statistics"};

struct DriverStepReport {
  StepCompletionReport completion{};
  TimeProposalDiagnostic initial_time_proposal{};
  StepTime proposal{};
  BdfCoefficients effective_bdf{};
  PisoAttemptReport piso{};
  std::uint64_t accepted_step{};
  double accepted_time{};
  std::uint32_t attempts{};
  StageId failed_stage{};
  Status failure{};  // Legacy last-attempt error; use completion.outcome for
                     // the result.
  NumericalFailureContext numerical_failure{};
  ThermophysicalPredictorDiagnostics thermophysical_predictor{};
  PressureEnergyGlobalizationAttemptReport pressure_energy_globalization{};
  std::uint8_t thermophysical_predictor_calls{};
  bool temporal_method_fallback{};
  MomentumPredictorLimiterReport momentum_predictor_limiter{};
  MomentumPredictorSolveReport momentum_predictor_solve{};
  DriverResourceReport resources{};
  std::array<DriverStageTiming, kDriverTimedStageCapacity> stage_timings{};
  std::size_t stage_timing_count{};
  std::array<std::uint64_t, kCnPhaseNames.size()> cn_phase_nanoseconds{};
  std::array<std::uint64_t, kPhysicsPhaseNames.size()> physics_nanoseconds{};
  bool accepted{};
  PressureEnergyPerformanceTotals pressure_energy_performance{};
  DriverTerminalEquationReport terminal_equations{};
  DriverConservationReport conservation{};
  DriverScalarTransportReport scalar_transport{};
  DriverCellTrace cell_trace{};
};

// Geometry is frozen at create(), before lazy pressure-MG compilation. A
// requested but not yet initialized profile has cumulative == nullptr.
struct DriverPressureMgProfileView {
  bool enabled{};
  bool initialized{};
  std::size_t level_count{};
  const MgApplyProfile* cumulative{};
};

class ProductDriver {
 public:
  ProductDriver() noexcept = default;
  ~ProductDriver() noexcept;
  ProductDriver(const ProductDriver&) = delete;
  ProductDriver& operator=(const ProductDriver&) = delete;
  ProductDriver(ProductDriver&&) noexcept;
  ProductDriver& operator=(ProductDriver&&) noexcept;

  static Status create(MPI_Comm communicator, CompiledCasePlan&& plan,
                       ProductDriver& out) noexcept;
  Status restart_expected(RestartExpected& out,
                          RestartStorageCompatibility compatibility =
                              RestartStorageCompatibility::strict,
                          RestartHistoryPolicy history_policy =
                              RestartHistoryPolicy::require_compatible) noexcept;
  Status initialize(const DriverInitialState& initial) noexcept;
  // Collective cold configuration. Same global cells/window on every rank;
  // samples remain rank-local until the caller's ordinary reporting boundary.
  Status set_cell_trace_window(const DriverCellTraceWindow& window) noexcept;
  // Rank-local, synchronous/quiescent configuration, including before lazy
  // MG compilation. Each call resets the observation epoch, not method state.
  // No allocation or communication; ranks may opt in independently.
  Status set_pressure_mg_profiling(bool enabled) noexcept;
  // Rank-local opt-in at a quiescent boundary; records only FGMRES pressure/
  // energy solves in the existing bounded per-loop report. Other algorithms
  // remain unavailable, never fabricated as observed zero work. No method or
  // persistent history changes; disabling affects subsequent solves only.
  Status set_pressure_recovery_observation(bool enabled) noexcept;
  // Cumulative pressure/energy preconditioner work only (not Fresh projection
  // or coefficient refill/copy). Copy before advance/reset/initialization;
  // destruction/replacement invalidates the borrowed owner. Move transfers it.
  DriverPressureMgProfileView pressure_mg_profile() const noexcept;
  // Frozen owned-interior geometry, available immediately after create().
  // Invalid driver/index returns invalid_plan and leaves out unchanged.
  Status pressure_mg_level(std::size_t index, MgLevelView& out) const noexcept;
  Status initialize_restart(const RestartImage& image,
                            RestartStorageCompatibility compatibility =
                                RestartStorageCompatibility::strict,
                            RestartHistoryPolicy history_policy =
                                RestartHistoryPolicy::require_compatible) noexcept;
  // Add the accepted-flow convective bound without changing the caller's
  // explicit diffusion/acoustic bounds. No-op for a fixed-dt product.
  Status constrain_convective_time_limit(LocalTimeLimits& limits) noexcept;
  // Programmatic callers retain authority over explicit physical time scales.
  Status advance(LocalTimeLimits limits, DriverStepReport& report,
                 DriverAttemptObserver observer = {}) noexcept;
  // Synchronous borrowed views. Consume before any advance/initialization,
  // another snapshot of the same kind, or destruction of the storage owner.
  // This conservative lifetime also applies after a rejected advance. Writers
  // validate view metadata, not an owner/epoch lease; stale use is unsupported.
  // Move construction transfers the owner without moving its storage. Move
  // assignment invalidates snapshots of the destination's former storage.
  // Asynchronous use requires a separately owned, budgeted copy of ALL data.
  Status committed_output_snapshot(CommittedOutputSnapshot& out) noexcept;
  // Collective on the driver's communicator at a quiescent boundary. Rebuilds
  // algebraic SGS output from accepted primitives, including boundary/IBM
  // gradients, plus ESF thermochemical diagnostics from accepted PDF/field0.
  // The ordinary snapshot above stays rank-local and inexpensive.
  Status committed_sgs_output_snapshot(CommittedOutputSnapshot& out) noexcept;
  // Streams the local accepted state without copying the parcel population.
  Status observe_spray(spray::Observer&) const;
  // Local outer faces, in CartesianFace order then external inlet windows.
  Status committed_port_flows(std::vector<PortFlow>& out) const;
  Status committed_restart_snapshot(RestartSnapshot& out) noexcept;
  Status committed_surface_force(SurfaceForce& force,
                                 FinalForceCertificate& certificate) const
      noexcept;
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  // Read-only test seam for the committed Fresh final-flux transaction.
  // Production Restart remains unavailable until at least one step commits.
  Status committed_final_mass_flux_for_test(ConstFaceFluxView& out) const
      noexcept;
  // Accepted thermophysical storage for EOS/restart parity checks.
  Status committed_thermo_for_test(StateRole role, ConstFieldView& density,
                                  ConstFieldView& temperature) const noexcept;
#endif
  bool initialized() const noexcept;
  double pressure_reference() const noexcept;
  double closed_mass_target() const noexcept;

 private:
  struct Impl;
  void release() noexcept;
  Impl* implementation_{};
};

}  // namespace hundun
