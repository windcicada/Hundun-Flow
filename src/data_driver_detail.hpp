// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#pragma once

#include "data_plan_parts.hpp"
#include "bc_conduction_detail.hpp"
#include "data_conservation_detail.hpp"
#include "pdf_step_detail.hpp"
#include "pdf_energy_detail.hpp"
#include "chem_source_detail.hpp"
#include "spray_detail.hpp"
#include "linsys_iccg.hpp"
#include "flow_scalar_mass_remap_detail.hpp"
#include "linsys_schur_pc_detail.hpp"
#include "linsys_schur_rho_detail.hpp"
#include "linsys_schur_seed_detail.hpp"

namespace hundun {

struct CompiledCasePlan::Impl {
  CartesianGeometryPlan geometry;
  MeshPatch patch{};
  CpuExecutionPlan cpu;
  std::optional<StlScanPlan> scan;
  std::optional<ImmersedSurfacePlan> surface;
  std::optional<EBTopology> topology;
  std::optional<BoundaryStencilPlan> ibm_boundary;
  std::optional<IbmEquationInterfacePlan> ibm_equations;
  std::optional<detail::SolidHeat> solid_heat;
  std::optional<IbmPhysicalBoundaryFluxAuthority>
      ibm_physical_boundary_flux;
  std::optional<SurfaceQuadraturePlan> quadrature;
  IbmReconstructionAudit ibm_boundary_reconstruction{};
  IbmReconstructionAudit ibm_surface_reconstruction{};
  BoundaryPlan boundary;
  std::array<BoundaryFaceSpec, 6U> boundary_specs{};
  detail::CompiledPatchInlets patch_inlets;
  detail::PressurePortIndex port_index;
  SchemePlan schemes;
  TimeSchemePlan time;
  ThermodynamicsPlan thermodynamics;
  TransportPlan transport;
  ClosedMassPlan closed_mass;
  ContributionRegistry contributions;
  detail::ProductReactionSources reaction;
  std::unique_ptr<detail::GasMechanism> material;
  detail::GasPhaseView gas_phase() const noexcept {
    return material ? material->phase_view() : reaction.phase_view();
  }
  std::unique_ptr<detail::GasDiffusion> gas_diffusion;
  detail::ProductEsf esf;
  detail::StatisticalEnergyLedger esf_energy_ledger;
  detail::ProductSpray spray;
  TurbulencePlan turbulence;
  EquationPlanSet equations;
  PisoPlan piso;
  PressureVelocityCoupler coupler;
  PressureEnergyCandidateBoundaryFinalizer candidate_boundary_finalizer;
  std::optional<FreshStartKinematicProjectionPlan> fresh_projection;
  ReductionEngine reductions;
  FieldSchema schema;
  ArenaLayout layout;
  StateLayers layers;
  ExecutionPlanGraph graph;
  IoServicePlan io;
  LinearWorkspaceRequirements krylov_requirements{};
  LinearWorkspaceRequirements auxiliary_krylov_requirements{};
  MgWorkspaceRequirements mg_requirements{};
  SolverWorkspace krylov_workspace;
  SolverWorkspace auxiliary_krylov_workspace;
  SolverWorkspace transport_krylov_workspace;
  MgWorkspace mg_workspace;
  std::array<HaloEngine, 6U> stage_halos;
  HaloEngine predictor_donor_halo;
  HaloEngine final_velocity_halo;
  HaloEngine coupled_state_halo;
  HaloEngine candidate_state_halo;
  HaloEngine coupled_thermal_halo;
  HaloEngine candidate_thermal_halo;
  HaloEngine candidate_finalizer_state_halo;
  HaloEngine correction_halo;
  HaloEngine candidate_correction_halo;
  HaloEngine pressure_energy_enthalpy_halo;
  HaloEngine momentum_limiter_halo;
  HaloEngine krylov_halo;
  HaloEngine esf_transport_halo;
  HaloEngine flux_iteration_halo;
  bool use_flux_iteration_halo{};
  HaloEngine mg_halo;
  std::vector<HaloEngine> coarse_halos;
  std::vector<HaloEngine*> coarse_halo_pointers;
  std::optional<RemoteDonorExchangePlan> ibm_pressure_donors;
  std::optional<RemoteDonorExchangePlan> ibm_candidate_pressure_donors;
  std::optional<RemoteDonorExchangePlan> ibm_candidate_velocity_donors;
  std::optional<RemoteDonorExchangePlan> ibm_candidate_rate_donors;
  std::optional<RemoteDonorExchangePlan> ibm_gradient_donors;
  std::optional<RemoteDonorExchangePlan> ibm_momentum_donors;
  std::optional<RemoteDonorExchangePlan> ibm_rate_donors;
  std::optional<RemoteDonorExchangePlan> ibm_force_donors;
  FaceFluxStorage final_flux;
  FaceFluxStorage phi_workspace;
  std::vector<double> pressure_face_storage;
  // The nonlinear energy assembly coefficients, frozen target h_f values,
  // and directional delta-h_f values are simultaneously live inside a
  // Schur action and therefore require disjoint cold storage.
  std::vector<double> energy_assembly_face_storage;
  std::vector<double> energy_fixed_enthalpy_face_storage;
  std::vector<double> energy_directional_enthalpy_face_storage;
  // Cold-compiled E_h factors.  The two cell spans hold the immutable local
  // diagonal and the transactional response staging field.  Limiter branch
  // codes are compact metadata; neither allocation participates in a halo.
  std::vector<double> energy_compiled_enthalpy_cell_storage;
  std::vector<std::uint16_t> energy_compiled_enthalpy_branch_storage;
  std::vector<std::uint8_t> pressure_mg_cell_activity;
  std::vector<std::uint8_t> pressure_mg_x_activity;
  std::vector<std::uint8_t> pressure_mg_y_activity;
  std::vector<std::uint8_t> pressure_mg_z_activity;
  PlanFingerprint pressure_mg_activity_fingerprint{};
  PlanFingerprint pressure_mg_activity_collective{};
  std::array<ProductPlanPhase, 10U> phases{};
  PlanSummary summary{};
  plan_detail::ProductFields fields;
  PlanFingerprint fingerprint{};
  PlanFingerprint schema_fingerprint{};
  PlanFingerprint development_mask{};
  std::uint64_t pdf_start_step{};
  detail::EsfHistoryMode esf_history_mode{detail::EsfHistoryMode::untagged};
  PlanFingerprint legacy_mg_schema_fingerprint{};
  PlanFingerprint legacy_mg_fingerprint{};
  PlanFingerprint legacy_mg_boundary_fingerprint{};
  PlanFingerprint legacy_afc_v3_fingerprint{};
  PlanFingerprint legacy_time_fingerprint{};
  PlanFingerprint transport_source_plan{};
  PlanFingerprint chemistry_source_plan{};
  PlanFingerprint transport_source_schema{};
  std::array<PlanFingerprint, 5> transport_source_histories{};
  std::optional<ColdStoppingSpec> cold_stopping;
  std::uint32_t reference_outer_iterations{};
  bool unity_lewis_enthalpy{};
  bool midpoint_enthalpy{};
  PlanFingerprint cpu_fingerprint{};
  PlanFingerprint stl_fingerprint{};
  std::uintptr_t state_address{};
};

struct ProductDriver::Impl {
  struct Trial;
  CompiledCasePlan plan;
  AttemptTransaction transaction;
  FinalFaceFluxAuthority final_flux_authority;
  FinalFaceFluxWriter final_flux_writer;
  PendingFaceFluxView pending_flux;
  std::optional<FinalForceCache> final_force_cache;
  TimeControllerState time;
  PressureLinearOperator pressure_operator;
  std::optional<IbmPressureOperator> ibm_pressure_operator;
  NativeCartesianMgPlan pressure_mg;
  // One scratch baseline, reused by non-overlapping pressure/energy solves.
  // The bounded per-loop report stores only a compact delta, never 32 levels.
  MgApplyProfile pressure_mg_profile_before{};
  bool pressure_mg_profiling{};
  bool pressure_recovery_observation{};
  ConservativeEnthalpyEndpoint enthalpy_endpoint;
  std::optional<detail::ScalarMassRemap> scalar_remap;
  std::optional<detail::PressureEnergyCoupledSchur> coupled_schur;
  detail::ScalarMassRemap::Report scalar_remap_report{};
  detail::SpeciesCouplingForcing species_coupling_forcing;
  std::uint32_t scalar_coupling_sweep{};
  std::uint64_t scalar_remap_nanoseconds{};
  MgPlanCounters pressure_mg_counters{};
  ResourceCounters resources{};
  MPI_Comm communicator{MPI_COMM_NULL};
  std::vector<SnapshotFieldView> output_fields;
  std::vector<double> output_sgs;
  std::vector<double> output_thermo;
  std::vector<detail::ColdPressureRow> iccg_scaled_rows;
  std::vector<detail::ColdPressureRow> passive_rows;
  std::optional<detail::ColdPressureDilu> passive_factor;
  std::vector<std::size_t> iccg_component_parent;
  std::vector<std::uint8_t> iccg_component_grounded;
  std::optional<detail::ColdPressureIccg> iccg_factor;
  std::vector<RestartFieldView> restart_fields;
  std::vector<RestartFieldView> restart_previous_fields;
  std::vector<RestartFieldView> restart_rate_fields;
  std::vector<RestartFieldView> restart_previous_rate_fields;
  std::vector<RestartExpectedField> restart_expected_fields;
  std::vector<RestartExpectedField> restart_expected_rate_fields;
  std::vector<double> species_values;
  std::vector<ConstFieldView> species_accepted;
  std::vector<ConstFieldView> species_previous;
  std::vector<ConstFieldView> passive_accepted;
  std::vector<ConstFieldView> passive_previous;
  std::vector<FieldView> species_trial;
  std::vector<FieldView> pressure_energy_candidate_species;
  std::vector<ConstFieldView> pressure_energy_candidate_species_const;
  std::vector<ConstFieldView>
      pressure_energy_candidate_species_boundary_aliases;
  std::vector<PrimitiveHistory> pressure_energy_candidate_species_history;
  // Owned-cell snapshot of the live same-target energy residual.  Candidate
  // evaluation overwrites the shared residual workspace, so this cold buffer
  // is the allocation-free alpha-zero IBM equivalence oracle.
  std::vector<double> pressure_energy_baseline_energy_residual;
  std::vector<FieldView> passive_trial;
  std::vector<FieldView> species_low;
  std::vector<FieldView> passive_low;
  ThermophysicalGhostHistory enthalpy_ghosts{};
  ThermophysicalGhostHistory temperature_ghosts{};
  std::vector<ThermophysicalGhostHistory> species_ghosts;
  std::vector<ThermophysicalGhostHistory> passive_ghosts;
  ThermophysicalGhostAuthority trial_enthalpy_ghost{};
  std::vector<ThermophysicalGhostAuthority> trial_species_ghosts;
  std::vector<ThermophysicalGhostAuthority> trial_passive_ghosts;
  std::vector<PrimitiveHistory> species_history;
  std::vector<PrimitiveHistory> passive_history;
  std::vector<PredictorRateHistory> species_rate_history;
  std::vector<PredictorRateHistory> passive_rate_history;
  std::vector<FieldView> species_rate_output;
  std::vector<FieldView> passive_rate_output;
  std::vector<double> boundary_scalars;
  std::vector<Real3> boundary_vectors;
  std::vector<double> boundary_normal_gradients;
  std::vector<FieldView> halo_views;
  // Cold-sized publication dependencies: five primitive fields, every
  // independent species that determines EOS boundary density/flux, and the
  // pressure-reference authority.
  std::vector<RevisionDependency> final_dependencies;
  // Preallocated [pressure, enthalpy, independent species...] authority used
  // by the allocation-free physical thermophysical ghost closure.
  std::vector<BoundaryGhostFieldAuthority> boundary_thermo_authority_fields;
  BoundaryThermophysicalGhostCertificate boundary_thermo_certificate{};
  double pressure_reference{};
  double previous_pressure_reference{};
  struct PendingPressureReference {
    double value{};
    PressureReferenceCertificate certificate{};
    RevisionToken terminal_audit{};

    bool valid() const noexcept {
      return std::isfinite(value) && value > 0.0 && certificate.valid() &&
             terminal_audit != 0U;
    }
  } pending_pressure_reference{};
  double closed_mass_target{}, pending_closed_mass_target{};
  bool initialized{};
  bool pressure_mg_initialized{};
  bool pressure_correction_warm_start_valid{};
  std::optional<detail::PressureEnergyDirectionHistory> pressure_direction_history;
  bool pending_force_cache{};
  StageId attempt_stage{};
  BdfCoefficients effective_bdf{};
  std::uint8_t thermophysical_predictor_calls{};
  bool temporal_method_fallback{};
  NumericalFailureContext numerical_failure{};
  DriverCellTraceWindow trace_window{};
  DriverCellTrace cell_trace{};
  void trace_state(const StepTime& step, StageId stage) noexcept;
  ThermophysicalPredictorDiagnostics predictor_diagnostics{};
  MomentumPredictorLimiterReport momentum_predictor_limiter{};
  MomentumPredictorSolveReport momentum_predictor_solve{};
  DriverTerminalEquationReport terminal_equations{};
  std::array<std::uint64_t, 3U> final_audit_nanoseconds{};
  DriverConservationReport conservation{};
  detail::ProductBoundaryBalanceHistory balance_history{}, pending_balance{};
  PressureEnergyGlobalizationAttemptReport pressure_energy_globalization{};
  std::uint64_t temporal_preconditioner_applications{};
  std::array<DriverStageTiming, kDriverTimedStageCapacity> attempt_timings{};
  std::array<std::uint64_t, kCnPhaseNames.size()> cn_phase_nanoseconds{};
  std::array<std::uint64_t, kPhysicsPhaseNames.size()> physics_nanoseconds{};
  std::size_t attempt_timing_count{};
  StageId timed_stage{};
  std::chrono::steady_clock::time_point timed_stage_begin{};

  BoundaryResolvedValues resolved_boundary_values() const noexcept;
  Status try_step(const StepTime& step,
                  PisoAttemptReport& report,
                  PreparedAttemptFinish& prepared) noexcept;
  void commit_step(PreparedAttemptFinish& attempt, PreparedTimeFinish& clock) noexcept;
  void discard_step(PreparedAttemptFinish& attempt) noexcept;
  void clear_pending_attempt_side_state() noexcept;
  void discard_pending_attempt_side_state() noexcept;
  void finalize_pending_force_cache() noexcept;
  void commit_pending_attempt_side_state() noexcept;
  DriverResourceReport resource_snapshot() const noexcept;
  void reset_stage_timings(StageId stage) noexcept;
  void begin_timed_stage(StageId stage) noexcept;
  void finish_stage_timings() noexcept;
  void accumulate_stage_timings(DriverStepReport& report) const noexcept;
  Status initialize_common_fields(
      const DriverInitialState& initial, double enthalpy,
      const ThermoState& thermo, const MolecularTransportState& transport,
      double heat_capacity, bool seed_stochastic_fields = true) noexcept;
  Status rebuild_cold_velocity_dependents(double pressure_reference,
                                          bool restart,
                                          bool rebuild_esf_transport = false) noexcept;

  ~Impl() noexcept;
};

}  // namespace hundun
