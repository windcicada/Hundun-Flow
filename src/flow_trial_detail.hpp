// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#pragma once

#include "data_driver_detail.hpp"
#include "data_composition_balance_detail.hpp"
#include "app_timing_detail.hpp"

namespace hundun {

// One stack frame per attempted step. Only views and metadata cross stages.
// The plan and driver retain ownership of every field and solver workspace.
struct ProductDriver::Impl::Trial {
  Impl& run;
  const StepTime& step;
  PisoAttemptReport& report;
  PreparedAttemptFinish& prepared;
  CompiledCasePlan::Impl& product{*run.plan.implementation_};
  const StateLayers& const_layers{product.layers};
  detail::StatisticalEnergyLedger& esf_energy_ledger{product.esf_energy_ledger};

  struct CoupledThermoState : ThermoState { PressureThermoState pressure; };

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  struct PressureEnergyLinearPredictionDiagnostic {
    double normalized_continuity{std::numeric_limits<double>::infinity()};
    double normalized_energy{std::numeric_limits<double>::infinity()};
    bool valid{};
  };
  std::array<PressureEnergyLinearPredictionDiagnostic, 2U>
      pressure_energy_linear_predictions{};
#endif

  struct PressureEnergyJacobianObservation {
    bool valid{};
    PressureEnergyJacobianScope scope{
        PressureEnergyJacobianScope::generic_algebraic_quasi_newton};
  };

  struct PressureEnergyCandidateArtifacts {
    PressureEnergyGlobalizationSample sample{};
    PisoFixedMomentumPressureStageCertificate pressure_stage{};
    PisoFixedMomentumVelocityStageCertificate velocity_stage{};
    PisoFixedMomentumFluxStageCertificate flux_stage{};
    PisoFixedMomentumExactCandidateCertificate exact_certificate{};
    BoundaryThermophysicalGhostCertificate boundary_thermophysics{};
    FinalBoundaryFluxCertificate final_boundary{};
    EquationAssemblyCertificate energy{};
    PisoExactThermodynamicCandidateView exact{};
    ConstFaceFluxView flux{};
    double pressure_reference{};
    double alpha_zero_pressure_oracle_difference{};
    double alpha_zero_pressure_oracle_relative_error{};
    double alpha_zero_density_oracle_difference{};
    double alpha_zero_density_oracle_relative_error{};
    std::uint64_t alpha_zero_density_oracle_ulp{};
    double alpha_zero_temperature_oracle_difference{};
    double alpha_zero_temperature_oracle_relative_error{};
    std::uint64_t alpha_zero_temperature_oracle_ulp{};
    double alpha_zero_material_oracle_error{};
    double alpha_zero_gradient_oracle_error{};
    double alpha_zero_energy_residual_oracle_error{};
    double alpha_zero_effective_viscosity_oracle_error{};
    PlanFingerprint alpha_zero_oracle_numeric_lineage{};
    PlanFingerprint residual_replay_provenance{};
    bool alpha_zero_byte_equivalent{};
  };

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  bool alpha_zero_diagnostic_oracle_requested{};
#endif

  struct PressureEnergyCandidateLoopResult {
    PisoFixedMomentumStageAuthority authority{};
    PisoFixedMomentumExactCandidateCertificate exact_baseline{};
    PressureEnergyCandidateArtifacts replay{};
    PressureEnergyGlobalizationSelectionCertificate selection{};
    PressureEnergyStationaryCertificate stationary{};
    PlanFingerprint direction{};
    double maximum_pressure_direction{};
    double maximum_enthalpy_direction{};
    double selected_alpha{};
    std::uint8_t selected_ordinal{};
    std::uint8_t evaluated_candidates{};
    std::uint64_t runtime_halo_messages{};
    std::uint64_t runtime_halo_bytes{};
    std::uint64_t sealed_halo_messages{};
    std::uint64_t sealed_halo_bytes{};
    bool replay_valid{};
  };

  struct CnSweep {
    SolverWorkspace& equation_workspace;
    LinearSolveControl& equation_solve;
    detail::LocalPhaseTimer<kCnPhaseNames.size()>& phase_timer;
    bool reference_stopping{};
    double reference_momentum_scale{};
    bool checked_momentum{};
    FieldView mid_h{};
    FieldView mid_T{};
    EnthalpyMidpointView midpoint{};
    FaceFluxView mixture_workspace{};
    MixtureTransportFaces mixture_faces{};
    std::vector<ConstFieldView> mixture_species{};
    std::vector<double> mixture_energy_residual{};
    std::vector<double> mixture_composition{};
    RevisionToken mixture_iteration{};
    std::array<bool,6> mixture_reflected_faces{};
    bool reference_momentum_tvd{};
    bool quiescent_reference_pending{};
    double cold_E{};
    double cold_Y{};
    double cold_reference_E{};
    double cold_energy_audit_tolerance{};
    double cold_energy_tolerance{};
    static constexpr double energy_balance_limit = 1e-6;
    bool coupled_predictor{};
    double last_balance_scale{};
    std::vector<double> species_residual_limits{};
    bool conservative_energy_requested{};
    double predictor_update{};
    bool report_ph{};
    double before_h{};
    double after_h{};
    bool defer_enthalpy{};
    bool endpoint_attempted{};
  };

  // begin_fields
  bool cold_method{};
  bool dual_esf{};
  bool strict_esf{};
  bool fixed_eos{};
  bool use_pressure_correction_warm_start{};
  Int3 cells{};
  KernelBox full_box{};
  BoundaryResolvedValues boundary_values{};
  Status status{};
  FieldView esf_auxiliary{};
  PrimitiveHistory rho_history{};
  PrimitiveHistory velocity_history{};
  PrimitiveHistory pressure_history{};
  PrimitiveHistory enthalpy_history{};
  PrimitiveHistory temperature_history{};
  FieldView trial_velocity{};
  FieldView trial_pressure{};
  FieldView trial_density{};
  std::size_t species_index{};
  std::size_t passive_index{};
  PrimitiveHistory enthalpy_rate_history{};
  std::size_t halo_count{};
  std::array<FieldView, esf::maximum_fields> esf_trial{};
  std::array<ConstFieldView, esf::maximum_fields> esf_accepted{};
  ConstFieldView esf_transport{};
  ConstFaceFluxView accepted_flux{};
  ConstFaceFluxView previous_flux{};
  FaceFluxView provisional_flux{};
  FieldView predictor_n{};
  FieldView predictor_nm1{};
  FieldView trial_enthalpy{};
  FieldView predictor_low_density{};
  FieldView predictor_low_enthalpy{};

  // prepare_sources
  ConservativeMassSourceView coupled_mass_source{};
  FieldView spray_mass{};
  FieldView spray_enthalpy{};
  FieldView spray_momentum{};
  std::array<FieldView, UINT8_MAX> spray_sources{};
  std::array<FieldView, UINT8_MAX> combined_sources{};
  std::array<EquationContributionView, 1> momentum_sources{};
  std::array<EquationContributionView, 2> enthalpy_sources{};
  std::array<EquationContributionView,UINT8_MAX> parcel_species_sources{};
  std::array<EquationContributionView,2*UINT8_MAX> coupled_species_sources{};
  Span<const EquationContributionView> momentum_contributions{};
  Span<const EquationContributionView> enthalpy_contributions{};
  std::size_t statistical_heat_slot{};
  double attempt_closed_mass_target{};
  detail::ProductPhaseSources phase_sources{};
  FieldView post_h{};
  FieldView post_rho{};
  FieldView post_cache{};
  FieldView post_h_rate{};
  FieldView post_diffusivity{};
  std::array<FieldView, UINT8_MAX> post_species{};
  std::array<FieldView, UINT8_MAX> post_passives{};
  std::array<FieldView, UINT8_MAX> post_species_rates{};
  std::array<FieldView, UINT8_MAX> post_passive_rates{};
  std::array<ConstFieldView, UINT8_MAX> post_species_read{};
  std::array<ConstFieldView, UINT8_MAX> post_passive_read{};
  std::array<ThermophysicalGhostAuthority, UINT8_MAX> post_species_ghosts{};
  std::array<ThermophysicalGhostAuthority, UINT8_MAX> post_passive_ghosts{};
  std::array<ConstFieldView, esf::maximum_fields> post_esf_read{};
  ThermophysicalGhostAuthority post_h_ghost{};

  // advance_fields
  detail::CompositionBalanceLedger esf_composition_ledger{};
  detail::PressurePorts port_rates{product.port_index};
  ConstFieldView esf_ledger_initial_density{};
  std::array<ConstFieldView,UINT8_MAX> esf_ledger_initial_fields{};

  // predict_thermo
  ThermophysicalPredictorCertificate predictor_certificate{};
  bool target_species_route{};

  // refresh_thermo
  FieldView trial_temperature{};
  FieldView molecular_viscosity{};
  FieldView effective_viscosity{};
  FieldView velocity_gradient{};
  FieldView compressibility{};
  FieldView enthalpy_compressibility{};
  FieldView conductivity{};
  FieldView molecular_conductivity{};
  FieldView heat_capacity{};
  FieldView enthalpy_diffusivity{};
  FieldView eos_density{};
  FieldView esf_mean_anchor{};
  PressureReferenceKind pressure_reference_kind{};
  double attempt_pressure_reference{};
  PressureReferenceCertificate pressure_reference_certificate{};

  // predict_momentum
  TurbulenceCertificate turbulence_certificate{};
  FaceFluxView temporal_flux{};
  FieldView momentum_diagonal{};
  FieldView momentum_rhs{};
  FieldView momentum_residual{};
  FieldView momentum_low_order_rhs_delta{};
  FaceFieldView x_coefficient{};
  FaceFieldView y_coefficient{};
  FaceFieldView z_coefficient{};
  EquationStateView equation_state{};
  EquationMaterialView material{};
  EquationAssemblyContext assembly{};
  EquationSystemView momentum_system{};
  EquationAssemblyCertificate momentum_certificate{};
  MgDomainActivityView momentum_activity{};

  // prepare_coupling
  Span<double> boundary_close_workspace{};
  Span<double> boundary_refresh_workspace{};
  bool cold_hold_sgs{};
  FieldView pressure_diagonal{};
  FieldView pressure_rhs{};
  FieldView pressure_correction{};
  FieldView pressure_energy_c_h{};
  FieldView pressure_energy_c_h_row_scale{};
  FieldView pressure_energy_e_p{};
  FieldView pressure_energy_e_h{};
  FieldView pressure_energy_r_c{};
  FieldView pressure_energy_r_e{};
  FieldView enthalpy_correction{};
  FieldView pressure_energy_candidate_pressure{};
  FieldView pressure_energy_candidate_pressure_correction{};
  FieldView pressure_energy_candidate_enthalpy{};
  FieldView pressure_energy_candidate_density{};
  FieldView pressure_energy_candidate_temperature{};
  FieldView pressure_energy_candidate_velocity{};
  FieldView pressure_energy_candidate_molecular_viscosity{};
  FieldView pressure_energy_candidate_effective_viscosity{};
  FieldView pressure_energy_candidate_velocity_gradient{};
  FieldView pressure_energy_candidate_compressibility{};
  FieldView pressure_energy_candidate_enthalpy_compressibility{};
  FieldView pressure_energy_candidate_thermal_conductivity{};
  FieldView pressure_energy_candidate_heat_capacity{};
  FieldView pressure_energy_candidate_enthalpy_diffusivity{};
  FieldView schur_continuity_response{};
  FieldView schur_eliminated_enthalpy{};
  FieldView schur_energy_response{};
  FieldView pressure_energy_delta_temperature{};
  FieldView pressure_energy_compiled_enthalpy_local{};
  FieldView pressure_energy_compiled_enthalpy_response{};
  FaceFieldView energy_assembly_x_coefficient{};
  FaceFieldView energy_assembly_y_coefficient{};
  FaceFieldView energy_assembly_z_coefficient{};
  FaceFieldView energy_fixed_x_enthalpy{};
  FaceFieldView energy_fixed_y_enthalpy{};
  FaceFieldView energy_fixed_z_enthalpy{};
  FaceFieldView energy_directional_x_enthalpy{};
  FaceFieldView energy_directional_y_enthalpy{};
  FaceFieldView energy_directional_z_enthalpy{};
  PressureCorrectionSystemView pressure_system{};
  EquationSystemView pressure_energy_system{};
  PressureEnergyCellActivity pressure_energy_activity{};
  PressureContinuityActivityView pressure_energy_continuity_activity{};
  ConstFaceFluxView pressure_energy_target_flux{};
  ConvectionJacobianFaceField pressure_energy_fixed_enthalpy{};
  PisoPressureSolveEpoch solve_epoch{};

  // correct_pressure
  double coupled_continuity_target{};
  double energy_merit_weight{};
  bool pressure_energy_candidate_scope{};
  bool terminal_path_active{};
  PressureEnergyCandidateLoopResult candidate_loop_two{};
  PisoStateCorrectionCertificate corrected_two{};

  // data_trial_views
  Status history(FieldId field, PrimitiveHistory& out);
  Status runtime_write_view(FieldId field, FieldView& out);
  Status copy_interior(ConstFieldView source, FieldView target);
  bool same_interior_bits(ConstFieldView left, ConstFieldView right) noexcept;
  std::uint64_t mix_field_numeric(std::uint64_t hash, ConstFieldView field) noexcept;
  std::uint64_t mix_flux_numeric(std::uint64_t hash, ConstFaceFluxView flux) noexcept;
  Status exchange(HaloEngine& halo, StageId stage, std::size_t count, Status prerequisite = {});
  void zero_field(FieldView field);
  Status publish_predictor_ghost_authority(HaloEngine& halo, ConstFieldView view, std::uint8_t reach, ThermophysicalGhostAuthority& authority) noexcept;
  FieldView bundle_component(FieldView bundle, std::size_t component, FieldId semantic_field) noexcept;

  // bc_trial
  Status close_esf_boundaries(Span<FieldView> ensemble, FieldView cache, FieldView mean_h, Span<FieldView> mean_scalars, ConstFieldView density, ConstFieldView boundary_velocity={}, double boundary_pressure=std::numeric_limits<double>::quiet_NaN(), bool restore_mean=true) noexcept;
  Status refresh_live_effective_thermal_ghosts(StageId stage, Status prerequisite);
  Status refresh_coupled_state(StageId halo_stage, BoundaryThermophysicalGhostPhase phase, Status prerequisite = {});

  // flow_trial_sources
  void select_enthalpy_sources(EquationAssemblyContext& context);
  Span<const EquationContributionView> current_species_contributions();
  bool prepare_sources();

  // pdf_trial_transport
  Status solve_esf_transport();

  // thermo_trial_failure
  void capture_thermo_failure(Int3 cell, double p_ref, Status failure) noexcept;

  // thermo_trial
  void update_esf_mean(const double* energy_shift=nullptr);
  Status evaluate_selected_reference(Int3 c,double reference,double pi,double h, Span<const double> y,Real3 velocity,CoupledThermoState& out,double hint, bool pressure_trial=false);
  Status evaluate_selected_density(Int3 c,double rho,double h, Span<const double> y,Real3 velocity,double& p,CoupledThermoState& out,double hint, bool pressure_trial=false);
  Status update_thermo_from_authority(double p_ref, bool coupled_pressure_authority);
  bool pressure_energy_temporal_scale(double target_pressure_reference, ConstFieldView target_density, ConstFieldView target_enthalpy, ConstFieldView target_pressure, Int3 cell, double volume, double& scale) noexcept;
  bool refresh_thermo();

  // flow_trial_momentum
  Status publish_momentum_state(StageId halo_stage, Status prerequisite, bool enter_collective);
  Status run_momentum_predictor(Status prerequisite, bool time_stage, StageId solve_stage, std::uint8_t predictor_pass);
  void predict_momentum();

  // data_trial_pressure
  Status revise_pressure_energy_workspaces();
  Status revise_pressure_energy_candidate_workspaces();
  Status revise_pressure_system_workspaces();
  void prepare_coupling();

  // flow_trial_residual
  Status assemble_pressure_energy_residual_from_flux(ConstFaceFluxView target_flux, EquationAssemblyScope scope);
  Status inspect_pressure_energy_target_flux(const PisoIntermediateCertificate& intermediate);
  Status assemble_pressure_energy_residual(const PisoIntermediateCertificate& intermediate);
  Status solve_coupling_species(ConstFaceFluxView flux, bool final_flux);
  LinearIdentity linear_identity(const PressureCorrectionCertificate& p);
  bool pressure_energy_active(std::size_t offset) noexcept;
  Status form_pressure_energy_blocks();

  // flow_trial_linear
  Status solve_pressure_energy(std::uint8_t corrector, std::uint8_t refinement_iteration, const PisoIntermediateCertificate& intermediate, const PressureCorrectionCertificate& pressure, ConstFaceFluxView target_flux, const ConvectionJacobianFaceField& fixed_enthalpy, LinearIdentity identity, MgCoefficientIdentity coefficients, const LinearSolveControl& solve_control, PressureEnergyJacobianObservation& jacobian_observation);

  // flow_trial_direction
  ConstFieldView semantic_field(ConstFieldView view, FieldId field) noexcept;
  Status prepare_exact_thermodynamic_candidate(const PressureCorrectionCertificate& pressure, ConstFieldView candidate_pressure_correction, ConstFieldView candidate_enthalpy_correction, ConstFieldView candidate_enthalpy, ConstFieldView candidate_density, ConstFieldView candidate_temperature, ConstFieldView candidate_pressure_compressibility, Span<const ConstFieldView> candidate_species, Span<const ConstFieldView> semantic_species, PisoExactThermodynamicCandidateView& candidate);
  PlanFingerprint pressure_energy_direction_fingerprint(std::uint8_t corrector, const PressureCorrectionCertificate& pressure, double (&local_maximum)[2U], Status& local) noexcept;
  void initialize_candidate_sample(double alpha, std::size_t ordinal, std::uint8_t corrector, PlanFingerprint direction, PressureEnergyCandidateArtifacts& artifacts) noexcept;
  bool alpha_zero_diagnostic_oracle_armed() noexcept;
  Status preflight_pressure_energy_candidate();

  // flow_trial_candidate
  Status evaluate_pressure_energy_candidate(std::uint8_t corrector, const PisoFixedMomentumStageAuthority& bound_state, const PressureCorrectionCertificate& pressure, const PisoFixedMomentumExactCandidateCertificate* exact_baseline, PlanFingerprint direction, double alpha, std::size_t ordinal, ConstFaceFluxView baseline_flux, PressureEnergyCandidateArtifacts& artifacts);

  // flow_trial_search
  bool pressure_energy_loop_merit(const PressureEnergyCandidateLoopResult& loop, double& merit) noexcept;
  bool pressure_energy_components_converged(const PressureEnergyCandidateLoopResult& loop) noexcept;
  LinearSolveControl pressure_inexact_control(const PressureEnergyCandidateLoopResult* loop, double previous_merit, bool previous_merit_available) noexcept;
  Status run_pressure_energy_candidate_loop(std::uint8_t corrector, std::uint8_t refinement_iteration, const PressureEnergyJacobianObservation& jacobian_observation, const PisoIntermediateCertificate& intermediate, const PressureCorrectionCertificate& pressure, ConstFaceFluxView baseline_flux, double extrapolated_alpha, bool stationary_only, PressureEnergyCandidateLoopResult& loop);

  // flow_trial_publish
  Status revise_coupled_trial_views();
  Status revise_exact_thermodynamic_workspaces();
  bool same_field_shape(ConstFieldView source, ConstFieldView target) noexcept;
  std::array<ConstFieldView, 9U> candidate_material_sources() noexcept;
  std::array<FieldView, 9U> candidate_material_destinations() noexcept;
  Status prepare_pressure_energy_candidate_material_publication();
  void publish_pressure_energy_candidate_materials() noexcept;
  bool same_pressure_reference(const PressureReferenceCertificate& left, const PressureReferenceCertificate& right) noexcept;
  bool same_pressure_reference_semantics(const PressureReferenceCertificate& left, const PressureReferenceCertificate& right) noexcept;
  bool candidate_reference_transition_valid(const PressureEnergyCandidateArtifacts& candidate) noexcept;

  // flow_trial_observation
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  void observe_pressure_energy_candidate_globalization(std::uint8_t corrector) noexcept;
#endif
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  void publish_pressure_energy_candidate_loop_diagnostic(const PressureEnergyGlobalizationSample& baseline, const std::array<PressureEnergyGlobalizationSample, kPressureEnergyGlobalizationCandidateCount>& candidates, const PressureEnergyCandidateLoopResult& loop, bool selection_valid, bool committed) noexcept;
#endif

  // flow_cn_mixture
  Status prepare_midpoint(CnSweep& cn, EquationAssemblyContext& context);
  ConstFieldView thermal_h(CnSweep& cn);
  ConstFieldView thermal_T(CnSweep& cn);
  Status assemble_wall_heat(CnSweep& cn, Span<const PrimitiveHistory> species);
  Status prepare_mixture_faces(CnSweep& cn, ConstFaceFluxView flux);
  double predictor_tolerance(CnSweep& cn);
  double energy_audit_target(CnSweep& cn);
  Status refresh_scalar_thermodynamics(CnSweep& cn, bool pressure_trial=false);

  // flow_cn_passive
  Status solve_cold_passives(CnSweep& cn, ConstFaceFluxView flux);

  // pdf_cn_flux
  Status correct_esf_for_flux(CnSweep& cn, ConstFaceFluxView target_flux,bool audit, double& residual,bool intermediate=false);

  // flow_cn_scalars
  Status solve_cold_scalars(CnSweep& cn, unsigned cold_outer, bool endpoint);

  // flow_cn_momentum
  Status solve_cn_momentum(CnSweep& cn);

  // flow_cn_pressure
  Status solve_cn_pressure(CnSweep& cn, unsigned cold_outer);

  // flow_cn_rates
  Status finish_cn_rates(CnSweep& cn, int outer_rank, const double (&final_global)[6], RevisionSourceId reference_source, const ConstFaceFluxView& cold_final_flux, const BdfCoefficients& cold_be);

  // flow_cn_balance
  Status finish_cn_flux(CnSweep& cn, int outer_rank, const double (&final_global)[6]);

  // flow_cn_step
  Status solve_cn(SolverWorkspace& equation_workspace, LinearSolveControl& equation_solve);
  Status advance_cn();

  // data_trial_fields
  bool begin_fields();

  // pdf_trial_step
  void advance_fields();

  // thermo_trial_predict
  void predict_thermo();

  // flow_trial_correct
  void correct_pressure();

  // flow_trial_finish
  Status finish_pressure();
};

}  // namespace hundun
