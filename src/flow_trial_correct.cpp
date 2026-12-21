// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow_trial_detail.hpp"

namespace hundun {

using plan_detail::kCoupledStateC2Stage;
using plan_detail::kProductBinding;
using plan_detail::kProductPressureEnergy;
using plan_detail::product_candidate_boundary_supported;

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
using plan_detail::g_candidate_globalization_armed;
using plan_detail::g_candidate_globalization_diagnostic;
using plan_detail::g_candidate_globalization_published;
using plan_detail::publish_candidate_globalization_diagnostic;
#endif

namespace {

bool product_entirely_periodic(const BoundaryPlan& boundary) noexcept {
  for (std::size_t index = 0U; index < 6U; ++index) {
    const BoundaryFacePlan* face = nullptr;
    if (!boundary.face(static_cast<CartesianFace>(index), face) ||
        face == nullptr || !face->periodic)
      return false;
  }
  return true;
}

}  // namespace

void ProductDriver::Impl::Trial::correct_pressure() {
  PisoIntermediateInput intermediate_input;
  intermediate_input.momentum = momentum_certificate;
  intermediate_input.predictor = predictor_certificate;
  intermediate_input.pressure_reference = pressure_reference_certificate;
  intermediate_input.density = trial_density;
  intermediate_input.trial_velocity = as_const(trial_velocity);
  intermediate_input.trial_flux = as_const(provisional_flux);
  intermediate_input.momentum_system = momentum_system;
  intermediate_input.bdf = run.effective_bdf;
  intermediate_input.numeric_boundary = product.boundary.revision();
  intermediate_input.boundary_values = boundary_values;
  intermediate_input.corrector = 1U;
  intermediate_input.immersed_interface = product.ibm_equations.has_value()
                                              ? &*product.ibm_equations
                                              : nullptr;
  intermediate_input.temporal_reference = as_const(temporal_flux);
  intermediate_input.committed_face_history.accepted = accepted_flux;
  intermediate_input.committed_face_history.previous =
      run.effective_bdf.order == 2U ? previous_flux : ConstFaceFluxView{};
  intermediate_input.thermophysical_boundary = {
      run.boundary_thermo_certificate,
      {attempt_pressure_reference, as_const(trial_pressure),
       as_const(trial_enthalpy),
       {run.species_accepted.data(), run.species_accepted.size()},
       as_const(trial_density), BoundaryThermophysicalClosureKind::physical_inlet_face}};
  PisoIntermediateCertificate intermediate_one;
  if (status) run.attempt_stage = 41U;
  if (status)
    status = product.coupler.refresh(intermediate_input, intermediate_one);
  if (status) status = assemble_pressure_energy_residual(intermediate_one);
  PressureCorrectionInput pressure_input;
  pressure_input.mass_source = coupled_mass_source;
  pressure_input.intermediate = intermediate_one;
  pressure_input.pressure_reference = pressure_reference_certificate;
  pressure_input.density_trial = as_const(trial_density);
  pressure_input.density_accepted = rho_history.accepted;
  pressure_input.density_previous =
      run.effective_bdf.order == 2U ? rho_history.previous : ConstFieldView{};
  pressure_input.drho_dp_h_y = as_const(compressibility);
  pressure_input.bdf = run.effective_bdf;
  pressure_input.time = step.generation;
  pressure_input.geometry = product.geometry.topology_revision();
  pressure_input.numeric_boundary = product.boundary.revision();
  PressureCorrectionCertificate pressure_one;
  if (status) run.attempt_stage = 42U;
  if (status)
    status = product.coupler.assemble_pressure_system(
        pressure_input, pressure_system, pressure_one);

  // A transported constant needs roundoff-level continuity pairing; energy
  // retains the case terminal tolerance. Keep these independent gates and
  // use their ratio only in the globalization merit, never in raw metrics.
  coupled_continuity_target = run.scalar_remap.has_value()
      ? std::min(product.summary.terminal_continuity_tolerance,
                 16.0 * std::numeric_limits<double>::epsilon())
      : product.summary.terminal_continuity_tolerance;
  energy_merit_weight = coupled_continuity_target /
      product.summary.terminal_continuity_tolerance;

  // Test diagnostics consume their one-shot arm before they replay the
  // candidate ladder.  Snapshot the request for the whole attempt so the
  // diagnostic cannot switch from the full oracle to the production fast
  // path halfway through that replay.
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  alpha_zero_diagnostic_oracle_requested =
      g_candidate_globalization_armed.load(std::memory_order_acquire) ||
      g_candidate_globalization_published.load(std::memory_order_acquire);
#endif

  const bool periodic_pressure_energy_candidate_scope =
      product_entirely_periodic(product.boundary);
  const bool open_pressure_energy_candidate_scope =
      product_candidate_boundary_supported(product.boundary) &&
      product.candidate_boundary_finalizer.ready();
  pressure_energy_candidate_scope = periodic_pressure_energy_candidate_scope ||
      open_pressure_energy_candidate_scope;
  // Boundary-absolute pressure/enthalpy publication is legal only through
  // the typed final-boundary candidate transaction.  Static/total-state and
  // NSCBC faces do not yet have that issuer; allowing them to fall through
  // to correct_coupled_* would silently revive the pressure-only split that
  // this path was introduced to eliminate.
  if (status &&
      pressure_reference_kind == PressureReferenceKind::boundary_absolute &&
      !pressure_energy_candidate_scope) {
    run.attempt_stage = 44U;
    status = product.reductions.consensus(
        {StatusCode::invalid_plan, kProductPressureEnergy});
  }
  LinearIdentity identity_one = linear_identity(pressure_one);
  MgCoefficientIdentity coefficient_one{pressure_one.state,
                                        pressure_one.state, 0.0};
  if (status && !run.pressure_mg_initialized) {
    run.attempt_stage = 43U;
    NativeCartesianMgSpec spec;
    status = product.coupler.make_native_pressure_mg_spec(
        run.communicator, identity_one, coefficient_one, spec);
    if (status && product.topology.has_value()) {
      spec.activity = {
          {product.pressure_mg_cell_activity.data(),
           product.pressure_mg_cell_activity.size()},
          {product.pressure_mg_x_activity.data(),
           product.pressure_mg_x_activity.size()},
          {product.pressure_mg_y_activity.data(),
           product.pressure_mg_y_activity.size()},
          {product.pressure_mg_z_activity.data(),
           product.pressure_mg_z_activity.size()},
          product.pressure_mg_activity_fingerprint,
          product.pressure_mg_activity_collective};
    }
    if (status) {
      const MgRuntimeServices services{
          &product.mg_halo, &product.reductions, &product.mg_workspace,
          {product.coarse_halo_pointers.data(),
           product.coarse_halo_pointers.size()}};
      status = product.coupler.compile_native_pressure_mg(
          pressure_one, spec, services, pressure_system, run.pressure_mg,
          &run.pressure_mg_counters);
    }
    if (status) {
      run.pressure_mg_initialized = true;
      // The plan is valid here. This local setter changes only observation;
      // all ranks retain the original compile/solve collective sequence.
      static_cast<void>(run.pressure_mg.set_apply_profiling(run.pressure_mg_profiling));
    }
  }
  if (status) run.attempt_stage = 44U;
  if (status && run.ibm_pressure_operator.has_value())
    status = run.ibm_pressure_operator->mask_solid_rhs(pressure_system.rhs);
  if (status) status = form_pressure_energy_blocks();
  PressureEnergyJacobianObservation jacobian_one;
  if (status)
    status = solve_pressure_energy(
        1U, 0U, intermediate_one, pressure_one, pressure_energy_target_flux,
        pressure_energy_frozen_enthalpy, identity_one, coefficient_one,
        pressure_inexact_control(nullptr, 0.0, false), jacobian_one);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  if (status) observe_pressure_energy_candidate_globalization(1U);
#endif
  terminal_path_active = static_cast<bool>(status);
  if (solve_epoch.solve_calls() != 0U) {
    const Status observed = solve_epoch.observe(report);
    if (status && !observed) status = observed;
  }
  PressureEnergyCandidateLoopResult candidate_loop_one;
  if (status && pressure_energy_candidate_scope) {
    // The exact certificate binds these final trial revisions as its base.
    // No state-layer revision is permitted between this point and commit.
    status = revise_coupled_trial_views();
    if (status)
      status = run_pressure_energy_candidate_loop(
          1U, 0U, jacobian_one, intermediate_one, pressure_one,
          pressure_energy_target_flux,
          1.0,
          false,
          candidate_loop_one);
  } else if (status) {
    status = revise_exact_thermodynamic_workspaces();
    if (status) status = preflight_pressure_energy_candidate();
    if (status) status = revise_coupled_trial_views();
  }
  if (status) run.attempt_stage = 45U;
  if (status) {
    RevisionToken corrected_flux_revision = detail::product_mix(
        pressure_one.state,
        run.transaction.trial_revision(product.fields.enthalpy));
    corrected_flux_revision = detail::product_mix(
        corrected_flux_revision,
        run.transaction.trial_revision(product.fields.temperature));
    corrected_flux_revision = detail::product_mix(
        corrected_flux_revision,
        run.transaction.trial_revision(product.fields.rho));
    corrected_flux_revision = detail::product_mix(
        corrected_flux_revision,
        pressure_energy_candidate_density.revision);
    if (corrected_flux_revision == 0U) corrected_flux_revision = 1U;
    if (corrected_flux_revision == provisional_flux.revision) {
      corrected_flux_revision =
          corrected_flux_revision ==
                  std::numeric_limits<RevisionToken>::max()
              ? RevisionToken{1U}
              : corrected_flux_revision + 1U;
    }
    status = product.phi_workspace.workspace_view(
        1U, corrected_flux_revision, provisional_flux);
  }
  PisoStateCorrectionCertificate corrected_one;
  PisoExactThermodynamicCandidateView candidate_one;
  if (status) run.attempt_stage = 46U;
  if (status && !pressure_energy_candidate_scope)
    status = prepare_exact_thermodynamic_candidate(
        pressure_one, as_const(pressure_correction),
        as_const(enthalpy_correction),
        as_const(pressure_energy_candidate_enthalpy),
        as_const(pressure_energy_candidate_density),
        as_const(pressure_energy_candidate_temperature),
        as_const(compressibility),
        {run.species_accepted.data(), run.species_accepted.size()},
        {run.species_accepted.data(), run.species_accepted.size()}, candidate_one);
  if (status && pressure_energy_candidate_scope) {
    const bool publishable =
        candidate_loop_one.replay_valid &&
        candidate_loop_one.replay.exact_certificate.valid() &&
        candidate_reference_transition_valid(candidate_loop_one.replay);
    status = product.reductions.consensus(
        publishable
            ? Status{}
            : Status{StatusCode::invalid_plan,
                     kProductPressureEnergy});
    if (status)
      status = prepare_pressure_energy_candidate_material_publication();
    // This commit owns the final collective validation and then crosses its
    // no-fail state/flux copy boundary.  Everything below a successful call
    // is therefore scalar assignment or a prevalidated direct material copy.
    if (status && candidate_loop_one.stationary.valid())
      status = product.coupler.commit_frozen_momentum_stationary_trial_state(
          candidate_loop_one.authority,
          candidate_loop_one.replay.exact_certificate,
          candidate_loop_one.stationary,
          {trial_velocity, trial_pressure, trial_enthalpy, trial_density,
           trial_temperature},
          provisional_flux, product.reductions, corrected_one);
    else if (status)
      status = product.coupler.commit_frozen_momentum_coupled_trial_state(
          candidate_loop_one.authority,
          candidate_loop_one.replay.exact_certificate,
          candidate_loop_one.selection,
          {trial_velocity, trial_pressure, trial_enthalpy, trial_density,
           trial_temperature},
          provisional_flux, product.reductions, corrected_one);
    if (status) {
      publish_pressure_energy_candidate_materials();
      if (pressure_reference_kind == PressureReferenceKind::closed_mass) {
        const ClosedGaugeCorrectionCertificate& gauge =
            candidate_loop_one.replay.exact.closed_gauge;
        attempt_pressure_reference = gauge.next_pressure_reference;
        pressure_reference_certificate = gauge.output_pressure_reference;
      }
      intermediate_input.pressure_reference = pressure_reference_certificate;
      pressure_input.pressure_reference = pressure_reference_certificate;
    }
  } else if (status) {
    status = product.coupler.correct_coupled_trial_state(
        pressure_one, pressure_correction, as_const(enthalpy_correction),
        {trial_velocity, trial_pressure, trial_enthalpy, trial_density,
         trial_temperature},
        candidate_one, provisional_flux, product.reductions, corrected_one);
  }
  if (status && !pressure_energy_candidate_scope) {
    const PisoExactThermodynamicCandidateView& committed_candidate =
        candidate_one;
    const bool reference_matches =
        corrected_one.valid() &&
        same_pressure_reference(corrected_one.input_pressure_reference,
                                pressure_reference_certificate) &&
        (pressure_reference_kind != PressureReferenceKind::closed_mass ||
         (committed_candidate.closed_gauge.valid() &&
          same_pressure_reference(
              corrected_one.output_pressure_reference,
              committed_candidate.closed_gauge.output_pressure_reference)));
    if (!reference_matches) {
      status = {StatusCode::invalid_plan, kProductBinding};
    } else {
      if (pressure_reference_kind == PressureReferenceKind::closed_mass)
        attempt_pressure_reference =
            committed_candidate.closed_gauge.next_pressure_reference;
      pressure_reference_certificate =
          corrected_one.output_pressure_reference;
      intermediate_input.pressure_reference = pressure_reference_certificate;
      pressure_input.pressure_reference = pressure_reference_certificate;
    }
  }
  if (!pressure_energy_candidate_scope)
    status = product.reductions.consensus(status);

  if (status) run.trace_state(step, 46U);
  // Corrector one changes rho. Integral and conditional boundary targets
  // must therefore be refreshed before corrector two forms its HbyA/phiHbyA
  // state; the storage is preallocated and the common velocity/pressure
  // inlet path performs no extra collective.
  if (status) {
    run.begin_timed_stage(45U);
    run.attempt_stage = 45U;
  }
  if (status && product.contributions.plan() == nullptr)
    status = {StatusCode::invalid_plan, kProductBinding};
  if (terminal_path_active)
    status = refresh_coupled_state(
        kCoupledStateC2Stage,
        BoundaryThermophysicalGhostPhase::corrector_two, status);
  if (status && product.piso.coupling() == CouplingKind::simple)
    status = publish_momentum_state(45U, status, true);
  if (status && product.piso.coupling() == CouplingKind::simple)
    status = run_momentum_predictor(status, false, 46U, 2U);
  if (status && product.piso.coupling() == CouplingKind::simple)
    status = refresh_coupled_state(
        kCoupledStateC2Stage,
        BoundaryThermophysicalGhostPhase::corrector_two, status);
  if (status && product.piso.coupling() == CouplingKind::simple) {
    intermediate_input.momentum = momentum_certificate;
    intermediate_input.momentum_system = momentum_system;
  }

  intermediate_input.corrector = 2U;
  intermediate_input.temporal_reference = {};
  intermediate_input.committed_face_history = {};
  if (status) {
    run.begin_timed_stage(50U);
    run.attempt_stage = 50U;
  }
  intermediate_input.prior_corrector = corrected_one.state;
  intermediate_input.density = trial_density;
  intermediate_input.trial_velocity = as_const(trial_velocity);
  intermediate_input.trial_flux = as_const(provisional_flux);
  intermediate_input.thermophysical_boundary = {
      run.boundary_thermo_certificate,
      {attempt_pressure_reference, as_const(trial_pressure),
       as_const(trial_enthalpy),
       {run.species_accepted.data(), run.species_accepted.size()},
       as_const(trial_density), BoundaryThermophysicalClosureKind::physical_inlet_face}};
  PisoIntermediateCertificate intermediate_two;
  if (status) run.attempt_stage = 51U;
  if (terminal_path_active)
    status = product.coupler.refresh(intermediate_input, intermediate_two,
                                     status);
  // A fresh SIMPLE momentum sweep has a new internal face predictor. C1's
  // terminal gates cannot certify that new C2 baseline. Assemble its ordinary
  // direction once; the exact candidate loop can still certify a stationary
  // baseline. Do not consume the one-shot C1->C2 authority for a speculative
  // stationary probe and then try to refresh C2 a second time on failure.
  if (status) status = revise_pressure_energy_workspaces();
  if (status)
    status = assemble_pressure_energy_residual(intermediate_two);
  // C2 is a new numeric authority over the same preallocated storage.  Its
  // system and solution views must therefore carry fresh revisions rather
  // than silently overwriting the C1 certificate's fields.
  if (status) status = revise_pressure_system_workspaces();
  pressure_input.intermediate = intermediate_two;
  pressure_input.density_trial = as_const(trial_density);
  PressureCorrectionCertificate pressure_two;
  if (status) run.attempt_stage = 52U;
  if (status)
    status = product.coupler.assemble_pressure_system(
        pressure_input, pressure_system, pressure_two);
  LinearIdentity identity_two = linear_identity(pressure_two);
  MgCoefficientIdentity coefficient_two{pressure_two.state,
                                        pressure_two.state, 0.0};

  PressureEnergyJacobianObservation jacobian_two;
  if (status) run.attempt_stage = 53U;
  if (status && run.ibm_pressure_operator.has_value())
    status = run.ibm_pressure_operator->mask_solid_rhs(pressure_system.rhs);
  if (status) status = form_pressure_energy_blocks();
  if (status)
    status = solve_pressure_energy(
        2U, 0U, intermediate_two, pressure_two, pressure_energy_target_flux,
        pressure_energy_frozen_enthalpy, identity_two, coefficient_two,
        // Both mandatory PISO correctors are inexact nonlinear directions.
        // Exact C2 replay below either accepts the five gates or enters a
        // residual-aware refinement; it never accepts this linear norm alone.
        pressure_inexact_control(nullptr, 0.0, false), jacobian_two);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  if (status) observe_pressure_energy_candidate_globalization(2U);
#endif
  if (solve_epoch.solve_calls() != 0U) {
    const Status observed = solve_epoch.observe(report);
    if (status && !observed) status = observed;
  }
  if (status && pressure_energy_candidate_scope) {
    // Freeze the final C2 trial identities before the baseline is certified;
    // none of these five views may be revised before the exact pending commit.
    status = revise_coupled_trial_views();
    if (status)
      status = run_pressure_energy_candidate_loop(
          2U, 0U, jacobian_two, intermediate_two, pressure_two,
          pressure_energy_target_flux,
          1.0,
          false,
          candidate_loop_two);
  } else if (status) {
    status = revise_exact_thermodynamic_workspaces();
    if (status) status = preflight_pressure_energy_candidate();
  }

  // C2's Schur system is deliberately a frozen-spatial quasi-Newton
  // linearization.  The exact nonlinear replay above may therefore select a
  // joint descent state which is not yet inside the independent continuity
  // and energy terminal gates.  Re-enter C2 only through the typed
  // provisional-state authority: atomically publish the exact p/h/rho/T/U
  // state and final physical mass flux, refresh every state-dependent
  // closure, then form a new direction at the same target time.  These are
  // nonlinear refinements of corrector two, not extra PISO correctors.
  bool pressure_energy_refinement_converged =
      !pressure_energy_candidate_scope ||
      pressure_energy_components_converged(candidate_loop_two);
  double pressure_energy_previous_merit = 0.0;
  bool pressure_energy_previous_merit_available =
      pressure_energy_loop_merit(candidate_loop_one,
                                 pressure_energy_previous_merit);
  std::uint8_t refinement_iteration = 1U;
  detail::ProductPressureExtrapolationBackoff refinement_extrapolation;
  while (status && pressure_energy_candidate_scope &&
         !pressure_energy_refinement_converged &&
         refinement_iteration <= kPressureEnergyRefinementCapacity) {
    const bool publishable =
        candidate_loop_two.replay_valid &&
        candidate_loop_two.replay.exact_certificate.valid() &&
        candidate_loop_two.selection.valid() &&
        candidate_reference_transition_valid(candidate_loop_two.replay);
    status = product.reductions.consensus(
        publishable
            ? Status{}
            : Status{StatusCode::invalid_plan, kProductPressureEnergy});
    if (status)
      status = prepare_pressure_energy_candidate_material_publication();

    // Replica one is the live provisional mass-flux carrier.  Give every
    // refinement publication a fresh revision before the no-fail atomic
    // copy; the selected candidate remains sealed in the candidate replica.
    RevisionToken refinement_flux_revision = detail::product_mix(
        candidate_loop_two.replay.sample.mass_flux_provenance,
        refinement_iteration);
    refinement_flux_revision = detail::product_mix(
        refinement_flux_revision,
        run.transaction.trial_revision(product.fields.rho));
    refinement_flux_revision = detail::product_mix(
        refinement_flux_revision,
        run.transaction.trial_revision(product.fields.enthalpy));
    if (refinement_flux_revision == 0U) refinement_flux_revision = 1U;
    if (refinement_flux_revision == provisional_flux.revision) {
      refinement_flux_revision =
          refinement_flux_revision ==
                  std::numeric_limits<RevisionToken>::max()
              ? RevisionToken{1U}
              : refinement_flux_revision + 1U;
    }
    if (status)
      status = product.phi_workspace.workspace_view(
          1U, refinement_flux_revision, provisional_flux);

    PisoStateCorrectionCertificate refinement_correction;
    PisoPressureEnergyRefinementStateCertificate refinement_state;
    if (status)
      status = product.coupler
                   .commit_frozen_momentum_coupled_refinement_trial_state(
                       candidate_loop_two.authority,
                       candidate_loop_two.replay.exact_certificate,
                       candidate_loop_two.selection,
                       {trial_velocity, trial_pressure, trial_enthalpy,
                        trial_density, trial_temperature},
                       provisional_flux, refinement_iteration,
                       product.reductions, refinement_correction,
                       refinement_state);
    if (status) {
      publish_pressure_energy_candidate_materials();
      if (pressure_reference_kind == PressureReferenceKind::closed_mass) {
        const ClosedGaugeCorrectionCertificate& gauge =
            candidate_loop_two.replay.exact.closed_gauge;
        attempt_pressure_reference = gauge.next_pressure_reference;
        pressure_reference_certificate = gauge.output_pressure_reference;
      }
      intermediate_input.pressure_reference =
          pressure_reference_certificate;
      pressure_input.pressure_reference = pressure_reference_certificate;
    }

    // Halo, physical-boundary, IBM donor, material and turbulence state must
    // all correspond to the just-published exact state before the typed
    // authority is consumed.  The authority seals interior primitive bytes;
    // this refresh changes only certified ghost/donor closures.
    if (status)
      status = refresh_coupled_state(
          kCoupledStateC2Stage,
          BoundaryThermophysicalGhostPhase::corrector_two, status);
    intermediate_input.prior_corrector = refinement_correction.state;
    intermediate_input.density = trial_density;
    intermediate_input.trial_velocity = as_const(trial_velocity);
    intermediate_input.trial_flux = as_const(provisional_flux);
    intermediate_input.thermophysical_boundary = {
        run.boundary_thermo_certificate,
        {attempt_pressure_reference, as_const(trial_pressure),
         as_const(trial_enthalpy),
         {run.species_accepted.data(), run.species_accepted.size()},
         as_const(trial_density), BoundaryThermophysicalClosureKind::physical_inlet_face}};
    PisoIntermediateCertificate refined_intermediate;
    // Once issued, the authority must be consumed even if the intervening
    // ghost/material refresh fails.  Passing that failure as prerequisite
    // keeps every rank on the same collective fail-close path and prevents a
    // stale provisional-state capability from surviving the rejected round.
    if (refinement_state.valid())
      status = product.coupler.refresh_pressure_energy_refinement(
          refinement_state, intermediate_input,
          {trial_velocity, trial_pressure, trial_enthalpy, trial_density,
           trial_temperature},
          refined_intermediate, status);
    if (status && run.scalar_remap && target_species_route &&
        !product.esf.enabled() && !product.spray.enabled() &&
        !product.reaction.enabled() &&
        run.species_coupling_forcing.can_update_composition(
            candidate_loop_two.replay.sample.global_normalized_continuity,
            candidate_loop_two.replay.sample.global_normalized_energy,
            coupled_continuity_target,
            product.summary.terminal_continuity_tolerance)) {
      // The refinement authority has been consumed and the current state,
      // material, donors and flux agree. Use this approximate inner solution
      // to improve only the next composition guess. Reject this entire
      // iterate even when that guess itself meets the species tolerance.
      const auto begin = std::chrono::steady_clock::now();
      status = solve_coupling_species(as_const(provisional_flux), false);
      run.scalar_remap_nanoseconds = static_cast<std::uint64_t>(
          std::chrono::duration_cast<std::chrono::nanoseconds>(
              std::chrono::steady_clock::now() - begin).count());
      if (status)
        status = {StatusCode::rejected_step, detail::ScalarMassRemap::kRecouple};
    }
    if (status) status = revise_pressure_energy_workspaces();
    if (status)
      status = assemble_pressure_energy_residual(refined_intermediate);
    if (status) status = revise_pressure_system_workspaces();
    pressure_input.intermediate = refined_intermediate;
    pressure_input.density_trial = as_const(trial_density);
    PressureCorrectionCertificate refined_pressure;
    if (status)
      status = product.coupler.assemble_pressure_system(
          pressure_input, pressure_system, refined_pressure);
    const LinearIdentity refinement_identity =
        linear_identity(refined_pressure);
    const MgCoefficientIdentity refinement_coefficient{
        refined_pressure.state, refined_pressure.state, 0.0};
    double pressure_energy_current_merit = 0.0;
    const bool pressure_energy_current_merit_available =
        pressure_energy_loop_merit(candidate_loop_two,
                                   pressure_energy_current_merit);
    // C1 and C2 use different momentum predictors. Their residual ratio is
    // not a contraction of the C2 map; seed extrapolation with two C2 states.
    const double refinement_extrapolated_alpha =
        refinement_iteration > 1U && pressure_energy_previous_merit_available &&
                pressure_energy_current_merit_available
            ? refinement_extrapolation.propose(
                  pressure_energy_previous_merit,
                  pressure_energy_current_merit,
                  candidate_loop_two.selected_alpha)
            : 1.0;
    const LinearSolveControl refinement_solve_control =
        pressure_inexact_control(
            &candidate_loop_two, pressure_energy_previous_merit,
            pressure_energy_previous_merit_available);
    if (status && run.ibm_pressure_operator.has_value())
      status = run.ibm_pressure_operator->mask_solid_rhs(pressure_system.rhs);
    if (status) status = form_pressure_energy_blocks();
    PressureEnergyJacobianObservation refinement_jacobian;
    if (status)
      status = solve_pressure_energy(
          2U, refinement_iteration, refined_intermediate, refined_pressure,
          pressure_energy_target_flux, pressure_energy_frozen_enthalpy,
          refinement_identity, refinement_coefficient,
          refinement_solve_control, refinement_jacobian);
    if (solve_epoch.solve_calls() != 0U) {
      const Status observed = solve_epoch.observe(report);
      if (status && !observed) status = observed;
    }

    if (status) {
      intermediate_two = refined_intermediate;
      pressure_two = refined_pressure;
      // Freeze fresh destination revisions before certifying the next exact
      // baseline and its selected state/flux replay.
      status = revise_coupled_trial_views();
    }
    if (status)
      status = run_pressure_energy_candidate_loop(
          2U, refinement_iteration, refinement_jacobian, intermediate_two,
          pressure_two,
          pressure_energy_target_flux,
          refinement_extrapolated_alpha,
          false,
          candidate_loop_two);
    if (status)
      pressure_energy_refinement_converged =
          pressure_energy_components_converged(candidate_loop_two);
    pressure_energy_previous_merit = pressure_energy_current_merit;
    pressure_energy_previous_merit_available =
        pressure_energy_current_merit_available;
    ++refinement_iteration;
  }
  if (pressure_energy_candidate_scope) {
    if (!status) {
      report.pressure_energy_refinement_termination =
          PressureEnergyRefinementTermination::rejected_candidate;
    } else if (pressure_energy_refinement_converged) {
      report.pressure_energy_refinement_termination =
          PressureEnergyRefinementTermination::component_residuals_converged;
    } else {
      report.pressure_energy_refinement_termination =
          PressureEnergyRefinementTermination::iteration_capacity_exhausted;
      // The resource bound is itself an acceptance boundary.  Do not rely on
      // the later terminal audit to happen to reject the last replay: a
      // refreshed replay and the final assembly can straddle a component
      // tolerance by roundoff.  Publish the complete observed prefix, then
      // reject collectively before pending flux or terminal-audit authority
      // exists.
      run.attempt_stage = 54U;
      status = product.reductions.consensus(
          {StatusCode::rejected_step, kProductPressureEnergy});
    }
  }
  if (status) run.attempt_stage = 54U;
  if (status)
    status = run.final_flux_writer.begin_pending(run.transaction, product.final_flux,
                                             run.pending_flux);
  if (status && !pressure_energy_candidate_scope)
    status = revise_coupled_trial_views();

  PisoExactThermodynamicCandidateView candidate_two;
  if (status) run.attempt_stage = 55U;
  if (status && !pressure_energy_candidate_scope)
    status = prepare_exact_thermodynamic_candidate(
        pressure_two, as_const(pressure_correction),
        as_const(enthalpy_correction),
        as_const(pressure_energy_candidate_enthalpy),
        as_const(pressure_energy_candidate_density),
        as_const(pressure_energy_candidate_temperature),
        as_const(compressibility),
        {run.species_accepted.data(), run.species_accepted.size()},
        {run.species_accepted.data(), run.species_accepted.size()}, candidate_two);
  if (status && pressure_energy_candidate_scope) {
    const bool publishable =
        candidate_loop_two.replay_valid &&
        candidate_loop_two.replay.exact_certificate.valid() &&
        candidate_reference_transition_valid(candidate_loop_two.replay);
    status = product.reductions.consensus(
        publishable
            ? Status{}
            : Status{StatusCode::invalid_plan,
                     kProductPressureEnergy});
    if (status)
      status = prepare_pressure_energy_candidate_material_publication();
    // As in C1, this is the final fallible operation for the selected C2
    // state.  A successful return has already crossed the coupler's internal
    // collective gate and copied all five fields plus the pending flux.
    if (status && candidate_loop_two.stationary.valid())
      status =
          product.coupler.commit_frozen_momentum_stationary_pending_state(
              candidate_loop_two.authority,
              candidate_loop_two.replay.exact_certificate,
              candidate_loop_two.stationary,
              {trial_velocity, trial_pressure, trial_enthalpy, trial_density,
               trial_temperature},
              run.pending_flux, product.reductions, corrected_two);
    else if (status)
      status = product.coupler.commit_frozen_momentum_coupled_pending_state(
          candidate_loop_two.authority,
          candidate_loop_two.replay.exact_certificate,
          candidate_loop_two.selection,
          {trial_velocity, trial_pressure, trial_enthalpy, trial_density,
           trial_temperature},
          run.pending_flux, product.reductions, corrected_two);
    if (status) {
      publish_pressure_energy_candidate_materials();
      if (pressure_reference_kind == PressureReferenceKind::closed_mass) {
        const ClosedGaugeCorrectionCertificate& gauge =
            candidate_loop_two.replay.exact.closed_gauge;
        attempt_pressure_reference = gauge.next_pressure_reference;
        pressure_reference_certificate = gauge.output_pressure_reference;
      }
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
      if (g_candidate_globalization_published.load(
              std::memory_order_acquire)) {
        detail::PressureEnergyCandidateGlobalizationDiagnostic diagnostic =
            g_candidate_globalization_diagnostic;
        diagnostic.committed = true;
        publish_candidate_globalization_diagnostic(diagnostic);
      }
#endif
    }
  } else if (status) {
    status = product.coupler.correct_coupled_pending_state(
        pressure_two, pressure_correction, as_const(enthalpy_correction),
        {trial_velocity, trial_pressure, trial_enthalpy, trial_density,
         trial_temperature},
        candidate_two, run.pending_flux, product.reductions, corrected_two);
  }
  if (status && !pressure_energy_candidate_scope) {
    const bool reference_matches =
        corrected_two.valid() &&
        same_pressure_reference(corrected_two.input_pressure_reference,
                                pressure_reference_certificate) &&
        (pressure_reference_kind != PressureReferenceKind::closed_mass ||
         (candidate_two.closed_gauge.valid() &&
          same_pressure_reference(
              corrected_two.output_pressure_reference,
              candidate_two.closed_gauge.output_pressure_reference)));
    if (!reference_matches) {
      status = {StatusCode::invalid_plan, kProductBinding};
    } else {
      if (pressure_reference_kind == PressureReferenceKind::closed_mass)
        attempt_pressure_reference =
            candidate_two.closed_gauge.next_pressure_reference;
      pressure_reference_certificate =
          corrected_two.output_pressure_reference;
    }
  }
  if (!pressure_energy_candidate_scope)
    status = product.reductions.consensus(status);
}

}  // namespace hundun
