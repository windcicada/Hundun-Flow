// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow_trial_detail.hpp"

namespace hundun {

using plan_detail::kIbmPressureCorrectionDonorStage;
using plan_detail::kProductPressureEnergy;

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
using plan_detail::g_candidate_globalization_armed;
using plan_detail::g_candidate_globalization_published;
#endif

namespace {

MgSolveProfile pressure_mg_solve_delta(const MgApplyProfile& before,
                                      const MgApplyProfile& after) noexcept {
  MgSolveProfile result;
  result.enabled = true;
  result.complete = before.complete && after.complete;
  if (!before.enabled || !after.enabled || before.level_count == 0U ||
      before.level_count != after.level_count ||
      after.level_count > after.levels.size()) {
    result.complete = false;
    return result;
  }
  constexpr auto maximum = std::numeric_limits<std::uint64_t>::max();
  const auto delta = [&](std::uint64_t first, std::uint64_t last) noexcept {
    if (first == maximum || last == maximum || last < first) {
      result.complete = false;
      return std::uint64_t{0U};
    }
    return last - first;
  };
  const auto accumulate = [&](std::uint64_t& total,
                               std::uint64_t value) noexcept {
    if (value > maximum - total) {
      result.complete = false;
      total = maximum;
    } else {
      total += value;
    }
  };
  const auto phase = [&](MgPhaseProfile& total, const MgPhaseProfile& first,
                          const MgPhaseProfile& last) noexcept {
    accumulate(total.calls, delta(first.calls, last.calls));
    accumulate(total.nanoseconds, delta(first.nanoseconds, last.nanoseconds));
  };
  result.attempts = delta(before.attempts, after.attempts);
  result.successes = delta(before.successes, after.successes);
  result.failures = delta(before.failures, after.failures);
  result.apply_nanoseconds = delta(before.apply_nanoseconds, after.apply_nanoseconds);
  result.reduction_nanoseconds = delta(before.reduction_nanoseconds,
                                        after.reduction_nanoseconds);
  for (std::size_t level = 0U; level < after.level_count; ++level) {
    const auto& first = before.levels[level];
    const auto& last = after.levels[level];
    phase(result.pre_smooth, first.pre_smooth, last.pre_smooth);
    phase(result.residual, first.residual, last.residual);
    phase(result.restriction, first.restriction, last.restriction);
    phase(result.prolongation, first.prolongation, last.prolongation);
    phase(result.post_smooth, first.post_smooth, last.post_smooth);
    phase(result.terminal, first.terminal, last.terminal);
    phase(result.direct_mpi, first.direct_mpi, last.direct_mpi);
    accumulate(result.halo_wait_nanoseconds,
               delta(first.halo_wait_nanoseconds, last.halo_wait_nanoseconds));
    accumulate(result.halo_control_nanoseconds,
               delta(first.halo_control_nanoseconds, last.halo_control_nanoseconds));
    accumulate(result.halo_control_calls,
               delta(first.halo_control_calls, last.halo_control_calls));
  }
  result.finest_pre_smooth_nanoseconds = delta(
      before.levels[0U].pre_smooth.nanoseconds,
      after.levels[0U].pre_smooth.nanoseconds);
  result.finest_post_smooth_nanoseconds = delta(
      before.levels[0U].post_smooth.nanoseconds,
      after.levels[0U].post_smooth.nanoseconds);
  return result;
}

}  // namespace

Status ProductDriver::Impl::Trial::solve_pressure_energy(std::uint8_t corrector, std::uint8_t refinement_iteration, const PisoIntermediateCertificate& intermediate, const PressureCorrectionCertificate& pressure, ConstFaceFluxView target_flux, const FrozenConvectionFaceField& frozen_enthalpy, LinearIdentity identity, MgCoefficientIdentity coefficients, const LinearSolveControl& solve_control, PressureEnergyJacobianObservation& jacobian_observation) {
  struct CaptureSolve {
    PressureEnergyGlobalizationAttemptReport& attempt;
    PressureEnergySolveObservation value;
    ProductDriver::Impl& driver;
    NativeCartesianMgPlan& mg;
    DriverResourceReport before;
    MgPlanCounters mg_before;
    ~CaptureSolve() noexcept {
      const auto after = driver.resource_snapshot();
      const auto mg_after = mg.counters();
      value.structured_wait_nanoseconds = after.structured_wait_nanoseconds - before.structured_wait_nanoseconds;
      value.structured_control_nanoseconds = after.structured_control_nanoseconds - before.structured_control_nanoseconds;
      value.mg_refill_nanoseconds = mg_after.refill_nanoseconds - mg_before.refill_nanoseconds;
      value.mg_copy_nanoseconds = mg_after.copy_nanoseconds - mg_before.copy_nanoseconds;
      if (driver.pressure_mg_profiling)
        value.mg_apply = pressure_mg_solve_delta(
            driver.pressure_mg_profile_before, mg.apply_profile());
      for (std::size_t i = 0U; i < value.local_nanoseconds.size(); ++i)
        attempt.local_solve_nanoseconds[i] += value.local_nanoseconds[i];
      if (attempt.solve_observation_count < attempt.solve_observations.size())
        attempt.solve_observations[attempt.solve_observation_count++] = value;
    }
  } capture{run.pressure_energy_globalization, {corrector, refinement_iteration},
            run, run.pressure_mg, run.resource_snapshot(), run.pressure_mg.counters()};
  if (run.pressure_mg_profiling)
    run.pressure_mg_profile_before = run.pressure_mg.apply_profile();
  detail::LocalPhaseTimer<3U> solve_timer(
      capture.value.local_nanoseconds);
  jacobian_observation = {};
  Status coupled =
      refinement_iteration == 0U
          ? solve_epoch.prepare_linear_lifecycle(
                product.piso, corrector, pressure, identity,
                coefficients, product.coupler, run.pressure_operator,
                run.pressure_mg, pressure_system, pressure_correction,
                product.krylov_workspace, &run.pressure_mg_counters)
          : solve_epoch.prepare_pressure_energy_refinement_lifecycle(
                product.piso, refinement_iteration, pressure, identity,
                coefficients, product.coupler, run.pressure_operator,
                run.pressure_mg, pressure_system, pressure_correction,
                product.krylov_workspace, &run.pressure_mg_counters);
  PressureEnergyPressureFluxOperator spatial_energy_pressure_operator;
  PressureEnergyEnthalpyOperator spatial_energy_enthalpy_operator;
  PressureEnergyDiagonalOperator diagonal_energy_pressure_operator;
  PressureEnergyDiagonalOperator diagonal_energy_enthalpy_operator;
  LinearOperator* energy_pressure_operator = nullptr;
  LinearOperator* energy_enthalpy_operator = nullptr;
  PressureEnergyPressureFluxCertificate energy_pressure_certificate;
  PressureEnergyEnthalpyCertificate energy_enthalpy_certificate;
  PressureEnergyDiagonalCertificate diagonal_energy_pressure_certificate;
  PressureEnergyDiagonalCertificate diagonal_energy_enthalpy_certificate;
  PressureEnergySchurBlockAuthority schur_block_authority;
  PressureEnergySchurOperator schur_operator;
  PressureEnergyJacobianCertificate jacobian_certificate;
  PressureEnergyFrozenFaceEnthalpy pressure_energy_enthalpy{
      frozen_enthalpy.x, frozen_enthalpy.y, frozen_enthalpy.z,
      frozen_enthalpy.revision, frozen_enthalpy.reconstruction, 0U};
  pressure_energy_enthalpy.local_binding =
      pressure_energy_frozen_face_enthalpy_local_binding(
          pressure_energy_enthalpy);
  PressureEnergyEnthalpyBinding energy_enthalpy_binding;
  energy_enthalpy_binding.geometry = &product.geometry;
  energy_enthalpy_binding.kernels = &product.equations.kernels();
  energy_enthalpy_binding.boundary = &product.boundary;
  energy_enthalpy_binding.immersed_interface =
      product.ibm_equations.has_value() ? &*product.ibm_equations : nullptr;
  energy_enthalpy_binding.boundary_velocity = as_const(trial_velocity);
  energy_enthalpy_binding.conservative_total_energy =
      product.equations.enthalpy().conservative_total_energy();
  energy_enthalpy_binding.patch = product.patch;
  energy_enthalpy_binding.convection =
      product.equations.thermophysical_predictor()
          .enthalpy_convection();
  energy_enthalpy_binding.services = {
      run.communicator, &product.pressure_energy_enthalpy_halo, 141U,
      product.fields.schur_eliminated_enthalpy,
      product.fields.pressure_energy_delta_temperature};
  energy_enthalpy_binding.authority = {
      run.effective_bdf,
      step.generation,
      product.geometry.topology_revision(),
      product.boundary.revision(),
      product.equations.thermodynamics_fingerprint(),
      product.equations.transport_fingerprint(),
      product.equations.semantic_fingerprint(),
      product.equations.thermodynamics_fingerprint(),
      product.equations.transport_fingerprint()};
  energy_enthalpy_binding.assembled_diagonal =
      as_const(pressure_energy_e_h);
  energy_enthalpy_binding.target_enthalpy =
      as_const(trial_enthalpy);
  energy_enthalpy_binding.density_enthalpy_derivative =
      as_const(enthalpy_compressibility);
  energy_enthalpy_binding.heat_capacity = as_const(heat_capacity);
  energy_enthalpy_binding.unity_lewis_total_enthalpy =
      product.unity_lewis_enthalpy;
  energy_enthalpy_binding.thermal_conductivity =
      as_const(conductivity);
  energy_enthalpy_binding.enthalpy_diffusivity =
      as_const(enthalpy_diffusivity);
  energy_enthalpy_binding.target_flux = target_flux;
  energy_enthalpy_binding.convection_context = {
      product.equations.semantic_fingerprint(),
      product.boundary.revision()};
  energy_enthalpy_binding.frozen_face_enthalpy = frozen_enthalpy;
  energy_enthalpy_binding.workspace = {
      pressure_energy_delta_temperature,
      {energy_directional_x_enthalpy,
       energy_directional_y_enthalpy,
       energy_directional_z_enthalpy},
      {// The enthalpy assembly face coefficients are dead throughout
       // this linear solve.  Reuse their frozen capacity for exact
       // lambda transmissibilities; every nonlinear candidate replay
       // reassembles its own coefficients before consuming them.
       pressure_energy_compiled_enthalpy_local,
       {energy_assembly_x_coefficient,
        energy_assembly_y_coefficient,
        energy_assembly_z_coefficient},
       {{product.energy_compiled_enthalpy_branch_storage.data(),
         product.energy_compiled_enthalpy_branch_storage.size()}},
       pressure_energy_compiled_enthalpy_response}};
  // Freeze either limited-central branches or the exact TVD donor and
  // limiter branch; central2 retains the generic spatial operator.
  if (energy_enthalpy_binding.convection !=
          ConvectionScheme::limited_central2 &&
      energy_enthalpy_binding.convection != ConvectionScheme::tvd2)
    energy_enthalpy_binding.workspace.compiled = {};
  energy_enthalpy_binding.activity =
      pressure_energy_continuity_activity;
  energy_enthalpy_binding.identity = identity;
  energy_enthalpy_binding.linearization_policy =
      FrozenConvectionLinearizationPolicy::
          semismooth_generalized_zero_slope;
  // C1 and C2 are both admitted by the same exact continuity/energy
  // merit. A pressure-only SIMPLE C1 direction is not a descent
  // direction for that merit, even on a smooth BDF2 periodic wave.
  // Build the joint p/h direction here too. SIMPLE still differs from
  // PISO by its fresh second momentum sweep and reconstructed face flux.
  const bool simple_diagonal_schur =
      detail::product_use_simple_diagonal_schur(
          product.piso.coupling(), corrector, refinement_iteration,
          product.ibm_equations.has_value());
  capture.value.kind = simple_diagonal_schur
      ? PressureEnergySolveKind::diagonal_schur
      : PressureEnergySolveKind::spatial_schur;
  PisoCartesianPressureWorkLinearization pressure_work;
  if (coupled && !simple_diagonal_schur &&
      !product.equations.enthalpy().conservative_total_energy() &&
      !product.ibm_equations.has_value())
    coupled = product.coupler
                  .inspect_cartesian_pressure_work_linearization(
                      intermediate, pressure, as_const(trial_pressure),
                      as_const(trial_velocity), pressure_work);
  PressureEnergyPressureFluxBinding pressure_flux_binding;
  pressure_flux_binding.geometry = &product.geometry;
  pressure_flux_binding.boundary = &product.boundary;
  pressure_flux_binding.patch = product.patch;
  pressure_flux_binding.services = {
      run.communicator, &product.krylov_halo, 140U,
      product.fields.krylov_vectors, 1U};
  pressure_flux_binding.intermediate = intermediate;
  pressure_flux_binding.pressure = pressure;
  pressure_flux_binding.temporal_diagonal =
      as_const(pressure_energy_e_p);
  pressure_flux_binding.x_pressure_coefficient =
      as_const(x_coefficient);
  pressure_flux_binding.y_pressure_coefficient =
      as_const(y_coefficient);
  pressure_flux_binding.z_pressure_coefficient =
      as_const(z_coefficient);
  pressure_flux_binding.target_flux = target_flux;
  pressure_flux_binding.frozen_face_enthalpy =
      pressure_energy_enthalpy;
  pressure_flux_binding.activity =
      pressure_energy_continuity_activity;
  pressure_flux_binding.identity = identity;
  // IBM intentionally leaves pressure_work empty: its Cartesian
  // cell/face response is a flux-only spatial quasi-Newton block.  No
  // IBM donor-gradient derivative is claimed by either typed operator.
  pressure_flux_binding.pressure_work = pressure_work;
  if (simple_diagonal_schur) {
    if (coupled)
      coupled = PressureEnergyDiagonalOperator::bind(
          {as_const(pressure_energy_e_p), pressure_energy_activity,
           identity, 0.0},
          diagonal_energy_pressure_operator,
          diagonal_energy_pressure_certificate);
    energy_pressure_operator = &diagonal_energy_pressure_operator;
    if (coupled)
      coupled = PressureEnergyEnthalpyOperator::bind_diagonal(
          energy_enthalpy_binding, pressure_energy_compiled_enthalpy_local,
          diagonal_energy_enthalpy_operator,
          diagonal_energy_enthalpy_certificate);
    energy_enthalpy_operator = &diagonal_energy_enthalpy_operator;
  } else {
    if (coupled)
      coupled = PressureEnergyPressureFluxOperator::bind(
          pressure_flux_binding, spatial_energy_pressure_operator,
          energy_pressure_certificate);
    energy_pressure_operator = &spatial_energy_pressure_operator;
    if (coupled)
      coupled = PressureEnergyEnthalpyOperator::bind(
          energy_enthalpy_binding, spatial_energy_enthalpy_operator,
          energy_enthalpy_certificate);
    energy_enthalpy_operator = &spatial_energy_enthalpy_operator;
  }
  if (coupled && simple_diagonal_schur)
    coupled = PressureEnergySchurBlockAuthority::ibm_double_diagonal(
        diagonal_energy_pressure_operator,
        diagonal_energy_enthalpy_operator, schur_block_authority);
  else if (coupled &&
           product.equations.enthalpy().conservative_total_energy())
    coupled = PressureEnergySchurBlockAuthority::
        total_energy_spatial_quasi_newton(
            spatial_energy_pressure_operator,
            spatial_energy_enthalpy_operator, schur_block_authority);
  else if (coupled && product.ibm_equations.has_value())
    coupled = PressureEnergySchurBlockAuthority::
        ibm_cartesian_spatial_quasi_newton(
            spatial_energy_pressure_operator,
            spatial_energy_enthalpy_operator, schur_block_authority);
  else if (coupled)
    coupled = PressureEnergySchurBlockAuthority::exact_cartesian(
        spatial_energy_pressure_operator,
        spatial_energy_enthalpy_operator, schur_block_authority);
  LinearOperator* continuity_pressure_operator =
      run.ibm_pressure_operator.has_value()
          ? static_cast<LinearOperator*>(&*run.ibm_pressure_operator)
          : static_cast<LinearOperator*>(&run.pressure_operator);
  if (coupled)
    coupled = PressureEnergySchurOperator::bind(
        {continuity_pressure_operator,
         energy_pressure_operator,
         energy_enthalpy_operator,
         as_const(pressure_energy_c_h),
         as_const(pressure_energy_c_h_row_scale),
         {schur_continuity_response, schur_eliminated_enthalpy,
          schur_energy_response},
         pressure_energy_activity,
         1.0e-12,
         schur_block_authority},
        schur_operator, jacobian_certificate);
  if (coupled) {
    const PressureEnergyJacobianScope expected_scope =
        simple_diagonal_schur
            ? PressureEnergyJacobianScope::
                  ibm_double_diagonal_quasi_newton
        : product.equations.enthalpy().conservative_total_energy()
            ? PressureEnergyJacobianScope::
                  total_energy_spatial_quasi_newton
        : product.ibm_equations.has_value()
            ? PressureEnergyJacobianScope::
                  ibm_cartesian_spatial_quasi_newton
            : PressureEnergyJacobianScope::
                  exact_cartesian_frozen_spatial;
    if (!jacobian_certificate.valid() ||
        jacobian_certificate.jacobian_scope != expected_scope ||
        jacobian_certificate.full_nonlinear_jacobian)
      coupled = {StatusCode::invalid_plan, kProductPressureEnergy};
  }
  coupled = product.reductions.consensus(coupled);
  const bool rho_active = corrector == 2U && !simple_diagonal_schur &&
                          run.coupled_schur.has_value();
  detail::PressureEnergyCoupledSchur *rho_schur_ptr =
      rho_active ? &*run.coupled_schur : nullptr;
  // Close before the stack-bound pressure/enthalpy operators expire,
  // including exceptional exits during preparation and recovery.
  struct CoupledLease {
    detail::PressureEnergyCoupledSchur *value;
    ~CoupledLease() {
      if (value)
        value->close();
    }
  } coupled_lease{rho_schur_ptr};
  if (coupled && rho_active) {
    auto &rho_schur = *rho_schur_ptr;
    auto &mixture = rho_schur.mixture_storage;
    auto &kinetic = rho_schur.kinetic_storage;
    rho_schur.cp = continuity_pressure_operator;
    rho_schur.ep = energy_pressure_operator;
    rho_schur.eh = energy_enthalpy_operator;
    rho_schur.kernels = &product.equations.kernels();
    rho_schur.rp = as_const(compressibility);
    rho_schur.rh = as_const(enthalpy_compressibility);
    coupled = const_layers.runtime_view(
        FieldLifetime::persistent_workspace, product.fields.h_by_a,
        rho_schur.velocity);
    rho_schur.active = pressure_energy_activity;
    rho_schur.a0 = run.effective_bdf.a0;
    rho_schur.coeff = {as_const(x_coefficient), as_const(y_coefficient),
                       as_const(z_coefficient)};
    rho_schur.hface = {frozen_enthalpy.x, frozen_enthalpy.y,
                       frozen_enthalpy.z};
    rho_schur.cert = schur_operator.certificate();
    rho_schur.pressure_pair = &schur_operator;
    rho_schur.reductions = &product.reductions;
    rho_schur.pressure_input_field = product.fields.krylov_vectors;
    rho_schur.continuity_activity = pressure_energy_continuity_activity;
    if (coupled)
      coupled = rho_schur.prepare();
    coupled = product.reductions.consensus(coupled);
    if (coupled) {
      mixture.cert = rho_schur.cert;
      mixture.eliminated = rho_schur.fields[5];
      mixture.activity = pressure_energy_continuity_activity;
      coupled = mixture.bind(
          rho_schur.boundary, product.equations.kernels(),
          product.thermodynamics,
          product.equations.thermophysical_predictor()
              .enthalpy_convection(),
          product.equations.species().convection(),
          as_const(trial_enthalpy), as_const(trial_temperature),
          as_const(heat_capacity), equation_state.independent_species,
          target_flux,
          {as_const(x_coefficient), as_const(y_coefficient),
           as_const(z_coefficient)});
      rho_schur.mixture = &mixture;
      kinetic.kernels = &product.equations.kernels();
      kinetic.immersed = product.ibm_equations.has_value()
                             ? &*product.ibm_equations
                             : nullptr;
      kinetic.donors = product.ibm_pressure_donors.has_value()
                           ? &*product.ibm_pressure_donors
                           : nullptr;
      kinetic.stage = kIbmPressureCorrectionDonorStage;
      kinetic.pressure_field = product.fields.pressure_correction;
      kinetic.velocity = as_const(trial_velocity);
      kinetic.density = as_const(trial_density);
      if (coupled)
        coupled =
            const_layers.runtime_view(FieldLifetime::persistent_workspace,
                                      product.fields.r_au, kinetic.r_au);
      kinetic.a0 = run.effective_bdf.a0;
      kinetic.activity = pressure_energy_continuity_activity;
      rho_schur.kinetic = &kinetic;
      if (coupled)
        coupled = rho_schur.seal();
    }
  }
  detail::PressureEnergyTemporalPreconditioner temporal_preconditioner;
  const bool use_temporal_preconditioner =
      corrector == 2U &&
      product.equations.enthalpy().conservative_total_energy() &&
      run.pressure_mg.uses_diagonal_preconditioner();
  if (coupled && use_temporal_preconditioner)
    coupled = temporal_preconditioner.bind(
        product.equations.kernels(), run.effective_bdf.a0,
        as_const(trial_density), as_const(compressibility),
        as_const(enthalpy_compressibility), pressure_energy_activity,
        run.pressure_mg.certificate());
  // Face/kinetic binding is rank-local; agree before RHS halo traffic.
  coupled = product.reductions.consensus(coupled);
  if (coupled && rho_active)
    coupled =
        rho_schur_ptr->rhs(as_const(pressure_energy_r_c),
                           as_const(pressure_energy_r_e), pressure_rhs);
  if (coupled && !rho_active)
    coupled = schur_operator.form_pressure_rhs(
        as_const(pressure_energy_r_c), as_const(pressure_energy_r_e),
        pressure_rhs);
  if (coupled && run.pressure_direction_history)
    coupled = run.pressure_direction_history->restore(
        corrector, refinement_iteration, pressure_correction);
  coupled = product.reductions.consensus(coupled);
  PressureEnergySchurPreparedApplyEpoch repeated_apply_epoch;
  if (coupled && !rho_active && !simple_diagonal_schur &&
      energy_enthalpy_certificate.compiled_factored_apply)
    coupled = schur_operator.prepare_repeated_apply(repeated_apply_epoch);
  coupled = product.reductions.consensus(coupled);
  const int prepare_lowest_failing_rank =
      product.reductions.lowest_failing_rank();
  const bool solve_invoked = static_cast<bool>(coupled);
  int close_lowest_failing_rank = prepare_lowest_failing_rank;
  if (solve_invoked) {
    capture.value.invoked = true;
    jacobian_observation.scope = jacobian_certificate.jacobian_scope;
    jacobian_observation.valid = true;
    solve_timer.phase(1U);
    coupled = solve_epoch.solve_prepared(
        rho_active ? static_cast<LinearOperator &>(*rho_schur_ptr)
                   : static_cast<LinearOperator &>(schur_operator),
        PisoPressureSolveContract::continuity_energy_coupled,
        solve_control, product.reductions, &run.resources,
        run.pressure_recovery_observation ? &capture.value.fgmres_recovery
                                      : nullptr,
        use_temporal_preconditioner ? &temporal_preconditioner : nullptr);
    if (coupled && run.pressure_direction_history)
      coupled = run.pressure_direction_history->remember(
          corrector, refinement_iteration, as_const(pressure_correction));
    run.temporal_preconditioner_applications += temporal_preconditioner.applications();
    solve_timer.phase(2U);
    // This accessor is written directly from the LinearSolveResult and
    // avoids copying the full PisoAttemptReport on every hot solve.  An
    // invoked solve without a concrete rank deliberately closes with
    // -1 rather than manufacturing rank zero from a second consensus.
    close_lowest_failing_rank =
        solve_epoch.latest_solve_outcome_available()
            ? solve_epoch.latest_solve_lowest_failing_rank()
            : -1;
  }
  // Prepared Halo apply deliberately defers rank-local failures to the
  // Krylov checked reductions.  Publish one explicit all-rank solve
  // outcome before either Halo epoch can publish ghost revisions.
  if (solve_invoked)
    coupled = product.reductions.consensus(coupled);
  Status closed;
  if (repeated_apply_epoch.valid())
    closed = schur_operator.close_repeated_apply(
        repeated_apply_epoch, coupled, close_lowest_failing_rank);
  // Preserve a failed solve; otherwise publish even a rank-local close
  // anomaly before any rank can enter ordinary recovery.  This avoids a
  // conditional-collective split on the exceptional close path.
  coupled = product.reductions.consensus(coupled ? closed : coupled);
  if (coupled) {
    FieldView pressure_correction_for_operator = pressure_correction;
    pressure_correction_for_operator.field =
        product.fields.krylov_vectors;
    if (rho_active)
      coupled = rho_schur_ptr->recover(as_const(pressure_energy_r_c),
          pressure_correction_for_operator, enthalpy_correction);
    else coupled = schur_operator.recover_enthalpy(
        as_const(pressure_energy_r_c),
        pressure_correction_for_operator, enthalpy_correction);
  }
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  const bool diagnostic_active =
      g_candidate_globalization_armed.load(std::memory_order_acquire) ||
      g_candidate_globalization_published.load(
          std::memory_order_acquire);
  if (coupled && diagnostic_active && corrector >= 1U &&
      corrector <= pressure_energy_linear_predictions.size()) {
    // Evaluate the two frozen Jacobian rows on the recovered joint
    // direction.  This is diagnostic-only, but it deliberately uses the
    // bound production operators so a sign, field-identity, or target-
    // layer error cannot be hidden by a hand-written proxy.
    FieldView pressure_direction = pressure_correction;
    pressure_direction.field = product.fields.krylov_vectors;
    if (!rho_active)
      coupled = energy_pressure_operator->apply(
          pressure_direction,
          pressure_energy_candidate_pressure_correction);
    if (coupled && !rho_active) {
      for (std::int32_t z = 0; z < cells.z; ++z)
        for (std::int32_t y = 0; y < cells.y; ++y)
          for (std::int32_t x = 0; x < cells.x; ++x)
            schur_eliminated_enthalpy.unchecked({x, y, z}, 0U) =
                enthalpy_correction.unchecked({x, y, z}, 0U);
      coupled = energy_enthalpy_operator->apply(
          schur_eliminated_enthalpy, schur_energy_response);
    }
    if (coupled && rho_active)
      coupled = rho_schur_ptr->joint_linear(
          pressure_direction, as_const(enthalpy_correction),
          schur_continuity_response,
          pressure_energy_candidate_pressure_correction);
    double local_prediction[2U]{};
    std::size_t offset = 0U;
    for (std::int32_t z = 0; z < cells.z && coupled; ++z) {
      for (std::int32_t y = 0; y < cells.y && coupled; ++y) {
        for (std::int32_t x = 0; x < cells.x; ++x, ++offset) {
          if (!pressure_energy_active(offset)) continue;
          const Int3 cell{x, y, z};
          const double volume =
              detail::cell_volume(product.equations.kernels(), cell);
          const double rho = trial_density.unchecked(cell, 0U);
          const double rho_n =
              rho_history.accepted.unchecked(cell, 0U);
          const double rho_nm1 =
              run.effective_bdf.order == 2U
                  ? rho_history.previous.unchecked(cell, 0U)
                  : 0.0;
          const double continuity_scale = std::max(
              std::numeric_limits<double>::min(),
              std::abs(volume * run.effective_bdf.a0 * rho) +
                  std::abs(volume * run.effective_bdf.a1 * rho_n) +
                  std::abs(volume * run.effective_bdf.a2 * rho_nm1) +
                  std::abs(target_flux.x.unchecked(cell)) +
                  std::abs(target_flux.x.unchecked({x + 1, y, z})) +
                  std::abs(target_flux.y.unchecked(cell)) +
                  std::abs(target_flux.y.unchecked({x, y + 1, z})) +
                  std::abs(target_flux.z.unchecked(cell)) +
                  std::abs(target_flux.z.unchecked({x, y, z + 1})));
          const double continuity_linear =
              pressure_energy_r_c.unchecked(cell, 0U) +
              schur_continuity_response.unchecked(cell, 0U) +
              (rho_active ? 0.0 : pressure_energy_c_h.unchecked(cell, 0U) *
                  enthalpy_correction.unchecked(cell, 0U));
          const double enthalpy =
              trial_enthalpy.unchecked(cell, 0U);
          const double temperature =
              trial_temperature.unchecked(cell, 0U);
          const double cp = heat_capacity.unchecked(cell, 0U);
          const double absolute_pressure = attempt_pressure_reference +
                                           trial_pressure.unchecked(
                                               cell, 0U);
          double energy_scale = 0.0;
          const bool energy_scale_valid =
              pressure_energy_temporal_scale(
                  attempt_pressure_reference, as_const(trial_density),
                  as_const(trial_enthalpy), as_const(trial_pressure),
                  cell, volume, energy_scale);
          const double energy_linear =
              pressure_energy_r_e.unchecked(cell, 0U) +
              pressure_energy_candidate_pressure_correction.unchecked(
                  cell, 0U) +
              (rho_active ? 0.0 : schur_energy_response.unchecked(cell, 0U));
          if (!std::isfinite(continuity_scale) ||
              !(continuity_scale > 0.0) ||
              !std::isfinite(continuity_linear) ||
              !std::isfinite(enthalpy) ||
              !std::isfinite(temperature) || !(temperature > 0.0) ||
              !std::isfinite(cp) || !(cp > 0.0) ||
              !std::isfinite(absolute_pressure) ||
              !(absolute_pressure > 0.0) || !energy_scale_valid ||
              !std::isfinite(energy_linear)) {
            coupled = {StatusCode::numerical_failure,
                       kProductPressureEnergy};
            break;
          }
          local_prediction[0U] = std::max(
              local_prediction[0U],
              std::abs(continuity_linear) / continuity_scale);
          local_prediction[1U] =
              std::max(local_prediction[1U],
                       std::abs(energy_linear) / energy_scale);
        }
      }
    }
    double global_prediction[2U]{};
    coupled = product.reductions.checked_max(
        {local_prediction, 2U}, {global_prediction, 2U}, coupled);
    if (coupled) {
      PressureEnergyLinearPredictionDiagnostic& prediction =
          pressure_energy_linear_predictions[corrector - 1U];
      prediction.normalized_continuity = global_prediction[0U];
      prediction.normalized_energy = global_prediction[1U];
      prediction.valid = true;
    }
  }
#endif
  if (rho_active) {
    const Status rho_closed = rho_schur_ptr->close();
    if (coupled) coupled = rho_closed;
  }
  return product.reductions.consensus(coupled);
}

}  // namespace hundun
