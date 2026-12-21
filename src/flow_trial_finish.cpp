// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow_trial_detail.hpp"
#include "app_advance_detail.hpp"

namespace hundun {

using plan_detail::append_scalar_halo_views;
using plan_detail::convective_cfl_acceptance_status;
using plan_detail::kCoupledStateTerminalStage;
using plan_detail::kIbmGradientDonorStage;
using plan_detail::kProductBinding;
using plan_detail::kProductPressureEnergy;
using plan_detail::local_pressure_outlet_closure;
using plan_detail::make_pressure_face_views;
using plan_detail::resolve_static_boundary_values;
using plan_detail::restore_scalar_halo_views;

Status ProductDriver::Impl::Trial::finish_pressure() {
  // Re-evaluate the complete conservative energy equation against the exact
  // EOS state and the actual C2 pending flux.  This is the nonlinear closure
  // gate for the quasi-Newton Schur certificate; it is intentionally formed
  // before audit_pending_final so energy participates in the same terminal
  // accept/reject decision as continuity and EOS.
  double local_normalized_energy_residual = 0.0;
  ConstFaceFluxView terminal_energy_flux;
  if (status)
    status = refresh_coupled_state(
        kCoupledStateTerminalStage,
        BoundaryThermophysicalGhostPhase::terminal, status);
  if (status) status = revise_pressure_energy_workspaces();
  if (status)
    status = product.coupler.inspect_corrected_pending(
        corrected_two, run.pending_flux, terminal_energy_flux);
  status = product.reductions.consensus(status);
  if (status)
    status = assemble_pressure_energy_residual_from_flux(
        terminal_energy_flux,
        EquationAssemblyScope::final_conservative);
  if (status) {
    Status local_energy_status;
    std::size_t offset = 0U;
    for (std::int32_t z = 0; z < cells.z && local_energy_status; ++z) {
      for (std::int32_t y = 0; y < cells.y && local_energy_status; ++y) {
        for (std::int32_t x = 0; x < cells.x; ++x, ++offset) {
          if (!pressure_energy_active(offset)) continue;
          const Int3 cell{x, y, z};
          const double volume =
              detail::cell_volume(product.equations.kernels(), cell);
          const double rho = trial_density.unchecked(cell, 0U);
          const double h = trial_enthalpy.unchecked(cell, 0U);
          const double temperature =
              trial_temperature.unchecked(cell, 0U);
          const double cp = heat_capacity.unchecked(cell, 0U);
          const double p_abs = attempt_pressure_reference +
                               trial_pressure.unchecked(cell, 0U);
          double scale = 0.0;
          const bool scale_valid = pressure_energy_temporal_scale(
              attempt_pressure_reference, as_const(trial_density),
              as_const(trial_enthalpy), as_const(trial_pressure), cell,
              volume, scale);
          const double residual =
              pressure_energy_r_e.unchecked(cell, 0U);
          const double metric = std::abs(residual) / scale;
          if (!std::isfinite(volume) || !(volume > 0.0) ||
              !std::isfinite(rho) || !(rho > 0.0) ||
              !std::isfinite(h) || !std::isfinite(temperature) ||
              !(temperature > 0.0) || !std::isfinite(cp) ||
              !(cp > 0.0) || !std::isfinite(p_abs) || !(p_abs > 0.0) ||
              !scale_valid ||
              !std::isfinite(residual) || !std::isfinite(metric)) {
            local_energy_status = {StatusCode::rejected_step,
                                   kProductPressureEnergy};
            break;
          }
          local_normalized_energy_residual =
              std::max(local_normalized_energy_residual, metric);
        }
      }
    }
    status = product.reductions.consensus(local_energy_status);
  }

  double local_boundary_closure_residual = 0.0;
  std::uint64_t local_boundary_closure_samples = 0U;
  if (status && pressure_reference_certificate.kind !=
                    PressureReferenceKind::closed_mass) {
    status = apply_boundary_ghosts(BoundaryStage::pressure, product.boundary,
                                   {&trial_pressure, 1U}, boundary_values);
    if (status)
      status = local_pressure_outlet_closure(
          product.boundary, product.boundary_specs, as_const(trial_pressure),
          attempt_pressure_reference, local_boundary_closure_residual,
          local_boundary_closure_samples);
  }

  if (status) status = runtime_write_view(product.fields.eos_density, eos_density);
  if (status) {
    // At frozen h/Y, ideal-gas rho is affine in local absolute pressure;
    // re-evaluation remains the independent terminal EOS oracle.
    for (std::int32_t z = 0; z < cells.z && status; ++z) {
      for (std::int32_t y = 0; y < cells.y && status; ++y) {
        for (std::int32_t x = 0; x < cells.x; ++x) {
          const Int3 cell{x, y, z};
          for (std::size_t species = 0U; species < run.species_trial.size();
               ++species)
            run.species_values[species] =
                run.species_trial[species].unchecked(cell, 0U);
          ThermoState thermo;
          status = product.thermodynamics.evaluate_from_reference_pressure(
              attempt_pressure_reference,
              trial_pressure.unchecked(cell, 0U),
              trial_enthalpy.unchecked(cell, 0U),
              {run.species_values.data(), run.species_values.size()},
              {trial_velocity.unchecked(cell, 0U),
               trial_velocity.unchecked(cell, 1U),
               trial_velocity.unchecked(cell, 2U)},
              thermo, trial_temperature.unchecked(cell, 0U));
          if (!status) break;
          eos_density.unchecked(cell, 0U) = thermo.rho;
        }
      }
    }
  }
  PisoTerminalAuditInput audit;
  if (status) {
    run.begin_timed_stage(60U);
    run.trace_state(step, 56U);
    run.attempt_stage = 60U;
  }
  audit.correction = corrected_two;
  audit.pressure_reference = pressure_reference_certificate;
  audit.density = as_const(trial_density);
  audit.eos_density = as_const(eos_density);
  audit.density_accepted = rho_history.accepted;
  audit.density_previous =
      run.effective_bdf.order == 2U ? rho_history.previous : ConstFieldView{};
  audit.pressure_perturbation = as_const(trial_pressure);
  audit.drho_dp_h_y =
      pressure_energy_candidate_scope
          ? candidate_loop_two.replay.exact.pressure_compressibility
          : as_const(compressibility);
  audit.bdf = run.effective_bdf;
  audit.step_dt = step.dt;
  audit.convective_cfl_limit = product.time.spec().convective_cfl_limit();
  audit.convective_cfl_definition = product.time.spec().convective_cfl_definition;
  audit.mass_source = coupled_mass_source;
  audit.closed_mass_target = attempt_closed_mass_target;
  audit.boundary_closure_residual = local_boundary_closure_residual;
  audit.boundary_closure_samples = local_boundary_closure_samples;
  audit.energy_residual = local_normalized_energy_residual;
  // Terminal audit must consume the exact activity storage certified by the
  // C2 correction, not an equal-valued copy owned by the topology plan.
  audit.active = pressure_energy_activity.cells;
  audit.thermophysical_boundary = {
      run.boundary_thermo_certificate,
      {attempt_pressure_reference, as_const(trial_pressure),
       as_const(trial_enthalpy),
       {run.species_accepted.data(), run.species_accepted.size()},
       as_const(trial_density), BoundaryThermophysicalClosureKind::physical_inlet_face}};
  PisoTerminalCertificate terminal;
  FinalForceCertificate force_certificate;
  if (terminal_path_active)
    status = product.coupler.audit_pending_final(
        audit, run.pending_flux, product.reductions, report, terminal, status);
  // The terminal audit has reconstructed the committed value from the exact
  // C2 density and final mass flux.  Apply the ceiling before state/flux
  // publication: fixed scientific cases fail fatally instead of silently
  // changing dt=0.006, while adaptive cases reject this attempt so the time
  // controller can retry at its recorded smaller step.
  if (status) {
    status = convective_cfl_acceptance_status(
        product.time.spec().control,
        report.committed_convective_cfl.admitted_max(),
        report.committed_convective_cfl_limit);
  }
  const RevisionSourceId pressure_reference_revision_source =
      static_cast<RevisionSourceId>(product.layers.field_count() + 1U);
  if (status &&
      (!terminal.valid() ||
       !same_pressure_reference(terminal.pressure_reference,
                                pressure_reference_certificate)))
    status = {StatusCode::invalid_plan, kProductBinding};
  if (status)
    status = run.transaction.bind_dependency(
        {pressure_reference_revision_source,
         terminal.pressure_reference.pressure_reference});
  status = product.reductions.consensus(status);

  if (status && run.scalar_remap.has_value()) {
    run.attempt_stage = 65U;
    const auto remap_start = std::chrono::steady_clock::now();
    halo_count = 0U;
    append_scalar_halo_views(product.fields, run.species_trial, run.passive_trial,
                             run.halo_views, halo_count);
    status = run.scalar_remap->solve(
        product.equations.kernels(), as_const(trial_density),
        as_const(trial_velocity), terminal_energy_flux, {run.halo_views.data(), halo_count},
        pressure_energy_activity.cells, boundary_values, product.reductions,
        run.scalar_remap_report,!target_species_route);
    if (status && target_species_route)
      status = solve_coupling_species(terminal_energy_flux, true);
    run.scalar_remap_nanoseconds = static_cast<std::uint64_t>(
        std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now() - remap_start).count());
    // Keep the exact p/h/EOS-certified composition if its conservative
    // equation is already closed. Otherwise reject ONLY this uncommitted
    // coupling iterate; advance() repeats at the SAME time/dt with the new
    // composition guess. This is not a time-controller retry or a commit.
    if (status && run.scalar_remap_report.initial_species_residual >
                      detail::ScalarMassRemap::composition_tolerance) {
      status = {StatusCode::rejected_step, detail::ScalarMassRemap::kRecouple};
    }
    if (status) {
      // A changed passive field also needs a new revision: later rate/ghost
      // certificates must not describe the pre-remap interior.
      for (std::size_t s = 0U; s < product.fields.scalars.size() && status; ++s)
        if (product.fields.scalar_roles[s] == TransportedScalarRole::passive_scalar) {
          status = run.transaction.revise_trial(product.fields.scalars[s]);
          if (status) status = product.layers.view(StateRole::trial,
              product.fields.scalars[s], run.halo_views[s]);
        }
    }
    if (status) {
      run.scalar_remap->copy_solution({run.halo_views.data(), halo_count},
                                  TransportedScalarRole::passive_scalar);
      restore_scalar_halo_views(product.fields, run.halo_views, 0U,
                                run.species_trial, run.passive_trial);
      for (std::size_t s = 0U; s < run.passive_trial.size(); ++s)
        run.passive_history[s].trial = as_const(run.passive_trial[s]);
    }
  }

  // Final-state rate histories are committed with the state and feed the
  // next predictor. They do not consume or publish another face flux.
  if (status) run.attempt_stage = 61U;
  if (status) run.halo_views[0U] = trial_velocity;
  if (status) status = exchange(product.final_velocity_halo, 61U, 1U);
  if (status) trial_velocity = run.halo_views[0U];
  if (status)
    status = apply_boundary_ghosts(BoundaryStage::momentum, product.boundary,
                                   {&trial_velocity, 1U}, boundary_values);
  status = product.reductions.consensus(status);
  if (status && product.ibm_gradient_donors.has_value()) {
    std::array<FieldView, 1U> donor_fields{trial_velocity};
    status = product.ibm_gradient_donors->exchange(
        kIbmGradientDonorStage, {donor_fields.data(), donor_fields.size()});
    trial_velocity = donor_fields[0U];
  }
  status = product.reductions.consensus(status);
  const bool final_rate_path_active = static_cast<bool>(status);
  if (status) status = runtime_write_view(product.fields.velocity_gradient,
                                          velocity_gradient);
  if (status) {
    const std::array<ConstFieldView, 1U> reads{as_const(trial_velocity)};
    const std::array<FieldView, 1U> writes{velocity_gradient};
    status = cartesian_gradient(
        product.equations.kernels(),
        {{reads.data(), reads.size()}, {writes.data(), writes.size()},
         full_box, 0U, 0U, 3U, 0U, nullptr});
  }
  if (status && product.ibm_equations.has_value())
    status = product.ibm_equations->correct_velocity_gradient(
        as_const(trial_velocity), velocity_gradient);
  if (status)
    status = runtime_write_view(product.fields.effective_viscosity,
                                effective_viscosity);
  if (status) {
    const TurbulenceUpdateInput turbulence_input{
        as_const(trial_density), as_const(molecular_viscosity), {},
        velocity_gradient.revision, as_const(velocity_gradient)};
    status = product.turbulence.update(turbulence_input, effective_viscosity,
                                       turbulence_certificate);
  }
  if (final_rate_path_active)
    status = refresh_live_effective_thermal_ghosts(60U, status);
  else
    status = product.reductions.consensus(status);
  const std::size_t final_rate_halo_count =
      7U + product.fields.scalars.size();
  if (status) {
    halo_count = 0U;
    run.halo_views[halo_count++] = trial_pressure;
    run.halo_views[halo_count++] = trial_enthalpy;
    run.halo_views[halo_count++] = trial_temperature;
    run.halo_views[halo_count++] = velocity_gradient;
    run.halo_views[halo_count++] = molecular_viscosity;
    run.halo_views[halo_count++] = effective_viscosity;
    run.halo_views[halo_count++] = conductivity;
    append_scalar_halo_views(product.fields, run.species_trial, run.passive_trial,
                             run.halo_views, halo_count);
  }
  if (final_rate_path_active)
    status = exchange(product.stage_halos[5U], 60U,
                      final_rate_halo_count, status);
  if (status) {
    trial_pressure = run.halo_views[0U];
    trial_enthalpy = run.halo_views[1U];
    trial_temperature = run.halo_views[2U];
    velocity_gradient = run.halo_views[3U];
    molecular_viscosity = run.halo_views[4U];
    effective_viscosity = run.halo_views[5U];
    conductivity = run.halo_views[6U];
    restore_scalar_halo_views(product.fields, run.halo_views, 7U,
                              run.species_trial, run.passive_trial);
    std::array<FieldView, 4U> derived{velocity_gradient,
                                     molecular_viscosity,
                                     effective_viscosity, conductivity};
    status = apply_physical_zero_gradient(
        product.boundary, {derived.data(), derived.size()});
  }
  if (status) {
    for (std::size_t species = 0U; species < run.species_trial.size(); ++species)
      run.species_accepted[species] = as_const(run.species_trial[species]);
    for (std::size_t passive = 0U; passive < run.passive_trial.size(); ++passive)
      run.passive_accepted[passive] = as_const(run.passive_trial[passive]);
    status = resolve_static_boundary_values(
        run.communicator, product.boundary, product.boundary_specs, product.patch_inlets,
        product.geometry, product.patch, product.thermodynamics,
        attempt_pressure_reference, as_const(trial_density),
        as_const(trial_velocity), as_const(trial_enthalpy),
        {run.species_accepted.data(), run.species_accepted.size()},
        {run.passive_accepted.data(), run.passive_accepted.size()},
        {run.species_values.data(), run.species_values.size()}, run.boundary_scalars,
        run.boundary_vectors, run.boundary_normal_gradients, false, status);
  }
  status = product.reductions.consensus(status);
  if (status && !product.fields.scalars.empty()) {
    species_index = 0U;
    passive_index = 0U;
    for (std::size_t scalar = 0U; scalar < product.fields.scalars.size();
         ++scalar) {
      if (product.fields.scalar_roles[scalar] ==
          TransportedScalarRole::species)
        run.halo_views[scalar] = run.species_trial[species_index++];
      else
        run.halo_views[scalar] = run.passive_trial[passive_index++];
    }
    status = apply_boundary_ghosts(
        BoundaryStage::scalar, product.boundary,
        {run.halo_views.data(), product.fields.scalars.size()}, boundary_values);
    if (status) {
      species_index = 0U;
      passive_index = 0U;
      for (std::size_t scalar = 0U; scalar < product.fields.scalars.size();
           ++scalar) {
        if (product.fields.scalar_roles[scalar] ==
            TransportedScalarRole::species) {
          run.species_trial[species_index] = run.halo_views[scalar];
          run.species_accepted[species_index] =
              as_const(run.species_trial[species_index]);
          ++species_index;
        } else {
          run.passive_trial[passive_index] = run.halo_views[scalar];
          run.passive_accepted[passive_index] =
              as_const(run.passive_trial[passive_index]);
          ++passive_index;
        }
      }
    }
  }
  status = product.reductions.consensus(status);
  if (status)
    status = BoundaryThermophysicalFaceClosure::refresh_inlet_material(
        product.boundary, product.thermodynamics, product.transport,
        attempt_pressure_reference, as_const(trial_pressure),
        {{}, trial_temperature, {}, {}, {}, molecular_viscosity, conductivity,
         enthalpy_diffusivity}, effective_viscosity);
  status = product.reductions.consensus(status);
  if (status && product.ibm_rate_donors.has_value()) {
    halo_count = 0U;
    run.halo_views[halo_count++] = trial_pressure;
    run.halo_views[halo_count++] =
        product.unity_lewis_enthalpy ? trial_enthalpy : trial_temperature;
    run.halo_views[halo_count++] = effective_viscosity;
    append_scalar_halo_views(product.fields, run.species_trial, run.passive_trial,
                             run.halo_views, halo_count);
    status = product.ibm_rate_donors->exchange(
        161U, {run.halo_views.data(), halo_count});
    if (status) {
      trial_pressure = run.halo_views[0U];
      (product.unity_lewis_enthalpy ? trial_enthalpy : trial_temperature) =
          run.halo_views[1U];
      effective_viscosity = run.halo_views[2U];
      restore_scalar_halo_views(product.fields, run.halo_views, 3U,
                                run.species_trial, run.passive_trial);
    }
  }
  status = product.reductions.consensus(status);
  if (status && run.final_force_cache.has_value()) {
    if (product.ibm_force_donors.has_value()) {
      std::array<FieldView, 4U> donor_fields{
          trial_velocity, trial_pressure, velocity_gradient,
          effective_viscosity};
      status = product.ibm_force_donors->exchange(
          160U, {donor_fields.data(), donor_fields.size()});
      trial_velocity = donor_fields[0U];
      trial_pressure = donor_fields[1U];
      velocity_gradient = donor_fields[2U];
      effective_viscosity = donor_fields[3U];
    }
    status = product.reductions.consensus(status);
    ConstFaceFluxView inspected_final_flux;
    if (status)
      status = product.coupler.inspect_pending_final(
          terminal, run.pending_flux, inspected_final_flux);
    if (status)
      status = run.transaction.bind_dependency(
          {AttemptTransaction::field_revision_source(
               product.fields.velocity_gradient),
           velocity_gradient.revision});
    if (status)
      status = run.transaction.bind_dependency(
          {AttemptTransaction::field_revision_source(
               product.fields.effective_viscosity),
           effective_viscosity.revision});
    const std::array<RevisionDependency, 5U> force_dependencies{{
        {AttemptTransaction::field_revision_source(product.fields.velocity),
         run.transaction.trial_revision(product.fields.velocity)},
        {AttemptTransaction::field_revision_source(product.fields.pressure),
         run.transaction.trial_revision(product.fields.pressure)},
        {AttemptTransaction::field_revision_source(
             product.fields.velocity_gradient),
         velocity_gradient.revision},
        {AttemptTransaction::field_revision_source(
             product.fields.effective_viscosity),
         effective_viscosity.revision},
        {pressure_reference_revision_source,
         terminal.pressure_reference.pressure_reference}}};
    if (status) {
      FinalSurfaceState surface_state;
      surface_state.terminal_plan = terminal.plan;
      surface_state.terminal_state = terminal.audit_state;
      surface_state.final_flux = terminal.final_flux;
      surface_state.face_flux = inspected_final_flux;
      surface_state.final_velocity = as_const(trial_velocity);
      surface_state.pressure_perturbation = as_const(trial_pressure);
      surface_state.velocity_gradient = as_const(velocity_gradient);
      surface_state.effective_viscosity = as_const(effective_viscosity);
      surface_state.gradient_authority = make_derived_revision_tuple(
          surface_state.final_velocity, product.geometry, product.patch,
          product.boundary.revision(),
          product.boundary.semantic_fingerprint(),
          turbulence_certificate.state, turbulence_certificate.plan);
      surface_state.turbulence = turbulence_certificate;
      surface_state.geometry = product.geometry.topology_revision();
      surface_state.pressure_reference = attempt_pressure_reference;
      status = run.final_force_cache->prepare(
          surface_state,
          {force_dependencies.data(), force_dependencies.size()}, run.transaction,
          force_certificate);
      if (status && force_certificate.valid()) run.pending_force_cache = true;
    }
  }
  FieldView enthalpy_rate_output;
  FieldView rate_scratch;
  FieldView scalar_diffusivity;
  if (status)
    status = product.layers.view(StateRole::trial,
                                 product.fields.enthalpy_nonadvective_rate,
                                 enthalpy_rate_output);
  species_index = 0U;
  passive_index = 0U;
  for (std::size_t index = 0U;
       index < product.fields.scalar_nonadvective_rates.size() && status;
       ++index) {
    FieldView rate;
    status = product.layers.view(
        StateRole::trial, product.fields.scalar_nonadvective_rates[index],
        rate);
    if (!status) break;
    if (product.fields.scalar_roles[index] ==
        TransportedScalarRole::species)
      run.species_rate_output[species_index++] = rate;
    else
      run.passive_rate_output[passive_index++] = rate;
  }
  if (status)
    status = runtime_write_view(product.fields.predictor_accepted_advection,
                                rate_scratch);
  if (status)
    status = runtime_write_view(product.fields.scalar_diffusivity,
                                scalar_diffusivity);
  if (status) {
    material.molecular_viscosity = as_const(molecular_viscosity);
    material.effective_viscosity = as_const(effective_viscosity);
    material.thermal_conductivity = as_const(conductivity);
    equation_state.pressure_reference = attempt_pressure_reference;
    status = history(product.fields.rho, equation_state.density);
    if (status) status = history(product.fields.velocity, equation_state.velocity);
    if (status)
      status = history(product.fields.pressure,
                       equation_state.pressure_perturbation);
    if (status) status = history(product.fields.enthalpy, equation_state.enthalpy);
    if (status)
      status = history(product.fields.temperature, equation_state.temperature);
    equation_state.independent_species = {run.species_history.data(),
                                          run.species_history.size()};
    equation_state.passive_scalars = {run.passive_history.data(),
                                      run.passive_history.size()};
  }
  if (status && product.esf.enabled()) {
    status = product.esf.reconcile(
        {esf_trial.data(), product.fields.esf_fields.size()},
        {run.species_accepted.data(), run.species_accepted.size()},
        as_const(trial_enthalpy), as_const(trial_pressure),
        attempt_pressure_reference, product.reaction, product.thermodynamics,
        {step.accepted_step, step.generation, 1});
    FieldView cache;
    if (status)
      status = product.layers.view(StateRole::trial,
                                   product.fields.esf_transport, cache);
    if (status)
      status = product.esf.cache_transport(
          cache, as_const(trial_density), as_const(molecular_viscosity),
          as_const(effective_viscosity), as_const(conductivity),
          as_const(heat_capacity));
  }
  ThermophysicalRateCertificate rate_certificate;
  if (status) run.trace_state(step, 61U);
  if (status) run.attempt_stage = 62U;
  if (status)
    status = detail::measure_elapsed(run.physics_nanoseconds[0U],
        product.reaction.enabled() && !product.reaction.transport_reaction_enabled(), [&]() noexcept {
      return product.reaction.prepare(equation_state, product.thermodynamics,
        material, product.equations.kernels(), product.layers, cells,
        {product.pressure_mg_cell_activity.data(), product.pressure_mg_cell_activity.size()}, step.accepted_step);
    });
  status = product.reductions.consensus(status);
  if (status)
    status = evaluate_thermophysical_rates(
        product.equations,
        {equation_state, material, as_const(velocity_gradient), run.effective_bdf,
         1U,
         product.reaction.contributions(), product.ibm_equations.has_value() ? &*product.ibm_equations
                                               : nullptr,
         product.ibm_equations.has_value() ? &product.turbulence : nullptr,
         product.time.spec().scheme == TimeScheme::cn_be
             ? IbmThermalRateClosure::impermeable
             : IbmThermalRateClosure::reconstructed_zero_normal},
        {enthalpy_rate_output,
         {run.species_rate_output.data(), run.species_rate_output.size()},
         {run.passive_rate_output.data(), run.passive_rate_output.size()},
         rate_scratch, scalar_diffusivity},
        rate_certificate);
  if (status) run.trace_state(step, 62U);
  // The final conservative mass flux is published only against the complete
  // same-target thermodynamic state.  Omitting h/T would allow a stale
  // pressure-only correction certificate to publish after EOS closure had
  // changed the face-density authority.
  const std::size_t expected_final_dependencies =
      6U + run.species_trial.size();
  if (status &&
      run.final_dependencies.size() != expected_final_dependencies)
    status = {StatusCode::invalid_plan, kProductBinding};
  if (status) {
    run.final_dependencies[0U] = {
        AttemptTransaction::field_revision_source(product.fields.rho),
        run.transaction.trial_revision(product.fields.rho)};
    run.final_dependencies[1U] = {
        AttemptTransaction::field_revision_source(product.fields.velocity),
        run.transaction.trial_revision(product.fields.velocity)};
    run.final_dependencies[2U] = {
        AttemptTransaction::field_revision_source(product.fields.pressure),
        run.transaction.trial_revision(product.fields.pressure)};
    run.final_dependencies[3U] = {
        AttemptTransaction::field_revision_source(product.fields.enthalpy),
        run.transaction.trial_revision(product.fields.enthalpy)};
    run.final_dependencies[4U] = {
        AttemptTransaction::field_revision_source(product.fields.temperature),
        run.transaction.trial_revision(product.fields.temperature)};
    std::size_t dependency = 5U;
    for (std::size_t scalar = 0U; scalar < product.fields.scalars.size();
         ++scalar) {
      if (product.fields.scalar_roles[scalar] !=
          TransportedScalarRole::species)
        continue;
      const FieldId field = product.fields.scalars[scalar];
      run.final_dependencies[dependency++] = {
          AttemptTransaction::field_revision_source(field),
          run.transaction.trial_revision(field)};
    }
    if (dependency != expected_final_dependencies - 1U) {
      status = {StatusCode::invalid_plan, kProductBinding};
    } else {
      run.final_dependencies[dependency] = {
          pressure_reference_revision_source,
          terminal.pressure_reference.pressure_reference};
    }
  }
  status = product.reductions.consensus(status);
  if (status)
    run.attempt_stage = 63U;
  if (status)
    status = product.coupler.publish_pending_final(
        terminal,
        {run.final_dependencies.data(), run.final_dependencies.size()},
        {run.species_accepted.data(), run.species_accepted.size()},
        product.reductions,
        run.final_flux_writer, run.pending_flux);
  // Candidate/flux publication no longer borrows the momentum coefficient
  // scratch. Reassemble on the final thermodynamic/velocity/transport state,
  // while a failure can still reject the entire uncommitted time step.
  if (status) run.attempt_stage = 64U;
  detail::LocalPhaseTimer<3U> final_audit_timer(run.final_audit_nanoseconds);
  if (status)
    status = runtime_write_view(product.fields.momentum_diagonal,
                                momentum_diagonal);
  if (status)
    status = runtime_write_view(product.fields.momentum_rhs, momentum_rhs);
  if (status)
    status = runtime_write_view(product.fields.momentum_residual,
                                momentum_residual);
  if (status)
    status = make_pressure_face_views(product.pressure_face_storage, cells,
                                      x_coefficient, y_coefficient, z_coefficient);
  if (status) {
    assembly.scope = EquationAssemblyScope::final_conservative;
    assembly.mass_flux = terminal_energy_flux;
    assembly.face_flux = terminal_energy_flux.revision;
    assembly.face_flux_authority = terminal_energy_flux.certificate.authority();
    assembly.face_flux_storage = terminal_energy_flux.certificate.storage();
    assembly.face_flux_revision_domain =
        terminal_energy_flux.certificate.revision_domain();
    assembly.provisional_mass_flux = false;
    EquationAssemblyCertificate final_momentum;
    status = assemble_momentum(
        product.equations.momentum(), equation_state, material,
        as_const(velocity_gradient), momentum_contributions, assembly,
        {momentum_diagonal, momentum_rhs, momentum_residual, x_coefficient,
         y_coefficient, z_coefficient},
        final_momentum);
  }
  int diagnostic_rank = -1;
  if (status && MPI_Comm_rank(run.communicator, &diagnostic_rank) != MPI_SUCCESS)
    status = {StatusCode::mpi_failure, kProductBinding};
  status = product.reductions.consensus(status);
  final_audit_timer.phase(1U);
  if (status)
    status = detail::collect_terminal_equations(
        product.equations.kernels(), equation_state, run.effective_bdf,
        terminal_energy_flux, as_const(momentum_residual),
        as_const(pressure_energy_r_e), pressure_energy_activity.cells,
        product.reductions, run.terminal_equations, product.geometry.global_cells(),
        product.patch, diagnostic_rank, product.topology.has_value()
            ? product.topology->interface_cells() : Span<const std::uint32_t>{});
  final_audit_timer.phase(2U);
  // Candidate enthalpy physical corners remain cold-initialised thermal
  // inputs for the next closure. Do not use that field for non-thermal
  // scratch. The completed momentum HbyA workspace is overwritten in full
  // by the next momentum predictor before another coupler consumes it.
  if (status)
    status = runtime_write_view(product.fields.h_by_a,
                                momentum_low_order_rhs_delta);
  if (status)
    status = runtime_write_view(product.fields.pressure_energy_e_p,
                                pressure_energy_e_p);
  if (status)
    status = detail::collect_boundary_balance(
        product.equations.enthalpy(), product.equations.kernels(),
        product.schemes, product.boundary,
        equation_state, material, as_const(velocity_gradient), run.effective_bdf,
        terminal_energy_flux, pressure_energy_activity.cells,
        momentum_low_order_rhs_delta, pressure_energy_e_p,
        run.time.accepted_step(), run.balance_history, product.reductions,
        run.conservation, run.pending_balance,
        product.ibm_equations ? &*product.ibm_equations : nullptr,
        nullptr, false, nullptr, phase_sources);
  final_audit_timer.stop();
  if (status) {
    run.begin_timed_stage(70U);
    run.attempt_stage = 70U;
  }
  // Finalize the solve report while the epoch is still an attempt-local,
  // stateless validator.  A failure here must participate in transaction
  // consensus rather than being discovered after state rotation.
  if (status && !pressure_energy_candidate_scope) {
    // This boundary branch still solves the coupled C2 system. It has no
    // extra refinement loop, but the exact terminal component audits above
    // have now passed. Publish that outcome without inventing another solve.
    report.pressure_energy_refinement_termination =
        PressureEnergyRefinementTermination::component_residuals_converged;
  }
  if (status && product.spray.enabled()) {
    status = product.spray.preflight_commit();
    if (status)
      run.pending_closed_mass_target = attempt_closed_mass_target;
  }
  if (status) status = solve_epoch.finalize(report);
  if (status)
    run.pending_pressure_reference = {
        attempt_pressure_reference, terminal.pressure_reference,
        terminal.audit_state};
  status = detail::review_attempt(run.communicator, run.transaction, status, prepared);
  run.finish_stage_timings();
  return status;
}

}  // namespace hundun
