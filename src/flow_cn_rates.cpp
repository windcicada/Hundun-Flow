// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow_trial_detail.hpp"
#include "app_advance_detail.hpp"

namespace hundun {

using plan_detail::append_scalar_halo_views;
using plan_detail::kIbmGradientDonorStage;
using plan_detail::resolve_static_boundary_values;
using plan_detail::restore_scalar_halo_views;

Status ProductDriver::Impl::Trial::finish_cn_rates(CnSweep& cn, int outer_rank, const double (&final_global)[6], RevisionSourceId reference_source, const ConstFaceFluxView& cold_final_flux, const BdfCoefficients& cold_be) {
  // The split solver owns this terminal audit. No legacy C2 certificate
  // or PISO solve count is synthesized for this method.
  const auto cold_terminal_plan = detail::product_mix(
      product.equations.fingerprint(), product.midpoint_enthalpy
          ? UINT64_C(0x434e544845524d31) : UINT64_C(0x434e4245434f4c44));
  const auto cold_audit_state = detail::product_mix(
      cold_terminal_plan, run.transaction.attempt_identity());
  FinalForceCertificate force_certificate;
  // Terminal energy accounting consumes its equation scratch first.
  // Passive transport then reuses that storage with the same flux.
  cn.phase_timer.phase(1);
  status=product.esf.seed_dyn711_mixture(
      {esf_trial.data(),product.fields.esf_fields.size()},
      {run.passive_trial.data(),run.passive_trial.size()});
  status=product.reductions.consensus(status);
  if(status && (!dual_esf || strict_esf))status=solve_cold_passives(cn, cold_final_flux);
  status=product.reductions.consensus(status);
  if(!status)return status;
  cn.phase_timer.phase(9);
  // Final-state rate histories are committed with the state and feed
  // the next predictor. They do not consume or publish another face
  // flux.
  if (status)
    run.attempt_stage = 61U;
  if (status)
    run.halo_views[0U] = trial_velocity;
  if (status)
    status = exchange(product.final_velocity_halo, 61U, 1U);
  if (status)
    trial_velocity = run.halo_views[0U];
  if (status)
    status =
        apply_boundary_ghosts(BoundaryStage::momentum, product.boundary,
                              {&trial_velocity, 1U}, boundary_values);
  status = product.reductions.consensus(status);
  if (status && product.ibm_gradient_donors.has_value()) {
    std::array<FieldView, 1U> donor_fields{trial_velocity};
    status = product.ibm_gradient_donors->exchange(
        kIbmGradientDonorStage,
        {donor_fields.data(), donor_fields.size()});
    trial_velocity = donor_fields[0U];
  }
  status = product.reductions.consensus(status);
  const bool final_rate_path_active = static_cast<bool>(status);
  if (status)
    status = runtime_write_view(product.fields.velocity_gradient,
                                velocity_gradient);
  if (status) {
    const std::array<ConstFieldView, 1U> reads{
        as_const(trial_velocity)};
    const std::array<FieldView, 1U> writes{velocity_gradient};
    status = cartesian_gradient(product.equations.kernels(),
                                {{reads.data(), reads.size()},
                                 {writes.data(), writes.size()},
                                 full_box,
                                 0U,
                                 0U,
                                 3U,
                                 0U,
                                 nullptr});
  }
  if (status && product.ibm_equations.has_value())
    status = product.ibm_equations->correct_velocity_gradient(
        as_const(trial_velocity), velocity_gradient);
  if (status)
    status = runtime_write_view(product.fields.effective_viscosity,
                                effective_viscosity);
  if (status) {
    const TurbulenceUpdateInput turbulence_input{
        as_const(trial_density),
        as_const(molecular_viscosity),
        {},
        velocity_gradient.revision,
        as_const(velocity_gradient)};
    status = product.turbulence.update(
        turbulence_input, effective_viscosity, turbulence_certificate);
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
    append_scalar_halo_views(product.fields, run.species_trial,
                             run.passive_trial, run.halo_views, halo_count);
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
    std::array<FieldView, 4U> derived{
        velocity_gradient, molecular_viscosity, effective_viscosity,
        conductivity};
    status = apply_physical_zero_gradient(
        product.boundary, {derived.data(), derived.size()});
  }
  if (status) {
    for (std::size_t species = 0U; species < run.species_trial.size();
         ++species)
      run.species_accepted[species] = as_const(run.species_trial[species]);
    for (std::size_t passive = 0U; passive < run.passive_trial.size();
         ++passive)
      run.passive_accepted[passive] = as_const(run.passive_trial[passive]);
    status = resolve_static_boundary_values(
        run.communicator, product.boundary, product.boundary_specs,
        product.patch_inlets, product.geometry, product.patch,
        product.thermodynamics, attempt_pressure_reference,
        as_const(trial_density), as_const(trial_velocity),
        as_const(trial_enthalpy),
        {run.species_accepted.data(), run.species_accepted.size()},
        {run.passive_accepted.data(), run.passive_accepted.size()},
        {run.species_values.data(), run.species_values.size()},
        run.boundary_scalars, run.boundary_vectors, run.boundary_normal_gradients,
        false, status);
  }
  status = product.reductions.consensus(status);
  if (status && !product.fields.scalars.empty()) {
    species_index = 0U;
    passive_index = 0U;
    for (std::size_t scalar = 0U;
         scalar < product.fields.scalars.size(); ++scalar) {
      if (product.fields.scalar_roles[scalar] ==
          TransportedScalarRole::species)
        run.halo_views[scalar] = run.species_trial[species_index++];
      else
        run.halo_views[scalar] = run.passive_trial[passive_index++];
    }
    status = apply_boundary_ghosts(
        BoundaryStage::scalar, product.boundary,
        {run.halo_views.data(), product.fields.scalars.size()},
        boundary_values);
    if (status) {
      species_index = 0U;
      passive_index = 0U;
      for (std::size_t scalar = 0U;
           scalar < product.fields.scalars.size(); ++scalar) {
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
        {{},
         trial_temperature,
         {},
         {},
         {},
         molecular_viscosity,
         conductivity,
         enthalpy_diffusivity},
        effective_viscosity, as_const(trial_enthalpy),
        {run.species_accepted.data(), run.species_accepted.size()});
  status = product.reductions.consensus(status);
  if (status && product.ibm_rate_donors.has_value()) {
    halo_count = 0U;
    run.halo_views[halo_count++] = trial_pressure;
    run.halo_views[halo_count++] =
        product.unity_lewis_enthalpy ? trial_enthalpy : trial_temperature;
    run.halo_views[halo_count++] = effective_viscosity;
    append_scalar_halo_views(product.fields, run.species_trial,
                             run.passive_trial, run.halo_views, halo_count);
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

  // These halos were exchanged after the last change to h and Y.
  if (status)
    status = publish_predictor_ghost_authority(
        product.stage_halos[5U], as_const(trial_enthalpy),
        product.equations.thermophysical_predictor().enthalpy_reach(),
        run.trial_enthalpy_ghost);
  for (std::size_t j = 0; j < run.species_trial.size() && status; ++j)
    status = publish_predictor_ghost_authority(
        product.stage_halos[5U], as_const(run.species_trial[j]),
        product.equations.thermophysical_predictor().species_reach(),
        run.trial_species_ghosts[j]);
  status = product.reductions.consensus(status);
  if (!status)
    return status;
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
      status = run.final_flux_writer.published_pending(
          run.transaction, inspected_final_flux);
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
    const std::array<RevisionDependency, 5U> force_dependencies{
        {{AttemptTransaction::field_revision_source(
              product.fields.velocity),
          run.transaction.trial_revision(product.fields.velocity)},
         {AttemptTransaction::field_revision_source(
              product.fields.pressure),
          run.transaction.trial_revision(product.fields.pressure)},
         {AttemptTransaction::field_revision_source(
              product.fields.velocity_gradient),
          velocity_gradient.revision},
         {AttemptTransaction::field_revision_source(
              product.fields.effective_viscosity),
          effective_viscosity.revision},
         {reference_source,
          pressure_reference_certificate.pressure_reference}}};
    if (status) {
      FinalSurfaceState surface_state;
      surface_state.terminal_plan = cold_terminal_plan;
      surface_state.terminal_state = cold_audit_state;
      surface_state.final_flux = cold_final_flux.revision;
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
          {force_dependencies.data(), force_dependencies.size()},
          run.transaction, force_certificate);
      if (status && force_certificate.valid())
        run.pending_force_cache = true;
    }
  }

  status = product.reductions.consensus(status);
  if (!status)
    return status;
  const double rates_begin = MPI_Wtime();
  FieldView enthalpy_rate_output;
  FieldView rate_scratch;
  FieldView scalar_diffusivity;
  if (status)
    status = product.layers.view(
        StateRole::trial, product.fields.enthalpy_nonadvective_rate,
        enthalpy_rate_output);
  species_index = 0U;
  passive_index = 0U;
  for (std::size_t index = 0U;
       index < product.fields.scalar_nonadvective_rates.size() &&
       status;
       ++index) {
    FieldView rate;
    status = product.layers.view(
        StateRole::trial,
        product.fields.scalar_nonadvective_rates[index], rate);
    if (!status)
      break;
    if (product.fields.scalar_roles[index] ==
        TransportedScalarRole::species)
      run.species_rate_output[species_index++] = rate;
    else
      run.passive_rate_output[passive_index++] = rate;
  }
  if (status)
    status = runtime_write_view(
        product.fields.predictor_accepted_advection, rate_scratch);
  if (status)
    status = runtime_write_view(product.fields.scalar_diffusivity,
                                scalar_diffusivity);
  if (status) {
    material.molecular_viscosity = as_const(molecular_viscosity);
    material.effective_viscosity = as_const(effective_viscosity);
    material.thermal_conductivity = as_const(conductivity);
    equation_state.pressure_reference = attempt_pressure_reference;
    status = history(product.fields.rho, equation_state.density);
    if (status)
      status =
          history(product.fields.velocity, equation_state.velocity);
    if (status)
      status = history(product.fields.pressure,
                       equation_state.pressure_perturbation);
    if (status)
      status =
          history(product.fields.enthalpy, equation_state.enthalpy);
    if (status)
      status = history(product.fields.temperature,
                       equation_state.temperature);
    equation_state.independent_species = {run.species_history.data(),
                                          run.species_history.size()};
    equation_state.passive_scalars = {run.passive_history.data(),
                                      run.passive_history.size()};
  }
  if (status && product.esf.enabled()) {
    if(dual_esf) {
      for(int z=0;z<cells.z && status;++z)for(int y=0;y<cells.y && status;++y)for(int x=0;x<cells.x;++x) {
        const Int3 c{x,y,z};
        if(product.topology && !product.topology->is_fluid_global(
            {x+product.patch.begin.x,y+product.patch.begin.y,z+product.patch.begin.z}))continue;
        detail::ProductEsf::DualState published;
        status=product.esf.publish_dual_state_cell(c,
            {esf_trial.data(),product.fields.esf_fields.size()},esf_auxiliary,esf_mean_anchor,
            product.thermodynamics.eos_pressure(attempt_pressure_reference+trial_pressure.unchecked(c,0)),
            trial_enthalpy.unchecked(c,0)-esf_mean_anchor.unchecked(c,product.fields.esf_components-1),
            {trial_velocity.unchecked(c,0),trial_velocity.unchecked(c,1),trial_velocity.unchecked(c,2)},
            product.reaction,product.thermodynamics,{step.accepted_step,step.generation,1},published);
      }
    } else {
    status = product.esf.reconcile(
        {esf_trial.data(), product.fields.esf_fields.size()},
        {run.species_accepted.data(), run.species_accepted.size()},
        as_const(trial_enthalpy), as_const(trial_pressure),
        attempt_pressure_reference, product.reaction,
        product.thermodynamics,
        {step.accepted_step, step.generation, 1});
    }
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
  if (status)
    run.trace_state(step, 61U);
  if (status)
    run.attempt_stage = 62U;
  if (status)
    status = detail::measure_elapsed(run.physics_nanoseconds[0U],
        product.reaction.enabled() && !product.reaction.transport_reaction_enabled(), [&]() noexcept {
      return product.reaction.prepare(
        equation_state, product.thermodynamics, material,
        product.equations.kernels(), product.layers, cells,
        {product.pressure_mg_cell_activity.data(),
         product.pressure_mg_cell_activity.size()},
        step.accepted_step);
    });
  // The persisted rate uses this state, not a borrowed pre-reaction
  // transport iterate (also applies to fresh starts and recovery).
  if (status && product.solid_heat) {
    material.solid_heat=&*product.solid_heat;
    status=product.solid_heat->evaluate(product.transport,equation_state.temperature.trial,
                                        equation_state.independent_species);
  }
  if (status && product.gas_diffusion) {
    material.gas_diffusion=product.gas_diffusion.get();
    status=material.gas_diffusion->update(equation_state,material);
  }
  status = product.reductions.consensus(status);
  if (status)
    status = evaluate_thermophysical_rates(
        product.equations,
        {equation_state, material, as_const(velocity_gradient), cold_be,
         1U, product.reaction.contributions(),
         product.ibm_equations.has_value() ? &*product.ibm_equations
                                           : nullptr,
         product.ibm_equations.has_value() ? &product.turbulence
                                           : nullptr,
         IbmThermalRateClosure::impermeable},
        {enthalpy_rate_output,
         {run.species_rate_output.data(), run.species_rate_output.size()},
         {run.passive_rate_output.data(), run.passive_rate_output.size()},
         rate_scratch,
         scalar_diffusivity},
        rate_certificate);
  if (status)
    run.trace_state(step, 62U);

  status = product.reductions.consensus(status);
  if (!status)
    return status;
  double rate_max[2]{};
  for (int z = 0; z < cells.z && status; ++z)
    for (int y = 0; y < cells.y && status; ++y)
      for (int x = 0; x < cells.x; ++x) {
        Int3 c{x, y, z};
        const double hrate = enthalpy_rate_output.unchecked(c, 0);
        if (!std::isfinite(hrate)) {
          status = {StatusCode::numerical_failure, 17833};
          break;
        }
        rate_max[0] = std::max(rate_max[0], std::abs(hrate));
        for (auto yr : run.species_rate_output) {
          const double v = yr.unchecked(c, 0);
          if (!std::isfinite(v))
            status = {StatusCode::numerical_failure, 17833};
          rate_max[1] = std::max(rate_max[1], std::abs(v));
        }
      }
  status = product.reductions.consensus(status);
  if (!status)
    return status;
  double rate_global[2]{};
  MPI_Allreduce(rate_max, rate_global, 2, MPI_DOUBLE, MPI_MAX,
                run.communicator);
  double rates_s = MPI_Wtime() - rates_begin, max_rates_s{};
  MPI_Allreduce(&rates_s, &max_rates_s, 1, MPI_DOUBLE, MPI_MAX,
                run.communicator);
  if (outer_rank == 0)
    std::fprintf(
        stdout,
        "cold_final_rates status=%u/%u h_max=%.17g Y_max=%.17g "
        "certificate=%d seconds=%.17g velocity=endpoint SGS=endpoint "
        "rate_layer=endpoint step_committed=0\n",
        unsigned(status.code), status.detail, rate_global[0],
        rate_global[1], int(rate_certificate.valid()), max_rates_s);
  if (!rate_certificate.valid())
    return {StatusCode::invalid_plan, 17834};

  run.effective_bdf = cold_be;
  report.cold.momentum_residual = final_global[0];
  report.cold.species_residual = final_global[2];
  report.cold.enthalpy_residual = final_global[1];
  report.cold.solid_velocity_max = final_global[4];
  report.energy_residual = final_global[1];
  report.eos_residual = final_global[3];
  run.pending_pressure_reference = {attempt_pressure_reference,
                                pressure_reference_certificate,
                                cold_audit_state};
  if (!run.pending_pressure_reference.valid() || !run.pending_balance.valid)
    return {StatusCode::invalid_plan, 17836};
  if (product.spray.enabled()) {
    status = product.spray.preflight_commit();
    if (status) run.pending_closed_mass_target = attempt_closed_mass_target;
  }
  if(product.esf.dyn711()) {
    // Terminal statistics contain collectives: agree local participant
    // preflight before every rank enters the statistics branch.
    status=product.reductions.consensus(status);
    if(status)status=detail::measure_elapsed(run.physics_nanoseconds[3U], true, [&]() noexcept {
      return product.esf.finish_dyn711(
        product.reaction,product.turbulence,{esf_trial.data(),product.fields.esf_fields.size()},
        as_const(esf_auxiliary),{run.passive_trial.data(),run.passive_trial.size()},
        as_const(trial_density),as_const(molecular_viscosity),as_const(velocity_gradient));
    });
    status=product.reductions.consensus(status);
  }
  if(product.esf.enabled()) {
    const auto query_status=product.esf.report_queries(run.communicator);
    if(status)status=query_status;
  }
  status = detail::review_attempt(run.communicator, run.transaction, status, prepared);
  if (outer_rank == 0)
    std::fprintf(
        stdout,
        "cold_commit_preflight status=%u/%u prepared=%d "
        "accepted_decision=%d force_enabled=%d force_pending=%d "
        "history=endpoint SGS_solve=midpoint momentum=CN "
        "mass_species=BE enthalpy=%s step_committed=0\n",
        unsigned(status.code), status.detail, int(prepared.valid()),
        int(prepared.valid() &&
            prepared.decision() == AttemptFinishDecision::accept),
        int(run.final_force_cache.has_value()), int(run.pending_force_cache),
        product.midpoint_enthalpy ? "CN" : "BE");
  return status;
}

}  // namespace hundun
