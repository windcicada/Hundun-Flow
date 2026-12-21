// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow_trial_detail.hpp"

namespace hundun {

using plan_detail::append_scalar_halo_views;
using plan_detail::restore_scalar_halo_views;

void ProductDriver::Impl::Trial::predict_thermo() {
  ThermophysicalPredictorInput predictor_input;
  predictor_input.mass_source = coupled_mass_source;
  predictor_input.dt = step.dt;
  predictor_input.bdf = run.effective_bdf;
  predictor_input.time = step.generation;
  predictor_input.geometry = product.geometry.topology_revision();
  predictor_input.boundary = product.boundary.revision();
  predictor_input.transport = product.transport.fingerprint();
  predictor_input.cell_activity = product.topology.has_value()
      ? product.topology->region() : Span<const std::uint8_t>{};
  predictor_input.density_accepted = rho_history.accepted;
  predictor_input.density_previous =
      run.effective_bdf.order == 2U ? rho_history.previous : ConstFieldView{};
  predictor_input.enthalpy_accepted = enthalpy_history.accepted;
  predictor_input.enthalpy_previous =
      run.effective_bdf.order == 2U ? enthalpy_history.previous
                                : ConstFieldView{};
  predictor_input.species_accepted = {run.species_accepted.data(),
                                      run.species_accepted.size()};
  predictor_input.species_previous = {run.species_previous.data(),
                                      run.species_previous.size()};
  predictor_input.passive_scalars_accepted = {run.passive_accepted.data(),
                                              run.passive_accepted.size()};
  predictor_input.passive_scalars_previous = {run.passive_previous.data(),
                                              run.passive_previous.size()};
  predictor_input.mass_flux_accepted = accepted_flux;
  predictor_input.mass_flux_previous = previous_flux;
  predictor_input.enthalpy_nonadvective_rhs = {
      enthalpy_rate_history.accepted,
      run.effective_bdf.order == 2U ? enthalpy_rate_history.previous
                                : ConstFieldView{}};
  if (product.spray.enabled())
    predictor_input.enthalpy_nonadvective_rhs.current =
        as_const(spray_enthalpy);
  predictor_input.species_nonadvective_rhs = {
      run.species_rate_history.data(), run.species_rate_history.size()};
  predictor_input.passive_scalar_nonadvective_rhs = {
      run.passive_rate_history.data(), run.passive_rate_history.size()};
  if (product.spray.enabled() && product.esf.enabled()) {
    predictor_input.enthalpy_nonadvective_rhs.accepted = as_const(post_h_rate);
    predictor_input.post_source_transport = {
        product.spray.fingerprint(),
        step.generation,
        as_const(post_h),
        {post_species_read.data(), run.species_accepted.size()},
        {post_passive_read.data(), run.passive_accepted.size()},
        post_h_ghost,
        {post_species_ghosts.data(), run.species_accepted.size()},
        {post_passive_ghosts.data(), run.passive_accepted.size()}};
  }
  predictor_input.enthalpy_ghosts = run.enthalpy_ghosts;
  predictor_input.implicit_scalar_seed=cold_method;
  MixtureTransportFaces predictor_mixture;
  if (status && product.esf.common_transport() && !cold_method) {
    auto gamma = product.spray.enabled() ? as_const(post_cache) : esf_transport;
    gamma.components = 1;
    status = product.esf.prepare_mixture_faces(product.equations.kernels(),
        product.thermodynamics,
        {product.spray.enabled() ? post_species_read.data() : run.species_accepted.data(),
         run.species_accepted.size()},
        product.spray.enabled() ? as_const(post_h) : enthalpy_history.accepted,
        gamma, accepted_flux, step.generation, predictor_mixture);
    predictor_input.mixture_transport = &predictor_mixture;
    predictor_input.mixture_mass_diffusivity = gamma;
  }
  predictor_input.temperature_accepted=temperature_history.accepted;
  predictor_input.temperature_previous=run.effective_bdf.order==2U ? temperature_history.previous : ConstFieldView{};
  predictor_input.temperature_ghosts=run.temperature_ghosts;
  predictor_input.species_ghosts = {run.species_ghosts.data(),
                                    run.species_ghosts.size()};
  predictor_input.passive_scalar_ghosts = {run.passive_ghosts.data(),
                                           run.passive_ghosts.size()};
  ThermophysicalPredictorOutput predictor_output{
      trial_enthalpy,
      {run.species_trial.data(), run.species_trial.size()},
      trial_density,
      predictor_n,
      predictor_nm1,
      {run.passive_trial.data(), run.passive_trial.size()},
      predictor_low_density,
      predictor_low_enthalpy,
      {run.species_low.data(), run.species_low.size()},
      {run.passive_low.data(), run.passive_low.size()},
      provisional_flux};

  halo_count = 0U;
  if (status) run.halo_views[halo_count++] = predictor_low_enthalpy;
  for (FieldView value : run.species_low) run.halo_views[halo_count++] = value;
  for (FieldView value : run.passive_low) run.halo_views[halo_count++] = value;
  const ThermophysicalPredictorSlowPath predictor_slow_path{
      &product.predictor_donor_halo, 16U,
      {run.halo_views.data(), halo_count}, boundary_values,
      &run.enthalpy_endpoint, &run.resources,
      product.ibm_equations.has_value() ? &*product.ibm_equations : nullptr};
  run.thermophysical_predictor_calls = 1U;
  if (status) run.trace_state(step, 11U);
  if (run.scalar_remap.has_value()) status = product.reductions.consensus(status);
  if (status && run.scalar_remap.has_value())
    status = run.scalar_remap->prepare_passive_intervals(predictor_input,
                                                    product.reductions);
  status = product.equations.thermophysical_predictor().predict(
      run.communicator, status, predictor_input, predictor_output,
      predictor_slow_path, run.predictor_diagnostics, predictor_certificate);
  if (status) run.trace_state(step, 12U);
  const bool fallback_eligible =
      !status && status.code == StatusCode::numerical_failure &&
      step.bdf.order == 2U && run.predictor_diagnostics.failure.valid &&
      run.predictor_diagnostics.failure.reason ==
          ThermophysicalPredictorFailureReason::
              low_bdf_source_base_admissibility;
  if (fallback_eligible) {
    const ThermophysicalPredictorDiagnostics requested_diagnostics =
        run.predictor_diagnostics;
    run.effective_bdf = {1.0 / step.dt, -1.0 / step.dt, 0.0, 1U};
    run.temporal_method_fallback = true;
    run.thermophysical_predictor_calls = 2U;
    predictor_input.bdf = run.effective_bdf;
    predictor_input.density_previous = {};
    predictor_input.enthalpy_previous = {};
    predictor_input.mass_flux_previous = {};
    predictor_input.enthalpy_nonadvective_rhs.previous = {};
    predictor_input.enthalpy_ghosts.previous = {};
    predictor_input.temperature_previous = {};
    predictor_input.temperature_ghosts.previous = {};
    for (std::size_t index = 0U; index < run.species_previous.size(); ++index) {
      run.species_previous[index] = {};
      run.species_rate_history[index].previous = {};
    }
    for (std::size_t index = 0U; index < run.passive_previous.size(); ++index) {
      run.passive_previous[index] = {};
      run.passive_rate_history[index].previous = {};
    }
    run.predictor_diagnostics = {};
    predictor_certificate = {};
    status = product.equations.thermophysical_predictor().predict(
        run.communicator, Status{}, predictor_input, predictor_output,
        predictor_slow_path, run.predictor_diagnostics, predictor_certificate);
    const std::uint32_t requested_collectives =
        requested_diagnostics.blocking_collectives;
    const std::uint32_t effective_collectives =
        run.predictor_diagnostics.blocking_collectives;
    run.predictor_diagnostics.blocking_collectives =
        effective_collectives >
                std::numeric_limits<std::uint32_t>::max() -
                    requested_collectives
            ? std::numeric_limits<std::uint32_t>::max()
            : requested_collectives + effective_collectives;
  }

  target_species_route = product.equations.enthalpy().conservative_total_energy() && !run.species_trial.empty();
  // Seed the first uncommitted composition with its target-time equation on
  // the lagged provisional flux, before the enthalpy/pressure solve freezes
  // a thermal state. Final acceptance still requires the separately solved
  // species equation on the certified final flux. This is an initial guess,
  // not an accepted species/energy update or a replacement for that audit.
  if(!cold_method && status && run.scalar_remap.has_value() && target_species_route && run.scalar_coupling_sweep==1U) {
    halo_count=0U;
    append_scalar_halo_views(product.fields,run.species_trial,run.passive_trial,run.halo_views,halo_count);
    FieldView seed_mu,seed_effective,seed_diagonal,seed_rhs,seed_residual,seed_coefficient;
    status=product.layers.runtime_view(FieldLifetime::persistent_workspace,
        product.fields.molecular_viscosity,seed_mu);
    if(status) status=product.layers.runtime_view(FieldLifetime::persistent_workspace,
        product.fields.effective_viscosity,seed_effective);
    if(status) status=runtime_write_view(product.fields.pressure_energy_c_h,seed_diagonal);
    if(status) status=runtime_write_view(product.fields.pressure_energy_c_h_row_scale,seed_rhs);
    if(status) status=runtime_write_view(product.fields.pressure_energy_e_p,seed_residual);
    if(status) status=runtime_write_view(product.fields.scalar_diffusivity,seed_coefficient);
    EquationStateView seed_state; seed_state.fixed_thermodynamic_pressure=product.thermodynamics.fixed_pressure_pa();
    seed_state.density=rho_history;
    seed_state.density.trial=as_const(trial_density);
    seed_state.independent_species={run.species_history.data(),run.species_history.size()};
    EquationMaterialView seed_material;
    seed_material.molecular_viscosity=as_const(seed_mu);
    seed_material.effective_viscosity=as_const(seed_effective);
    EquationAssemblyContext seed_context;
    seed_context.dt=step.dt; seed_context.bdf=run.effective_bdf;
    seed_context.time=step.generation;
    seed_context.geometry=product.geometry.topology_revision();
    seed_context.boundary=product.boundary.revision();
    seed_context.thermo=product.thermodynamics.fingerprint();
    seed_context.transport=product.transport.fingerprint();
    seed_context.contribution_stage=176U;
    seed_context.scope=EquationAssemblyScope::momentum_predictor;
    seed_context.mass_flux=as_const(provisional_flux);
    seed_context.face_flux=provisional_flux.revision;
    seed_context.provisional_mass_flux=true;
    seed_context.immersed_interface=product.ibm_equations.has_value() ? &*product.ibm_equations : nullptr;
    detail::ScalarMassRemap::Report seed_report;
    status=product.reductions.consensus(status);
    if(status) status=run.scalar_remap->solve_target_species(product.equations,
        seed_state,seed_material,seed_context,{seed_diagonal,seed_rhs,seed_residual},
        seed_coefficient,{run.halo_views.data(),halo_count},predictor_input.cell_activity,
        boundary_values,product.reductions,seed_report);
    if(status) status=run.transaction.revise_trial(product.fields.enthalpy);
    if(status) status=product.layers.view(StateRole::trial,product.fields.enthalpy,trial_enthalpy);
    for(std::size_t s=0U;s<product.fields.scalars.size() && status;++s)
      if(product.fields.scalar_roles[s]==TransportedScalarRole::species) {
        status=run.transaction.revise_trial(product.fields.scalars[s]);
        if(status) status=product.layers.view(StateRole::trial,product.fields.scalars[s],run.halo_views[s]);
      }
    if(status) status=run.scalar_remap->copy_thermophysical_coupling_guess(
        product.thermodynamics,run.pressure_reference,as_const(trial_pressure),trial_enthalpy,
        {run.halo_views.data(),halo_count},{run.species_values.data(),run.species_values.size()},true);
    restore_scalar_halo_views(product.fields,run.halo_views,0U,run.species_trial,run.passive_trial);
    status=product.reductions.consensus(status);
  }

  // Preserve the conservative predictor basis before EOS changes rho
  // and before the momentum predictor overwrites the paired flux replica.
  if (run.scalar_remap.has_value()) {
    if (status) {
      halo_count = 0U;
      append_scalar_halo_views(product.fields, run.species_trial, run.passive_trial,
                               run.halo_views, halo_count);
      status = run.scalar_remap->capture(
          product.equations.kernels(), as_const(trial_density),
          {run.halo_views.data(), halo_count}, as_const(provisional_flux),
          run.effective_bdf.a0);
      if (status && run.scalar_coupling_sweep > 1U) {
        for (std::size_t s = 0U; s < product.fields.scalars.size() && status; ++s)
          if (product.fields.scalar_roles[s] == TransportedScalarRole::species) {
            status = run.transaction.revise_trial(product.fields.scalars[s]);
            if (status) status = product.layers.view(StateRole::trial,
                product.fields.scalars[s], run.halo_views[s]);
        }
        if (status) {
          if (target_species_route) {
          status=run.transaction.revise_trial(product.fields.enthalpy);
          if(status) status=product.layers.view(StateRole::trial,
              product.fields.enthalpy,trial_enthalpy);
          if(status) status=run.scalar_remap->copy_thermophysical_coupling_guess(
              product.thermodynamics,run.pressure_reference,as_const(trial_pressure),
              trial_enthalpy,{run.halo_views.data(),halo_count},
              {run.species_values.data(),run.species_values.size()},true);
          } else run.scalar_remap->copy_solution({run.halo_views.data(),halo_count}, TransportedScalarRole::species);
          restore_scalar_halo_views(product.fields, run.halo_views, 0U,
                                    run.species_trial, run.passive_trial);
        }
      }
    }
    status = product.reductions.consensus(status);
  }

  // Publish predicted h/scalar ghosts before EOS/transport evaluation.
  halo_count = 0U;
  if (status) run.halo_views[halo_count++] = trial_enthalpy;
  append_scalar_halo_views(product.fields, run.species_trial, run.passive_trial,
                           run.halo_views, halo_count);
  if (status) status = exchange(product.stage_halos[1U], 15U, halo_count);
  if (status) {
    trial_enthalpy = run.halo_views[0U];
    status = apply_boundary_ghosts(BoundaryStage::enthalpy, product.boundary,
                                   {&trial_enthalpy, 1U}, boundary_values);
  }
  if (status && product.fields.scalars.size() != 0U)
    status = apply_boundary_ghosts(
        BoundaryStage::scalar, product.boundary,
        {run.halo_views.data() + 1U, product.fields.scalars.size()},
        boundary_values);
  species_index = 0U;
  passive_index = 0U;
  for (std::size_t index = 0U;
       index < product.fields.scalars.size() && status; ++index) {
    if (product.fields.scalar_roles[index] ==
        TransportedScalarRole::species)
    {
      run.species_trial[species_index] = run.halo_views[index + 1U];
      run.species_history[species_index].trial = as_const(run.species_trial[species_index]);
      ++species_index;
    }
    else
    {
      run.passive_trial[passive_index] = run.halo_views[index + 1U];
      run.passive_history[passive_index].trial = as_const(run.passive_trial[passive_index]);
      ++passive_index;
    }
  }
  if (status)
    status = publish_predictor_ghost_authority(
        product.stage_halos[1U], as_const(trial_enthalpy),
        product.equations.thermophysical_predictor().enthalpy_reach(),
        run.trial_enthalpy_ghost);
  for (std::size_t index = 0U; index < run.species_trial.size() && status;
       ++index) {
    status = publish_predictor_ghost_authority(
        product.stage_halos[1U], as_const(run.species_trial[index]),
        product.equations.thermophysical_predictor().species_reach(),
        run.trial_species_ghosts[index]);
  }
  for (std::size_t index = 0U; index < run.passive_trial.size() && status;
       ++index) {
    status = publish_predictor_ghost_authority(
        product.stage_halos[1U], as_const(run.passive_trial[index]),
        product.equations.thermophysical_predictor().passive_scalar_reach(),
        run.trial_passive_ghosts[index]);
  }
}

}  // namespace hundun
