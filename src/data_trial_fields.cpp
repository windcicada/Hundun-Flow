// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow_trial_detail.hpp"
#include "app_advance_detail.hpp"

namespace hundun {

using plan_detail::ProductFields;
using plan_detail::append_scalar_halo_views;
using plan_detail::kCoupledStateC1Stage;
using plan_detail::kProductBinding;
using plan_detail::kProductCollective;
using plan_detail::resolve_static_boundary_values;
using plan_detail::restore_scalar_halo_views;

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
using plan_detail::g_candidate_globalization_armed;
using plan_detail::g_candidate_globalization_published;
using plan_detail::g_pressure_correction_warm_start_diagnostic;
using plan_detail::g_pressure_correction_warm_start_published;
using plan_detail::g_pressure_correction_warm_start_suppressed;
#endif

namespace plan_detail {

// These exchange consumers unpack in catalog order. The equation workspaces
// are compact role-specific arrays, so never concatenate them at this seam.
void append_scalar_halo_views(const ProductFields& fields,
                              const std::vector<FieldView>& species,
                              const std::vector<FieldView>& passive,
                              std::vector<FieldView>& halo,
                              std::size_t& count) noexcept {
  for (const auto& binding : fields.scalar_bindings) {
    const auto view = binding.role == TransportedScalarRole::species
        ? species[binding.role_index] : passive[binding.role_index];
    assert(view.field == binding.field);
    halo[count++] = view;
  }
}

void restore_scalar_halo_views(const ProductFields& fields,
                               const std::vector<FieldView>& halo,
                               std::size_t base,
                               std::vector<FieldView>& species,
                               std::vector<FieldView>& passive) noexcept {
  for (const auto& binding : fields.scalar_bindings) {
    const auto view = halo[base + binding.catalog_slot];
    assert(view.field == binding.field);
    auto& target = binding.role == TransportedScalarRole::species ? species : passive;
    target[binding.role_index] = view;
  }
}

}  // namespace plan_detail

bool ProductDriver::Impl::Trial::begin_fields() {
  cold_method = product.summary.coupling == CouplingKind::outer_corrected;
  dual_esf = cold_method && product.esf.implicit_transport();
  strict_esf = product.summary.conservative_pdf;
  fixed_eos = product.thermodynamics.fixed_pressure_pa()>0;
  product.esf_energy_ledger.discard_attempt();
  run.effective_bdf = step.bdf;
  run.thermophysical_predictor_calls = 0U;
  run.scalar_remap_report = {};
  run.species_coupling_forcing.begin(run.scalar_coupling_sweep);
  if (run.scalar_remap) run.scalar_remap->begin_coupling_sweep(run.scalar_coupling_sweep);
  if (run.pressure_direction_history)
    run.pressure_direction_history->begin_coupling(run.scalar_coupling_sweep);
  run.scalar_remap_nanoseconds = 0U;
  run.temporal_method_fallback = false;
  run.numerical_failure = {};
  run.predictor_diagnostics = {};
  run.momentum_predictor_limiter = {};
  run.momentum_predictor_solve = {};
  run.terminal_equations = {};
  run.final_audit_nanoseconds = {};
  run.conservation = {};
  run.pending_balance = {};
  run.pressure_energy_globalization = {};
  assert(!run.pending_force_cache);
  assert(!run.pending_flux.valid());
  run.clear_pending_attempt_side_state();
  const bool suppress_pressure_correction_warm_start =
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
      g_pressure_correction_warm_start_suppressed.exchange(
          false, std::memory_order_acq_rel);
#else
      false;
#endif
  use_pressure_correction_warm_start = run.pressure_correction_warm_start_valid && step.attempt == 0U &&
      step.origin == StepOrigin::accepted &&
      !suppress_pressure_correction_warm_start;
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  g_pressure_correction_warm_start_diagnostic = {
      true, step.origin, step.attempt,
      run.pressure_correction_warm_start_valid,
      use_pressure_correction_warm_start};
  g_pressure_correction_warm_start_published.store(
      true, std::memory_order_release);
#endif
  cells = product.patch.cells;
  full_box = {{0, 0, 0}, cells};

  boundary_values = run.resolved_boundary_values();

  run.reset_stage_timings(10U);
  status = run.transaction.begin(product.layers);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  // Diagnostic atomics are process-local, but every diagnostic branch below
  // may enter operators or reductions.  Freeze an all-rank consistency
  // contract before any such branch can run; tests must arm/clear on every
  // rank.  A partial-rank arm fails closed instead of changing collective
  // call counts.
  const int local_diagnostic_flags[2U]{
      g_candidate_globalization_armed.load(std::memory_order_acquire) ? 1 : 0,
      g_candidate_globalization_published.load(std::memory_order_acquire)
          ? 1
          : 0};
  int minimum_diagnostic_flags[2U]{};
  int maximum_diagnostic_flags[2U]{};
  const int minimum_flags_rc =
      MPI_Allreduce(local_diagnostic_flags, minimum_diagnostic_flags, 2,
                    MPI_INT, MPI_MIN, run.communicator);
  const int maximum_flags_rc =
      MPI_Allreduce(local_diagnostic_flags, maximum_diagnostic_flags, 2,
                    MPI_INT, MPI_MAX, run.communicator);
  if (status &&
      (minimum_flags_rc != MPI_SUCCESS || maximum_flags_rc != MPI_SUCCESS))
    status = {StatusCode::mpi_failure, kProductCollective};
  if (status &&
      (minimum_diagnostic_flags[0U] != maximum_diagnostic_flags[0U] ||
       minimum_diagnostic_flags[1U] != maximum_diagnostic_flags[1U]))
    status = {StatusCode::invalid_plan, kProductCollective};
#endif
  status = product.reductions.consensus(status);
  run.attempt_stage = 10U;
  // Every state-layer field is attempt-owned, even when its final value is
  // produced late in the graph.  Revise all trial authorities before the
  // first write so commit completeness is mechanical and rollback restores
  // the whole coupled state.
  const std::array<FieldId, 6U> primitive_state_fields{
      product.fields.rho,
      product.fields.velocity,
      product.fields.pressure,
      product.fields.enthalpy,
      product.fields.temperature,
      product.fields.enthalpy_nonadvective_rate};
  for (FieldId field : primitive_state_fields) {
    if (status) status = run.transaction.revise_trial(field);
  }
  for (FieldId field : product.fields.scalars) {
    if (status) status = run.transaction.revise_trial(field);
  }
  for (FieldId field : product.fields.scalar_nonadvective_rates) {
    if (status) status = run.transaction.revise_trial(field);
  }
  for (FieldId field : product.fields.esf_fields)
    if (status)
      status = run.transaction.revise_trial(field);
  if (status && product.esf.enabled())
    status = run.transaction.revise_trial(product.fields.esf_transport);
  if (status && product.esf.enabled())
    status = run.transaction.revise_trial(product.fields.esf_auxiliary);

  if (status && product.esf.enabled())
    status = product.layers.view(StateRole::trial, product.fields.esf_auxiliary, esf_auxiliary);

  if (status) status = history(product.fields.rho, rho_history);
  if (status) status = history(product.fields.velocity, velocity_history);
  if (status) status = history(product.fields.pressure, pressure_history);
  if (status) status = history(product.fields.enthalpy, enthalpy_history);
  if (status) status = history(product.fields.temperature, temperature_history);

  if (status)
    status = product.layers.view(StateRole::trial, product.fields.rho,
                                 trial_density);
  if (status)
    status = product.layers.view(StateRole::trial, product.fields.velocity,
                                 trial_velocity);
  if (status)
    status = product.layers.view(StateRole::trial, product.fields.pressure,
                                 trial_pressure);
  if (status) status = copy_interior(velocity_history.accepted, trial_velocity);
  if (status) status = copy_interior(pressure_history.accepted, trial_pressure);

  species_index = 0U;
  passive_index = 0U;
  for (std::size_t index = 0U;
       index < product.fields.scalars.size() && status; ++index) {
    PrimitiveHistory scalar_history;
    status = history(product.fields.scalars[index], scalar_history);
    PrimitiveHistory rate_history;
    if (status)
      status = history(product.fields.scalar_nonadvective_rates[index],
                       rate_history);
    FieldView scalar_trial;
    if (status)
      status = product.layers.view(StateRole::trial,
                                   product.fields.scalars[index],
                                   scalar_trial);
    if (!status) break;
    if (product.fields.scalar_roles[index] ==
        TransportedScalarRole::species) {
      run.species_history[species_index] = scalar_history;
      run.species_accepted[species_index] = scalar_history.accepted;
      run.species_previous[species_index] =
          step.bdf.order == 2U ? scalar_history.previous : ConstFieldView{};
      run.species_trial[species_index] = scalar_trial;
      run.species_rate_history[species_index] = {
          rate_history.accepted,
          step.bdf.order == 2U ? rate_history.previous : ConstFieldView{}};
      ++species_index;
    } else {
      run.passive_history[passive_index] = scalar_history;
      run.passive_accepted[passive_index] = scalar_history.accepted;
      run.passive_previous[passive_index] =
          step.bdf.order == 2U ? scalar_history.previous : ConstFieldView{};
      run.passive_trial[passive_index] = scalar_trial;
      run.passive_rate_history[passive_index] = {
          rate_history.accepted,
          step.bdf.order == 2U ? rate_history.previous : ConstFieldView{}};
      ++passive_index;
    }
  }

  if (status)
    status = history(product.fields.enthalpy_nonadvective_rate,
                     enthalpy_rate_history);

  // CN midpoint face density and old-neighbour action consume the complete
  // accepted U/rho state. Refresh it on every advance, including a restart.
  if (cold_method || product.esf.implicit_transport()) {
    const std::array<FieldId,5> ids{product.fields.velocity,product.fields.rho,product.fields.pressure,product.fields.enthalpy,product.fields.temperature};
    std::array<FieldView,5> accepted;
    for(std::size_t i=0;i<ids.size()&&status;++i)status=product.layers.view(StateRole::accepted_n,ids[i],accepted[i]);
    HaloTicket ticket;
    status=product.reductions.consensus(status);
    if(status)status=product.coupled_state_halo.begin(kCoupledStateC1Stage,{accepted.data(),accepted.size()},ticket);
    if(status)status=product.coupled_state_halo.finish(ticket,{accepted.data(),accepted.size()});
    if(status)status=apply_boundary_ghosts(BoundaryStage::pressure,product.boundary,{&accepted[2],1},boundary_values);
    if(status){std::array<FieldView,2> thermal{accepted[1],accepted[4]};status=apply_physical_zero_gradient(product.boundary,{thermal.data(),thermal.size()});}
    if(status)status=BoundaryThermophysicalFaceClosure::refresh_inlet_material(product.boundary,product.thermodynamics,product.transport,run.pressure_reference,as_const(accepted[2]),{accepted[1],accepted[4],{},{},{},{},{},{}},{});
    // Candidate solves also update resolved velocity targets. Rebuild them
    // from accepted state before its momentum ghosts and SGS gradients, so a
    // retry and a fresh continuation use the same physical boundary stencil.
    status=resolve_static_boundary_values(run.communicator,product.boundary,product.boundary_specs,product.patch_inlets,product.geometry,product.patch,product.thermodynamics,run.pressure_reference,as_const(accepted[1]),as_const(accepted[0]),as_const(accepted[3]),{run.species_accepted.data(),run.species_accepted.size()},{run.passive_accepted.data(),run.passive_accepted.size()},{run.species_values.data(),run.species_values.size()},run.boundary_scalars,run.boundary_vectors,run.boundary_normal_gradients,true,status, as_const(accepted[2]));
    if(status)status=apply_boundary_ghosts(BoundaryStage::momentum,product.boundary,{&accepted[0],1},boundary_values);
    status = product.reductions.consensus(status);
    if (!status) {
      status = detail::review_attempt(run.communicator, run.transaction, status, prepared);
      run.finish_stage_timings();
      return false;
    }
  }

  // Predictor halo: accepted h and all accepted transported scalars.
  halo_count = 0U;
  FieldView accepted_enthalpy_mutable;
  if (status)
    status = product.layers.view(StateRole::accepted_n,
                                 product.fields.enthalpy,
                                 accepted_enthalpy_mutable);
  if (status) run.halo_views[halo_count++] = accepted_enthalpy_mutable;
  for (std::size_t index = 0U;
       index < product.fields.scalars.size() && status; ++index) {
    FieldView value;
    status = product.layers.view(StateRole::accepted_n,
                                 product.fields.scalars[index], value);
    if (status) run.halo_views[halo_count++] = value;
  }

  if (product.esf.enabled()) {
    for (std::size_t f = 0; f < product.fields.esf_fields.size() && status;
         ++f) {
      FieldView value;
      status = product.layers.view(StateRole::accepted_n,
                                   product.fields.esf_fields[f], value);
      if (status) {
        run.halo_views[halo_count++] = value;
        esf_accepted[f] = as_const(value);
      }
      if (status)
        status = product.layers.view(
            StateRole::trial, product.fields.esf_fields[f], esf_trial[f]);
    }
    FieldView value;
    if (status)
      status = product.layers.view(StateRole::accepted_n,
                                   product.fields.esf_transport, value);
    if (status) {
      run.halo_views[halo_count++] = value;
      esf_transport = as_const(value);
    }
  }
  FieldView accepted_temperature_mutable;
  if(status) status=product.layers.view(StateRole::accepted_n,
      product.fields.temperature,accepted_temperature_mutable);
  const auto accepted_temperature_slot=halo_count;
  if(status) run.halo_views[halo_count++]=accepted_temperature_mutable;
  if (status) status = exchange(product.stage_halos[0U], 10U, halo_count);
  if (product.esf.enabled() && !product.spray.enabled() &&
      product.ibm_equations) {
    // The structured halo also carries T for the energy history. ESF's
    // remote-donor plan is the h/scalars/stochastic-fields/transport prefix,
    // exactly as registered at freeze time.
    status = product.reductions.consensus(
        status ? product.esf.preflight_immersed_exchange(
                     {run.halo_views.data(), accepted_temperature_slot})
               : status);
    if (status)
      status = product.esf.exchange_immersed(
          {run.halo_views.data(), accepted_temperature_slot});
  }
  if (status)
    status = resolve_static_boundary_values(
        run.communicator, product.boundary, product.boundary_specs, product.patch_inlets,
        product.geometry, product.patch,
        product.thermodynamics, run.pressure_reference, rho_history.accepted,
        velocity_history.accepted, enthalpy_history.accepted,
        {run.species_accepted.data(), run.species_accepted.size()},
        {run.passive_accepted.data(), run.passive_accepted.size()},
        {run.species_values.data(), run.species_values.size()}, run.boundary_scalars,
        run.boundary_vectors, run.boundary_normal_gradients, false);
  if (status) {
    accepted_enthalpy_mutable = run.halo_views[0U];
    status = apply_boundary_ghosts(BoundaryStage::enthalpy, product.boundary,
                                   {&accepted_enthalpy_mutable, 1U},
                                   boundary_values);
  }
  if (status && product.fields.scalars.size() != 0U) {
    status = apply_boundary_ghosts(
        BoundaryStage::scalar, product.boundary,
        {run.halo_views.data() + 1U, product.fields.scalars.size()},
        boundary_values);
  }
  if (status && product.esf.enabled()) {
    const auto first = 1 + product.fields.scalars.size();
    const auto nf = product.fields.esf_fields.size();
    status = close_esf_boundaries(
        {run.halo_views.data() + first, nf}, run.halo_views[first + nf],
        accepted_enthalpy_mutable,
        {run.halo_views.data() + 1, product.fields.scalars.size()},
        rho_history.accepted);
  }
  if(status) {
    accepted_temperature_mutable=run.halo_views[accepted_temperature_slot];
    status=apply_physical_zero_gradient(product.boundary,{&accepted_temperature_mutable,1U});
  }
  FieldView accepted_density_mutable;
  if (status && cold_method)
    status = product.layers.view(StateRole::accepted_n, product.fields.rho,
                                 accepted_density_mutable);
  if(status) status=BoundaryThermophysicalFaceClosure::refresh_inlet_material(
      product.boundary,product.thermodynamics,product.transport,run.pressure_reference,
      pressure_history.accepted,
      {accepted_density_mutable,accepted_temperature_mutable,{},{},{},{},{},{}},{},
      as_const(accepted_enthalpy_mutable),
      {run.species_accepted.data(), run.species_accepted.size()});
  if(status) temperature_history.accepted=as_const(accepted_temperature_mutable);
  if (status) enthalpy_history.accepted = as_const(accepted_enthalpy_mutable);
  species_index = 0U;
  passive_index = 0U;
  for (std::size_t index = 0U;
       index < product.fields.scalars.size() && status; ++index) {
    const ConstFieldView accepted = as_const(run.halo_views[index + 1U]);
    if (product.fields.scalar_roles[index] ==
        TransportedScalarRole::species)
      run.species_accepted[species_index++] = accepted;
    else
      run.passive_accepted[passive_index++] = accepted;
  }

  if (status)
    status = publish_predictor_ghost_authority(
        product.stage_halos[0U], enthalpy_history.accepted,
        product.equations.thermophysical_predictor().enthalpy_reach(),
        run.enthalpy_ghosts.accepted);
  if(status) status=publish_predictor_ghost_authority(
      product.stage_halos[0U],temperature_history.accepted,1U,run.temperature_ghosts.accepted);
  for (std::size_t index = 0U; index < run.species_accepted.size() && status;
       ++index) {
    status = publish_predictor_ghost_authority(
        product.stage_halos[0U], run.species_accepted[index],
        product.equations.thermophysical_predictor().species_reach(),
        run.species_ghosts[index].accepted);
  }
  for (std::size_t index = 0U; index < run.passive_accepted.size() && status;
       ++index) {
    status = publish_predictor_ghost_authority(
        product.stage_halos[0U], run.passive_accepted[index],
        product.equations.thermophysical_predictor().passive_scalar_reach(),
        run.passive_ghosts[index].accepted);
  }

  if (status)
    status = run.final_flux_writer.committed(product.final_flux, accepted_flux);
  if (status && step.bdf.order == 2U)
    status = run.final_flux_writer.committed_previous(product.final_flux,
                                                  previous_flux);

  if (status)
    status = product.phi_workspace.workspace_view(
        1U, run.transaction.attempt_identity(), provisional_flux);

  FieldView predictor_low_bundle;
  if (status)
    status = runtime_write_view(product.fields.predictor_accepted_advection,
                                predictor_n);
  if (status)
    status = runtime_write_view(product.fields.predictor_previous_advection,
                                predictor_nm1);
  if (status)
    status = runtime_write_view(product.fields.predictor_low_bundle,
                                predictor_low_bundle);

  if (status)
    status = product.layers.view(StateRole::trial, product.fields.enthalpy,
                                 trial_enthalpy);

  if (status && predictor_low_bundle.components !=
                    2U + product.fields.scalars.size()) {
    status = {StatusCode::invalid_plan, kProductBinding};
  }
  if (status) {
    predictor_low_density =
        bundle_component(predictor_low_bundle, 0U, product.fields.rho);
    predictor_low_enthalpy =
        bundle_component(predictor_low_bundle, 1U, product.fields.enthalpy);
    species_index = 0U;
    passive_index = 0U;
    for (std::size_t index = 0U; index < product.fields.scalars.size();
         ++index) {
      const FieldView component = bundle_component(
          predictor_low_bundle, index + 2U, product.fields.scalars[index]);
      if (product.fields.scalar_roles[index] ==
          TransportedScalarRole::species) {
        run.species_low[species_index++] = component;
      } else {
        run.passive_low[passive_index++] = component;
      }
    }
  }
  return true;
}

}  // namespace hundun
