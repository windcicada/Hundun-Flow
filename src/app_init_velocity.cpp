// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "data_driver_detail.hpp"

namespace hundun {

using plan_detail::append_scalar_halo_views;
using plan_detail::exchange_effective_thermal_ghosts;
using plan_detail::kFnvOffset;
using plan_detail::kFreshVelocityAcceptedHaloStage;
using plan_detail::kFreshVelocityPreviousHaloStage;
using plan_detail::kFreshVelocityTrialHaloStage;
using plan_detail::kIbmGradientDonorStage;
using plan_detail::kProductBinding;
using plan_detail::kProductCommunication;
using plan_detail::product_double_bits;
using plan_detail::refresh_effective_thermal_transport;
using plan_detail::resolve_static_boundary_values;
using plan_detail::restore_scalar_halo_views;

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
using plan_detail::g_cold_velocity_dependents_diagnostic;
using plan_detail::g_cold_velocity_dependents_published;
#endif

Status ProductDriver::Impl::rebuild_cold_velocity_dependents(
    double cold_pressure_reference, bool restart,
    bool rebuild_esf_transport) noexcept {
  CompiledCasePlan::Impl& product = *plan.implementation_;
  const Int3 cells = product.patch.cells;
  const KernelBox full_box{{0, 0, 0}, cells};
  const std::array<StateRole, 3U> roles{{
      StateRole::accepted_n, StateRole::accepted_n_minus_one,
      StateRole::trial}};
  const std::array<StageId, 3U> velocity_halo_stages{{
      kFreshVelocityAcceptedHaloStage, kFreshVelocityPreviousHaloStage,
      kFreshVelocityTrialHaloStage}};
  Status status;
  std::array<FieldView, 3U> velocity_layers{};
  for (std::size_t layer = 0U; layer < roles.size() && status; ++layer)
    status = product.layers.view(roles[layer], product.fields.velocity,
                                 velocity_layers[layer]);

  const StateLayers& const_layers = product.layers;
  ConstFieldView accepted_density;
  ConstFieldView accepted_enthalpy;
  ConstFieldView inlet_pressure;
  if (status)
    status = const_layers.view(StateRole::accepted_n, product.fields.pressure, inlet_pressure);
  if (status)
    status = const_layers.view(StateRole::accepted_n, product.fields.rho,
                               accepted_density);
  if (status)
    status = const_layers.view(StateRole::accepted_n,
                               product.fields.enthalpy, accepted_enthalpy);
  std::size_t species_index = 0U;
  std::size_t passive_index = 0U;
  for (std::size_t index = 0U;
       index < product.fields.scalars.size() && status; ++index) {
    if (product.fields.scalar_roles[index] !=
        TransportedScalarRole::species) {
      status = const_layers.view(StateRole::accepted_n,
                                  product.fields.scalars[index],
                                  passive_accepted[passive_index++]);
      continue;
    }
    status = const_layers.view(StateRole::accepted_n,
                               product.fields.scalars[index],
                               species_accepted[species_index]);
    if (status && species_accepted[species_index].base != nullptr)
      species_values[species_index] =
          species_accepted[species_index].unchecked({0, 0, 0}, 0U);
    ++species_index;
  }
  if (status && (species_index != species_accepted.size() ||
                 passive_index != passive_accepted.size()))
    status = {StatusCode::invalid_plan, kProductBinding};
  // The boundary resolver can enter mass-flow collectives.  A rank-local
  // state-layer/view failure must be made uniform before any rank calls it.
  status = product.reductions.consensus(status);
  if (!status) return status;
  if (status)
    status = resolve_static_boundary_values(
        communicator, product.boundary, product.boundary_specs, product.patch_inlets,
        product.geometry, product.patch, product.thermodynamics,
        cold_pressure_reference, accepted_density,
        as_const(velocity_layers[0U]), accepted_enthalpy,
        {species_accepted.data(), species_accepted.size()},
        {passive_accepted.data(), passive_accepted.size()},
        {species_values.data(), species_values.size()}, boundary_scalars,
        boundary_vectors, boundary_normal_gradients, true, {}, inlet_pressure);
  status = product.reductions.consensus(status);
  if (!status) return status;

  // Synchronize all three identical cold velocity histories.  Remote IBM
  // donor data is refreshed independently for each layer; only ghosts are
  // touched, so Restart checkpoint interiors remain byte-for-byte intact.
  for (std::size_t layer = 0U; layer < velocity_layers.size(); ++layer) {
    std::array<FieldView, 1U> fields{velocity_layers[layer]};
    HaloTicket ticket;
    status = product.final_velocity_halo.begin(
        velocity_halo_stages[layer], {fields.data(), fields.size()}, ticket);
    if (status)
      status = product.final_velocity_halo.finish(
          ticket, {fields.data(), fields.size()});
    if (status) {
      velocity_layers[layer] = fields[0U];
      status = apply_boundary_ghosts(
          BoundaryStage::momentum, product.boundary,
          {&velocity_layers[layer], 1U}, resolved_boundary_values());
    }
    status = product.reductions.consensus(status);
    if (!status) return status;
    if (product.ibm_gradient_donors.has_value()) {
      fields[0U] = velocity_layers[layer];
      status = product.ibm_gradient_donors->exchange(
          kIbmGradientDonorStage, {fields.data(), fields.size()});
      if (status) velocity_layers[layer] = fields[0U];
      status = product.reductions.consensus(status);
      if (!status) return status;
    }
  }

  const auto runtime_view_for_write = [&](FieldId field, FieldView& view) {
    Status revised = product.layers.revise_runtime(
        FieldLifetime::persistent_workspace, field);
    return revised ? product.layers.runtime_view(
                         FieldLifetime::persistent_workspace, field, view)
                   : revised;
  };
  FieldView velocity_gradient;
  FieldView molecular_viscosity;
  FieldView effective_viscosity;
  FieldView conductivity;
  FieldView heat_capacity;
  FieldView enthalpy_diffusivity;
  status = runtime_view_for_write(product.fields.velocity_gradient,
                                  velocity_gradient);
  if (status) {
    const std::array<ConstFieldView, 1U> reads{
        as_const(velocity_layers[0U])};
    const std::array<FieldView, 1U> writes{velocity_gradient};
    status = cartesian_gradient(
        product.equations.kernels(),
        {{reads.data(), reads.size()}, {writes.data(), writes.size()},
         full_box, 0U, 0U, 3U, 0U, nullptr});
  }
  if (status && product.ibm_equations.has_value())
    status = product.ibm_equations->correct_velocity_gradient(
        as_const(velocity_layers[0U]), velocity_gradient);
  if (status)
    status = product.layers.runtime_view(
        FieldLifetime::persistent_workspace,
        product.fields.molecular_viscosity, molecular_viscosity);
  if (status)
    status = runtime_view_for_write(product.fields.effective_viscosity,
                                    effective_viscosity);
  TurbulenceCertificate turbulence_certificate;
  if (status) {
    const TurbulenceUpdateInput turbulence_input{
        accepted_density, as_const(molecular_viscosity), {},
        velocity_gradient.revision, as_const(velocity_gradient)};
    status = product.turbulence.update(turbulence_input, effective_viscosity,
                                       turbulence_certificate);
  }
  const bool gas_les = product.fields.molecular_conductivity.has_value();
  const bool refresh_heat = gas_les || product.esf.enabled() ||
                            product.transport.has_effective_enthalpy_transport();
  if (status && refresh_heat)
    status = product.layers.runtime_view(
        FieldLifetime::persistent_workspace, product.fields.heat_capacity,
        heat_capacity);
  if (status && refresh_heat)
    status = runtime_view_for_write(product.fields.thermal_conductivity,
                                    conductivity);
  if (status && refresh_heat)
    status = runtime_view_for_write(product.fields.enthalpy_diffusivity,
                                    enthalpy_diffusivity);
  // Fresh and restored fields both contain molecular lambda here. This
  // single initialization can read it in place before replacing each cell.
  if (status && refresh_heat)
    status = refresh_effective_thermal_transport(
        product.transport, as_const(molecular_viscosity),
        as_const(effective_viscosity), as_const(heat_capacity), conductivity,
        enthalpy_diffusivity, gas_les ? as_const(conductivity) : ConstFieldView{},
        product.turbulence.turbulent_prandtl());
  if (status && !refresh_heat)
    status = product.layers.runtime_view(
        FieldLifetime::persistent_workspace,
        product.fields.thermal_conductivity, conductivity);
  if (status && product.esf.enabled()) {
    ConstFieldView temperature;
    status = product.layers.view(StateRole::accepted_n,
                                 product.fields.temperature, temperature);
    if (status)
      status = product.esf.refresh_transport(
          product.transport, temperature,
          Span<const ConstFieldView>{species_accepted.data(),
                                     species_accepted.size()},
          as_const(molecular_viscosity), as_const(effective_viscosity),
          as_const(heat_capacity), conductivity, enthalpy_diffusivity);
  }
  if (status && product.esf.enabled() && (!restart || rebuild_esf_transport)) {
    for (StateRole role : roles) {
      FieldView cache;
      status = product.layers.view(role, product.fields.esf_transport, cache);
      if (status)
        status = product.esf.cache_transport(
            cache, accepted_density, as_const(molecular_viscosity),
            as_const(effective_viscosity), as_const(conductivity),
            as_const(heat_capacity));
      if (!status)
        break;
    }
  }
  if (refresh_heat)
    status = exchange_effective_thermal_ghosts(
        product.coupled_thermal_halo, 60U, product.boundary, conductivity,
        enthalpy_diffusivity, molecular_viscosity, effective_viscosity,
        velocity_gradient, status, !gas_les);
  status = product.reductions.consensus(status);
  if (!status) return status;

  FieldView trial_density;
  FieldView trial_pressure;
  if (status)
    status = product.layers.view(StateRole::trial, product.fields.rho,
                                 trial_density);
  if (status)
    status = product.layers.view(StateRole::trial, product.fields.pressure,
                                 trial_pressure);
  // stage_halos[3] is a communication stage; do not let a local view failure
  // decide whether a rank enters it.
  status = product.reductions.consensus(status);
  if (!status) return status;
  if (status) {
    std::array<FieldView, 5U> fields{
        trial_density, velocity_layers[2U], trial_pressure,
        effective_viscosity, velocity_gradient};
    HaloTicket ticket;
    status = product.stage_halos[3U].begin(
        30U, {fields.data(), fields.size()}, ticket);
    if (status)
      status = product.stage_halos[3U].finish(
          ticket, {fields.data(), fields.size()});
    if (status) {
      trial_density = fields[0U];
      velocity_layers[2U] = fields[1U];
      trial_pressure = fields[2U];
      effective_viscosity = fields[3U];
      velocity_gradient = fields[4U];
      std::array<FieldView, 3U> zero_gradient{
          trial_density, effective_viscosity, velocity_gradient};
      status = apply_physical_zero_gradient(
          product.boundary,
          {zero_gradient.data(), zero_gradient.size()});
      if (status)
        status = apply_boundary_ghosts(
            BoundaryStage::pressure, product.boundary, {&trial_pressure, 1U},
            resolved_boundary_values());
    }
  }
  status = product.reductions.consensus(status);
  if (!status) return status;

  if (status)
    status = BoundaryThermophysicalFaceClosure::refresh_inlet_material(
        product.boundary, product.thermodynamics, product.transport,
        cold_pressure_reference, as_const(trial_pressure),
        {trial_density, {}, {}, {}, {}, molecular_viscosity, {}, {}},
        effective_viscosity);
  status = product.reductions.consensus(status);
  if (!status) return status;

  FieldView trial_enthalpy;
  FieldView trial_temperature;
  if (status)
    status = product.layers.view(StateRole::trial, product.fields.enthalpy,
                                 trial_enthalpy);
  if (status)
    status = product.layers.view(StateRole::trial, product.fields.temperature,
                                 trial_temperature);
  species_index = 0U;
  passive_index = 0U;
  for (std::size_t index = 0U;
       index < product.fields.scalars.size() && status; ++index) {
    FieldView scalar;
    status = product.layers.view(StateRole::trial,
                                 product.fields.scalars[index], scalar);
    if (!status) break;
    if (product.fields.scalar_roles[index] ==
        TransportedScalarRole::species)
      species_trial[species_index++] = scalar;
    else
      passive_trial[passive_index++] = scalar;
  }
  const std::size_t rate_halo_count = 7U + product.fields.scalars.size();
  if (status && rate_halo_count > halo_views.size())
    status = {StatusCode::invalid_plan, kProductCommunication};
  // Likewise, all local scalar/view checks precede one common stage-60 halo
  // decision.
  status = product.reductions.consensus(status);
  if (!status) return status;
  if (status) {
    std::size_t halo_count = 0U;
    halo_views[halo_count++] = trial_pressure;
    halo_views[halo_count++] = trial_enthalpy;
    halo_views[halo_count++] = trial_temperature;
    halo_views[halo_count++] = velocity_gradient;
    halo_views[halo_count++] = molecular_viscosity;
    halo_views[halo_count++] = effective_viscosity;
    halo_views[halo_count++] = conductivity;
    append_scalar_halo_views(product.fields, species_trial, passive_trial,
                             halo_views, halo_count);
    HaloTicket ticket;
    status = product.stage_halos[5U].begin(
        60U, {halo_views.data(), halo_count}, ticket);
    if (status)
      status = product.stage_halos[5U].finish(
          ticket, {halo_views.data(), halo_count});
    if (status) {
      trial_pressure = halo_views[0U];
      trial_enthalpy = halo_views[1U];
      trial_temperature = halo_views[2U];
      velocity_gradient = halo_views[3U];
      molecular_viscosity = halo_views[4U];
      effective_viscosity = halo_views[5U];
      conductivity = halo_views[6U];
      restore_scalar_halo_views(product.fields, halo_views, 7U,
                                species_trial, passive_trial);
      std::array<FieldView, 5U> derived{
          trial_temperature, velocity_gradient, molecular_viscosity,
          effective_viscosity, conductivity};
      status = apply_physical_zero_gradient(
          product.boundary, {derived.data(), derived.size()});
      if (status)
        status = apply_boundary_ghosts(
            BoundaryStage::pressure, product.boundary, {&trial_pressure, 1U},
            resolved_boundary_values());
      if (status)
        status = apply_boundary_ghosts(
            BoundaryStage::enthalpy, product.boundary,
            {&trial_enthalpy, 1U}, resolved_boundary_values());
      if (status && !product.fields.scalars.empty()) {
        // Rebuild the scalar list in schema order; the compact species/passive
        // arrays above are retained for the equation-state binding below.
        species_index = 0U;
        passive_index = 0U;
        for (std::size_t index = 0U; index < product.fields.scalars.size();
             ++index)
          halo_views[index] =
              product.fields.scalar_roles[index] ==
                      TransportedScalarRole::species
                  ? species_trial[species_index++]
                  : passive_trial[passive_index++];
        if (status)
          status = apply_boundary_ghosts(
              BoundaryStage::scalar, product.boundary,
              {halo_views.data(), product.fields.scalars.size()},
              resolved_boundary_values());
      }
    }
  }
  status = product.reductions.consensus(status);
  if (!status) return status;

  std::array<ConstFieldView, UINT8_MAX> trial_composition{};
  for (std::size_t s=0; s<species_trial.size(); ++s)
    trial_composition[s]=as_const(species_trial[s]);
  status = BoundaryThermophysicalFaceClosure::refresh_inlet_material(
      product.boundary, product.thermodynamics, product.transport,
      cold_pressure_reference, as_const(trial_pressure),
      {trial_density, trial_temperature, {}, {}, {}, molecular_viscosity, conductivity, {}},
      effective_viscosity, as_const(trial_enthalpy),
      {trial_composition.data(), species_trial.size()});
  status = product.reductions.consensus(status);
  if (!status) return status;

  if (product.ibm_rate_donors.has_value()) {
    std::size_t halo_count = 0U;
    halo_views[halo_count++] = trial_pressure;
    halo_views[halo_count++] =
        product.unity_lewis_enthalpy ? trial_enthalpy : trial_temperature;
    halo_views[halo_count++] = effective_viscosity;
    append_scalar_halo_views(product.fields, species_trial, passive_trial,
                             halo_views, halo_count);
    status = product.ibm_rate_donors->exchange(
        161U, {halo_views.data(), halo_count});
    if (status) {
      trial_pressure = halo_views[0U];
      (product.unity_lewis_enthalpy ? trial_enthalpy : trial_temperature) =
          halo_views[1U];
      effective_viscosity = halo_views[2U];
      restore_scalar_halo_views(product.fields, halo_views, 3U,
                                species_trial, passive_trial);
    }
    status = product.reductions.consensus(status);
    if (!status) return status;
  }

  const auto history = [&](FieldId field, PrimitiveHistory& out) {
    return const_layers.view(StateRole::trial, field, out.trial) &&
                   const_layers.view(StateRole::accepted_n, field,
                                     out.accepted) &&
                   const_layers.view(StateRole::accepted_n_minus_one, field,
                                     out.previous)
               ? Status{}
               : Status{StatusCode::invalid_plan, kProductBinding};
  };
  EquationStateView equation_state; equation_state.fixed_thermodynamic_pressure=product.thermodynamics.fixed_pressure_pa();
  if (status) status = history(product.fields.rho, equation_state.density);
  if (status)
    status = history(product.fields.velocity, equation_state.velocity);
  if (status)
    status = history(product.fields.pressure,
                     equation_state.pressure_perturbation);
  if (status)
    status = history(product.fields.enthalpy, equation_state.enthalpy);
  if (status)
    status = history(product.fields.temperature, equation_state.temperature);
  species_index = 0U;
  passive_index = 0U;
  for (std::size_t index = 0U;
       index < product.fields.scalars.size() && status; ++index) {
    PrimitiveHistory scalar_history;
    status = history(product.fields.scalars[index], scalar_history);
    if (!status) break;
    if (product.fields.scalar_roles[index] ==
        TransportedScalarRole::species)
      species_history[species_index++] = scalar_history;
    else
      passive_history[passive_index++] = scalar_history;
  }
  equation_state.independent_species = {species_history.data(),
                                        species_history.size()};
  equation_state.passive_scalars = {passive_history.data(),
                                    passive_history.size()};
  equation_state.pressure_reference = cold_pressure_reference;
  equation_state.accepted_pressure_reference = cold_pressure_reference;
  equation_state.previous_pressure_reference = cold_pressure_reference;

  FieldView enthalpy_rate_trial;
  if (status)
    status = product.layers.view(StateRole::trial,
                                 product.fields.enthalpy_nonadvective_rate,
                                 enthalpy_rate_trial);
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
      species_rate_output[species_index++] = rate;
    else
      passive_rate_output[passive_index++] = rate;
  }
  FieldView diffusion_scratch;
  FieldView scalar_diffusivity;
  if (status)
    status = runtime_view_for_write(
        product.fields.predictor_accepted_advection, diffusion_scratch);
  if (status)
    status = runtime_view_for_write(product.fields.scalar_diffusivity,
                                    scalar_diffusivity);
  EquationMaterialView material;
  material.molecular_viscosity = as_const(molecular_viscosity);
  material.effective_viscosity = as_const(effective_viscosity);
  material.thermal_conductivity = as_const(conductivity);
  if (product.unity_lewis_enthalpy)
    material.enthalpy_diffusivity = as_const(enthalpy_diffusivity);
  ThermophysicalRateCertificate rate_certificate;
  if (status)
    status = product.reaction.prepare(equation_state, product.thermodynamics,
        material, product.equations.kernels(), product.layers, cells,
        {product.pressure_mg_cell_activity.data(), product.pressure_mg_cell_activity.size()}, 0U);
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
        {equation_state, material, as_const(velocity_gradient),
         {1.0, -1.0, 0.0, 1U}, 1U, product.reaction.contributions(),
         product.ibm_equations.has_value() ? &*product.ibm_equations
                                           : nullptr,
         product.ibm_equations.has_value() ? &product.turbulence : nullptr,
         product.time.spec().scheme == TimeScheme::cn_be
             ? IbmThermalRateClosure::impermeable
             : IbmThermalRateClosure::reconstructed_zero_normal},
        {enthalpy_rate_trial,
         {species_rate_output.data(), species_rate_output.size()},
         {passive_rate_output.data(), passive_rate_output.size()},
         diffusion_scratch, scalar_diffusivity},
        rate_certificate);
  status = product.reductions.consensus(status);
  if (!status) return status;

  const auto copy_rate_to_history = [&](FieldId field,
                                        ConstFieldView source) noexcept {
    for (StateRole role : {StateRole::accepted_n,
                           StateRole::accepted_n_minus_one}) {
      FieldView destination;
      Status copied = product.layers.view(role, field, destination);
      if (!copied) return copied;
      for (std::int32_t z = 0; z < cells.z; ++z)
        for (std::int32_t y = 0; y < cells.y; ++y)
          for (std::int32_t x = 0; x < cells.x; ++x)
            destination.unchecked({x, y, z}, 0U) =
                source.unchecked({x, y, z}, 0U);
    }
    return Status{};
  };
  status = copy_rate_to_history(product.fields.enthalpy_nonadvective_rate,
                                as_const(enthalpy_rate_trial));
  for (std::size_t index = 0U;
       index < product.fields.scalar_nonadvective_rates.size() && status;
       ++index) {
    ConstFieldView rate;
    status = const_layers.view(
        StateRole::trial, product.fields.scalar_nonadvective_rates[index],
        rate);
    if (status)
      status = copy_rate_to_history(
          product.fields.scalar_nonadvective_rates[index], rate);
  }
  FieldView h_by_a;
  if (status)
    status = runtime_view_for_write(product.fields.h_by_a, h_by_a);
  if (status) {
    for (std::int32_t z = 0; z < cells.z; ++z)
      for (std::int32_t y = 0; y < cells.y; ++y)
        for (std::int32_t x = 0; x < cells.x; ++x)
          for (std::uint8_t component = 0U; component < 3U; ++component)
            h_by_a.unchecked({x, y, z}, component) =
                velocity_layers[0U].unchecked({x, y, z}, component);
  }
  status = product.reductions.consensus(status);
  if (!status) return status;
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  detail::ColdVelocityDependentsDiagnostic cold_diagnostic;
  cold_diagnostic.valid = true;
  cold_diagnostic.restart = restart;
  cold_diagnostic.rebuilt = true;
  cold_diagnostic.driver_plan = product.fingerprint;
  double local_h_by_a_difference = 0.0;
  std::uint64_t local_gradient_nonfinite = 0U;
  std::uint64_t local_effective_nonpositive = 0U;
  std::uint64_t local_solid_gradient_nonfinite = 0U;
  bool local_rate_layers_equal = true;
  std::uint64_t local_lineage = kFnvOffset;
  const Span<const std::uint8_t> cold_activity =
      product.topology.has_value() ? product.topology->region()
                                   : Span<const std::uint8_t>{};
  for (std::int32_t z = 0; z < cells.z; ++z)
    for (std::int32_t y = 0; y < cells.y; ++y)
      for (std::int32_t x = 0; x < cells.x; ++x) {
        const Int3 cell{x, y, z};
        const std::size_t flat =
            static_cast<std::size_t>(x) +
            static_cast<std::size_t>(cells.x) *
                (static_cast<std::size_t>(y) +
                 static_cast<std::size_t>(cells.y) *
                     static_cast<std::size_t>(z));
        for (std::uint8_t component = 0U; component < 3U; ++component) {
          local_h_by_a_difference = std::max(
              local_h_by_a_difference,
              std::abs(h_by_a.unchecked(cell, component) -
                       velocity_layers[0U].unchecked(cell, component)));
          local_lineage = detail::product_mix(
              local_lineage,
              product_double_bits(h_by_a.unchecked(cell, component)));
        }
        for (std::uint8_t component = 0U; component < 9U; ++component) {
          const double value = velocity_gradient.unchecked(cell, component);
          if (!std::isfinite(value)) {
            ++local_gradient_nonfinite;
            if (cold_activity.size != 0U &&
                cold_activity.data[flat] == 0U)
              ++local_solid_gradient_nonfinite;
          }
          local_lineage =
              detail::product_mix(local_lineage, product_double_bits(value));
        }
        const double effective =
            effective_viscosity.unchecked(cell, 0U);
        if (!std::isfinite(effective) || !(effective > 0.0))
          ++local_effective_nonpositive;
        local_lineage = detail::product_mix(
            local_lineage, product_double_bits(effective));
      }
  const auto inspect_rate_layers = [&](FieldId field) noexcept {
    std::array<ConstFieldView, 3U> layers{};
    for (std::size_t layer = 0U; layer < roles.size(); ++layer)
      if (!const_layers.view(roles[layer], field, layers[layer]))
        return false;
    for (std::int32_t z = 0; z < cells.z; ++z)
      for (std::int32_t y = 0; y < cells.y; ++y)
        for (std::int32_t x = 0; x < cells.x; ++x) {
          const Int3 cell{x, y, z};
          const std::uint64_t bits =
              product_double_bits(layers[0U].unchecked(cell, 0U));
          local_lineage = detail::product_mix(local_lineage, bits);
          if (bits != product_double_bits(layers[1U].unchecked(cell, 0U)) ||
              bits != product_double_bits(layers[2U].unchecked(cell, 0U)))
            return false;
        }
    return true;
  };
  local_rate_layers_equal =
      inspect_rate_layers(product.fields.enthalpy_nonadvective_rate);
  for (FieldId field : product.fields.scalar_nonadvective_rates)
    local_rate_layers_equal = inspect_rate_layers(field) &&
                              local_rate_layers_equal;
  std::array<std::uint64_t, 3U> local_counts{
      local_gradient_nonfinite, local_effective_nonpositive,
      local_solid_gradient_nonfinite};
  std::array<std::uint64_t, 3U> global_counts{};
  double global_h_by_a_difference = 0.0;
  int local_rates_equal = local_rate_layers_equal ? 1 : 0;
  int global_rates_equal = 0;
  std::uint64_t lineage_xor = 0U;
  std::uint64_t lineage_sum = 0U;
  const int envelope_rc = MPI_Allreduce(
      &local_h_by_a_difference, &global_h_by_a_difference, 1, MPI_DOUBLE,
      MPI_MAX, communicator);
  const int counts_rc = MPI_Allreduce(
      local_counts.data(), global_counts.data(),
      static_cast<int>(local_counts.size()), MPI_UINT64_T, MPI_SUM,
      communicator);
  const int rates_rc = MPI_Allreduce(&local_rates_equal, &global_rates_equal,
                                     1, MPI_INT, MPI_MIN, communicator);
  const int xor_rc = MPI_Allreduce(&local_lineage, &lineage_xor, 1,
                                   MPI_UINT64_T, MPI_BXOR, communicator);
  const int sum_rc = MPI_Allreduce(&local_lineage, &lineage_sum, 1,
                                   MPI_UINT64_T, MPI_SUM, communicator);
  const bool diagnostic_collective =
      envelope_rc == MPI_SUCCESS && counts_rc == MPI_SUCCESS &&
      rates_rc == MPI_SUCCESS && xor_rc == MPI_SUCCESS &&
      sum_rc == MPI_SUCCESS;
  cold_diagnostic.valid = diagnostic_collective;
  cold_diagnostic.maximum_h_by_a_velocity_difference =
      global_h_by_a_difference;
  cold_diagnostic.velocity_gradient_nonfinite_count = global_counts[0U];
  cold_diagnostic.effective_viscosity_nonpositive_count = global_counts[1U];
  cold_diagnostic.solid_velocity_gradient_nonfinite_count = global_counts[2U];
  cold_diagnostic.rate_layers_bitwise_equal = global_rates_equal != 0;
  cold_diagnostic.lineage = detail::product_mix(
      detail::product_mix(product.fingerprint, lineage_xor), lineage_sum);
  if (cold_diagnostic.lineage == 0U) cold_diagnostic.lineage = 1U;
  g_cold_velocity_dependents_diagnostic = cold_diagnostic;
  g_cold_velocity_dependents_published.store(
      cold_diagnostic.valid, std::memory_order_release);
#else
  static_cast<void>(restart);
#endif
  return {};
}

}  // namespace hundun
