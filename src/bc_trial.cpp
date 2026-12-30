// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow_trial_detail.hpp"

namespace hundun {

using plan_detail::append_scalar_halo_views;
using plan_detail::boundary_first_ghost_cell;
using plan_detail::exchange_effective_thermal_ghosts;
using plan_detail::kIbmGradientDonorStage;
using plan_detail::kProductBinding;
using plan_detail::refresh_effective_thermal_transport;
using plan_detail::resolve_static_boundary_values;

Status ProductDriver::Impl::Trial::close_esf_boundaries(Span<FieldView> ensemble, FieldView cache, FieldView mean_h, Span<FieldView> mean_scalars, ConstFieldView density, ConstFieldView boundary_velocity, double boundary_pressure, bool restore_mean) noexcept {
  // Reuse the native scalar/thermal boundary relations for each stochastic
  // realization. In particular, fixed T resolves h from that realization's Y,
  // and pressure-outlet outflow uses its own interior state.
  bool physical = false;
  for (const auto &b : product.boundary_specs)
    physical |= b.flow_kind != BoundaryKind::periodic;
  if (!physical)
    return Status{};
  std::array<ConstFieldView, UINT8_MAX> species{}, passives{}, mean_species{};
  std::array<FieldView, UINT8_MAX> scalar_aliases{};
  std::size_t ns = 0, np = 0;
  for (std::size_t i = 0; i < mean_scalars.size; ++i)
    if (product.fields.scalar_roles[i] == TransportedScalarRole::species)
      mean_species[ns++] = as_const(mean_scalars.data[i]);
    else
      passives[np++] = as_const(mean_scalars.data[i]);
  const auto mapping = product.reaction.species_indices();
  const auto alias = [](FieldView field, std::size_t component,
                        FieldId semantic) noexcept {
    field.base += component * field.component_stride;
    field.components = 1;
    field.field = semantic;
    return field;
  };
  const auto resolve = [&](ConstFieldView h,
                           Span<const ConstFieldView> species) noexcept {
    return resolve_static_boundary_values(
        run.communicator, product.boundary, product.boundary_specs,
        product.patch_inlets, product.geometry, product.patch, product.thermodynamics,
        std::isfinite(boundary_pressure) ? boundary_pressure : run.pressure_reference,
        density,boundary_velocity.base ? boundary_velocity : velocity_history.accepted,h,species,
        {passives.data(), np}, {run.species_values.data(), run.species_values.size()},
        run.boundary_scalars, run.boundary_vectors, run.boundary_normal_gradients, false);
  };
  Status closed;
  for (std::size_t f = 0; f < ensemble.size && closed; ++f) {
    const auto field = ensemble.data[f];
    auto h = alias(field, mapping.size + 1, product.fields.enthalpy);
    std::size_t si = 0;
    for (std::size_t i = 0; i < mean_scalars.size; ++i) {
      auto q = mean_scalars.data[i];
      if (product.fields.scalar_roles[i] == TransportedScalarRole::species) {
        q = alias(field, mapping.data[si], q.field);
        species[si++] = as_const(q);
      }
      scalar_aliases[i] = q;
    }
    closed = resolve(as_const(h), {species.data(), ns});
    if (closed)
      closed = apply_boundary_ghosts(
          BoundaryStage::scalar, product.boundary,
          {scalar_aliases.data(), mean_scalars.size}, boundary_values);
    if (closed)
      closed =
          apply_boundary_ghosts(BoundaryStage::enthalpy, product.boundary,
                                {&h, 1}, boundary_values);
    if (closed) {
      // The dependent species has no independent boundary equation.
      // Complete only physical face ghosts; exchanged faces stay intact.
      const auto spans = product.boundary.spans();
      for (std::size_t b = 0; b < spans.size; ++b) {
        const auto &span = spans.data[b];
        if (span.stage != BoundaryStage::enthalpy)
          continue;
        const unsigned face = static_cast<unsigned>(span.face);
        for (unsigned o = 0; o < span.tangent_outer_count; ++o)
          for (unsigned i = 0; i < span.tangent_inner_count; ++i)
            for (unsigned layer = 0; layer < span.ghost_layers; ++layer) {
              auto c = boundary_first_ghost_cell(span.face, cells, i, o);
              const int shift = (face % 2 ? 1 : -1) * int(layer);
              if (face < 2)
                c.x += shift;
              else if (face < 4)
                c.y += shift;
              else
                c.z += shift;
              double sum = 0;
              for (std::size_t a = 0; a < mapping.size; ++a)
                sum += field.unchecked(c, mapping.data[a]);
              field.unchecked(c, product.reaction.dependent_index()) =
                  1 - sum;
            }
      }
    }
  }
  if (closed && cache.base)
    closed = apply_physical_zero_gradient(product.boundary, {&cache, 1});
  // The caller's remaining native stages consume mean boundary targets.
  if (closed && restore_mean)
    closed = resolve(as_const(mean_h), {mean_species.data(), ns});
  return closed;
}

Status ProductDriver::Impl::Trial::refresh_live_effective_thermal_ghosts(StageId stage, Status prerequisite) {
  if (prerequisite)
    prerequisite = runtime_write_view(
        product.fields.thermal_conductivity, conductivity);
  if (prerequisite)
    prerequisite = runtime_write_view(
        product.fields.enthalpy_diffusivity, enthalpy_diffusivity);
  if (prerequisite)
    prerequisite = refresh_effective_thermal_transport(
        product.transport, as_const(molecular_viscosity),
        as_const(effective_viscosity), as_const(heat_capacity),
        conductivity, enthalpy_diffusivity, as_const(molecular_conductivity),
        product.turbulence.turbulent_prandtl());
  if (prerequisite && product.esf.enabled())
    prerequisite = product.esf.refresh_transport(
        product.transport, as_const(trial_temperature),
        Span<const FieldView>{run.species_trial.data(), run.species_trial.size()},
        as_const(molecular_viscosity), as_const(effective_viscosity),
        as_const(heat_capacity), conductivity, enthalpy_diffusivity);
  prerequisite = exchange_effective_thermal_ghosts(
      product.coupled_thermal_halo, stage, product.boundary, conductivity,
      enthalpy_diffusivity, molecular_viscosity, effective_viscosity,
      velocity_gradient, prerequisite,
      product.transport.has_effective_enthalpy_transport());
  return product.reductions.consensus(prerequisite);
}

Status ProductDriver::Impl::Trial::refresh_coupled_state(StageId halo_stage, BoundaryThermophysicalGhostPhase phase, Status prerequisite) {
  run.boundary_thermo_certificate = {};
  BoundaryThermophysicalSurfaceCache surface_cache;
  Status refreshed = prerequisite;
  refreshed = resolve_static_boundary_values(
      run.communicator, product.boundary, product.boundary_specs, product.patch_inlets,
      product.geometry, product.patch, product.thermodynamics,
      attempt_pressure_reference, as_const(trial_density),
      as_const(trial_velocity), as_const(trial_enthalpy),
      {run.species_accepted.data(), run.species_accepted.size()},
      {run.passive_accepted.data(), run.passive_accepted.size()},
      {run.species_values.data(), run.species_values.size()}, run.boundary_scalars,
      run.boundary_vectors, run.boundary_normal_gradients, true, refreshed, as_const(trial_pressure));
  run.halo_views[0U] = trial_velocity;
  run.halo_views[1U] = trial_density;
  run.halo_views[2U] = trial_pressure;
  run.halo_views[3U] = trial_enthalpy;
  run.halo_views[4U] = trial_temperature;
  refreshed =
      exchange(product.coupled_state_halo, halo_stage, 5U, refreshed);
  if (refreshed) {
    trial_velocity = run.halo_views[0U];
    trial_density = run.halo_views[1U];
    trial_pressure = run.halo_views[2U];
    trial_enthalpy = run.halo_views[3U];
    trial_temperature = run.halo_views[4U];
    refreshed = apply_boundary_ghosts(
        BoundaryStage::momentum, product.boundary,
        {&trial_velocity, 1U}, boundary_values);
  }
  if (refreshed)
    refreshed = apply_boundary_ghosts(
        BoundaryStage::pressure, product.boundary,
        {&trial_pressure, 1U}, boundary_values);
  if (refreshed)
    refreshed = apply_boundary_ghosts(
        BoundaryStage::enthalpy, product.boundary,
        {&trial_enthalpy, 1U}, boundary_values);
  // Conditional outlet targets depend on the current velocity/owner state.
  // Refresh the scalar mirrors together with h before deriving boundary
  // rho. The candidate path uses the same closure, including at alpha zero.
  if (refreshed && !product.fields.scalars.empty()) {
    halo_count = 0U;
    append_scalar_halo_views(product.fields, run.species_trial, run.passive_trial,
                             run.halo_views, halo_count);
    refreshed = apply_boundary_ghosts(
        BoundaryStage::scalar, product.boundary,
        {run.halo_views.data(), halo_count}, boundary_values);
  }
  if (refreshed) {
    std::vector<BoundaryGhostFieldAuthority>& authorities =
        run.boundary_thermo_authority_fields;
    if (authorities.size() != run.species_accepted.size() + 2U) {
      refreshed = {StatusCode::invalid_plan, kProductBinding};
    } else {
      authorities[0U] =
          make_boundary_ghost_field_authority(as_const(trial_pressure));
      authorities[1U] =
          make_boundary_ghost_field_authority(as_const(trial_enthalpy));
      for (std::size_t species = 0U; species < run.species_accepted.size();
           ++species) {
        const ConstFieldView view = run.species_accepted[species];
        authorities[species + 2U] =
            make_boundary_ghost_field_authority(view);
      }
      std::uint64_t producer = detail::product_mix(
          product.coupled_state_halo.instance_identity(),
          product.stage_halos[1U].instance_identity());
      producer = detail::product_mix(producer, halo_stage);
      if (producer == 0U) producer = 1U;
      const std::int32_t reach_value = std::max(
          {trial_pressure.ghosts.x, trial_pressure.ghosts.y,
           trial_pressure.ghosts.z});
      if (reach_value <= 0 || reach_value > UINT8_MAX) {
        refreshed = {StatusCode::invalid_plan, kProductBinding};
      } else {
        const BoundaryThermophysicalGhostAuthority authority{
            static_cast<std::uintptr_t>(producer),
            product.boundary.revision(),
            product.boundary.local_layout_fingerprint(),
            cells,
            trial_pressure.ghosts,
            static_cast<std::uint8_t>(reach_value),
            {authorities.data(), authorities.size()}};
        BoundaryThermophysicalGhostCertificate candidate;
        refreshed = BoundaryThermophysicalFaceClosure::close(
            product.boundary, product.thermodynamics, product.transport,
            {attempt_pressure_reference, as_const(trial_pressure),
             as_const(trial_enthalpy),
             {run.species_accepted.data(), run.species_accepted.size()},
             authority, BoundaryThermophysicalClosureKind::physical_inlet_face},
            {trial_density, trial_temperature, heat_capacity,
             compressibility, enthalpy_compressibility,
             molecular_viscosity, conductivity,
             enthalpy_diffusivity},
            {step.generation, product.geometry.fingerprint(),
             pressure_reference_certificate.pressure_reference,
             product.boundary.revision(), phase},
            candidate, boundary_close_workspace, surface_cache);
        if (refreshed) run.boundary_thermo_certificate = candidate;
      }
    }
  }
  refreshed = product.reductions.consensus(refreshed);
  if (!refreshed) return refreshed;
  if (refreshed && product.ibm_gradient_donors.has_value()) {
    std::array<FieldView, 1U> donor_fields{trial_velocity};
    refreshed = product.ibm_gradient_donors->exchange(
        kIbmGradientDonorStage,
        {donor_fields.data(), donor_fields.size()});
    trial_velocity = donor_fields[0U];
  }
  refreshed = product.reductions.consensus(refreshed);
  if (!refreshed) return refreshed;
  if (refreshed)
    refreshed = runtime_write_view(product.fields.velocity_gradient,
                                   velocity_gradient);
  if (refreshed) {
    const std::array<ConstFieldView, 1U> reads{as_const(trial_velocity)};
    const std::array<FieldView, 1U> writes{velocity_gradient};
    refreshed = cartesian_gradient(
        product.equations.kernels(),
        {{reads.data(), reads.size()}, {writes.data(), writes.size()},
         full_box, 0U, 0U, 3U, 0U, nullptr});
  }
  if (refreshed && product.ibm_equations.has_value())
    refreshed = product.ibm_equations->correct_velocity_gradient(
        as_const(trial_velocity), velocity_gradient);
  if (refreshed)
    refreshed = runtime_write_view(product.fields.effective_viscosity,
                                   effective_viscosity);
  if (refreshed && !cold_hold_sgs) {
    const TurbulenceUpdateInput turbulence_input{
        as_const(trial_density), as_const(molecular_viscosity), {},
        velocity_gradient.revision, as_const(velocity_gradient)};
    refreshed = product.turbulence.update(
        turbulence_input, effective_viscosity, turbulence_certificate);
  }
  refreshed = refresh_live_effective_thermal_ghosts(halo_stage, refreshed);
  if (refreshed)
    refreshed = BoundaryThermophysicalFaceClosure::refresh_inlet_material(
        product.boundary, product.thermodynamics, product.transport,
        attempt_pressure_reference, as_const(trial_pressure),
        {{}, {}, {}, {}, {}, molecular_viscosity, conductivity,
         enthalpy_diffusivity}, effective_viscosity,
        as_const(trial_enthalpy), {run.species_accepted.data(), run.species_accepted.size()},
        boundary_refresh_workspace, surface_cache);
  refreshed = product.reductions.consensus(refreshed);
  if (!refreshed) return refreshed;
  // Publish the final viscosity, not the value preceding this turbulence
  // update: the IBM heating uses the very same remote traction donors.
  if (product.ibm_rate_donors.has_value()) {
    halo_count = 0U;
    run.halo_views[halo_count++] = trial_pressure;
    run.halo_views[halo_count++] = product.unity_lewis_enthalpy ? trial_enthalpy : trial_temperature;
    run.halo_views[halo_count++] = effective_viscosity;
    append_scalar_halo_views(product.fields, run.species_trial, run.passive_trial,
                             run.halo_views, halo_count);
    refreshed = product.ibm_rate_donors->exchange(
        161U, {run.halo_views.data(), halo_count});
    if (refreshed) {
      trial_pressure = run.halo_views[0U];
      (product.unity_lewis_enthalpy ? trial_enthalpy : trial_temperature) = run.halo_views[1U];
      effective_viscosity = run.halo_views[2U];
      species_index = 0U;
      passive_index = 0U;
      for (std::size_t index = 0U;
           index < product.fields.scalars.size(); ++index) {
        if (product.fields.scalar_roles[index] ==
            TransportedScalarRole::species) {
          run.species_trial[species_index] = run.halo_views[index + 3U];
          run.species_accepted[species_index] =
              as_const(run.species_trial[species_index]);
          ++species_index;
        } else {
          run.passive_trial[passive_index++] = run.halo_views[index + 3U];
        }
      }
    }
  }
  return product.reductions.consensus(refreshed);
}

}  // namespace hundun
