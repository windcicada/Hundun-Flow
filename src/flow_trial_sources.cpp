// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow_trial_detail.hpp"
#include "app_advance_detail.hpp"

namespace hundun {

using plan_detail::kProductBinding;
using plan_detail::kProductCollective;
using plan_detail::resolve_static_boundary_values;

void ProductDriver::Impl::Trial::select_enthalpy_sources(EquationAssemblyContext& context) {
  if(product.spray.enabled())context.contribution_stage=2;
  if(dual_esf) {
    context.contribution_stage=detail::ProductEsf::transport_source_stage;
    if(product.spray.enabled())context.additional_contribution_stage=2;
  }
}

Span<const EquationContributionView> ProductDriver::Impl::Trial::current_species_contributions() {
  const auto chemistry=product.reaction.coupling_contributions();
  if (!cold_method || !product.spray.enabled()) return chemistry;
  const auto count=product.fields.coupled_species_sources.size();
  if (!product.reaction.enabled()) return {parcel_species_sources.data(),count};
  if (chemistry.size!=count) return {};
  for(std::size_t s=0;s<count;++s) {
    // Source buffers are refreshed by the chemistry correction. Rebuild
    // these views at consumption so their revisions remain authoritative.
    const auto chemical=chemistry.data[s];
    const auto parcel=parcel_species_sources[s];
    if(chemical.conserved_quantity!=parcel.conserved_quantity)return {};
    const bool chemical_first=chemical.stage<parcel.stage;
    coupled_species_sources[2*s]=chemical_first ? chemical : parcel;
    coupled_species_sources[2*s+1]=chemical_first ? parcel : chemical;
  }
  return {coupled_species_sources.data(),2*count};
}

bool ProductDriver::Impl::Trial::prepare_sources() {
  FieldView accepted_source_mu, accepted_source_gradient, accepted_source_effective;
  if ((cold_method && product.reaction.mixing_enabled()) || product.spray.sgs_enabled()) {
    // REFERENCE refreshes viscosity before scalar/chemistry advancement. Rebuild
    // the accepted transport state after every attempt, including retries;
    // endpoint and candidate solves may have replaced the shared workspace.
    FieldView mu, effective, gradient;
    if (status) status = runtime_write_view(product.fields.molecular_viscosity, mu);
    if (status) status = runtime_write_view(product.fields.effective_viscosity, effective);
    if (status) status = runtime_write_view(product.fields.velocity_gradient, gradient);
    for (int z = 0; z < cells.z && status; ++z)
      for (int y = 0; y < cells.y && status; ++y)
        for (int x = 0; x < cells.x && status; ++x) {
          const Int3 cell{x, y, z};
          for (std::size_t species = 0; species < run.species_history.size(); ++species)
            run.species_values[species] = run.species_history[species].accepted.unchecked(cell, 0);
          MolecularTransportState material;
          status = product.transport.evaluate(
              temperature_history.accepted.unchecked(cell, 0),
              {run.species_values.data(), run.species_values.size()}, material);
          if (status) mu.unchecked(cell, 0) = material.viscosity;
        }
    if (status) {
      const std::array<ConstFieldView, 1> reads{velocity_history.accepted};
      const std::array<FieldView, 1> writes{gradient};
      status = cartesian_gradient(product.equations.kernels(),
          {{reads.data(), reads.size()}, {writes.data(), writes.size()},
           full_box, 0U, 0U, 3U, 0U, nullptr});
    }
    if (status && product.ibm_equations)
      status = product.ibm_equations->correct_velocity_gradient(
          velocity_history.accepted, gradient);
    TurbulenceCertificate certificate;
    if (status)
      status = product.turbulence.update(
          {rho_history.accepted, as_const(mu), {}, gradient.revision, as_const(gradient)},
          effective, certificate);
    accepted_source_mu = mu;
    accepted_source_gradient = gradient;
    accepted_source_effective = effective;
  }
  if (cold_method && product.reaction.enabled()) {
    // Rebuild the source from committed state on every attempt. CN/BE PaSR
    // freezes a finite-interval increment, recomputed for each attempted dt.
    // Endpoint preparation can partially overwrite this workspace before a
    // failed attempt rolls back its state layers. Outer solves and their final
    // equation audit share this accepted-state source until endpoint preparation.
    const auto accepted_history = [](PrimitiveHistory value) noexcept {
      value.trial = value.accepted;
      return value;
    };
    std::array<PrimitiveHistory, UINT8_MAX> accepted_species{};
    for (std::size_t species = 0; species < run.species_history.size(); ++species)
      accepted_species[species] = accepted_history(run.species_history[species]);
    EquationStateView accepted_state; accepted_state.fixed_thermodynamic_pressure=product.thermodynamics.fixed_pressure_pa();
    accepted_state.density = accepted_history(rho_history);
    accepted_state.velocity = accepted_history(velocity_history);
    accepted_state.pressure_perturbation = accepted_history(pressure_history);
    accepted_state.enthalpy = accepted_history(enthalpy_history);
    accepted_state.temperature = accepted_history(temperature_history);
    accepted_state.pressure_reference = run.pressure_reference;
    accepted_state.accepted_pressure_reference = run.pressure_reference;
    accepted_state.previous_pressure_reference = run.previous_pressure_reference;
    accepted_state.independent_species =
        {accepted_species.data(), run.species_history.size()};
    EquationMaterialView accepted_material;
    accepted_material.molecular_viscosity = as_const(accepted_source_mu);
    accepted_material.effective_viscosity = as_const(accepted_source_effective);
    if (status && product.reaction.interval_enabled())
      status = product.reaction.clear_interval(product.layers, cells);
    else if (status)
      status = detail::measure_elapsed(run.physics_nanoseconds[0U],
          product.reaction.enabled() && !product.reaction.transport_reaction_enabled(), [&]() noexcept {
        return product.reaction.prepare(
          accepted_state, product.thermodynamics, accepted_material,
          product.equations.kernels(), product.layers, cells,
          {product.pressure_mg_cell_activity.data(),
           product.pressure_mg_cell_activity.size()},
          run.time.accepted_step(),run.time.time(),step.dt);
      });
    status = product.reductions.consensus(status);
    if (!status) {
      status = detail::review_attempt(run.communicator, run.transaction, status, prepared);
      run.finish_stage_timings();
      return false;
    }
  }

  statistical_heat_slot = product.spray.enabled() ? 1U : 0U;

  attempt_closed_mass_target = run.closed_mass_target;

  if (status && product.spray.enabled()) {
    std::array<FieldView, UINT8_MAX> inputs{};
    FieldView pressure, enthalpy, velocity;
    status = product.layers.view(StateRole::accepted_n, product.fields.pressure,
                                 pressure);
    if (status)
      status = product.layers.view(StateRole::accepted_n,
                                   product.fields.enthalpy, enthalpy);
    if (status)
      status = product.layers.view(StateRole::accepted_n,
                                   product.fields.velocity, velocity);
    for (std::size_t i = 0;
         i < product.fields.species_conserved.size() && status; ++i)
      status =
          product.layers.view(StateRole::accepted_n,
                              product.fields.species_conserved[i], inputs[i]);
    status = product.reductions.consensus(status);
    if (status)
      status = product.spray.prepare(
          {step.accepted_step, step.generation, 1}, step.dt, run.pressure_reference,
          rho_history.accepted, pressure, enthalpy, velocity,
          {inputs.data(), product.fields.species_conserved.size()},
          &product.turbulence, as_const(accepted_source_mu),
          as_const(accepted_source_gradient));
    if (status)
      status =
          runtime_write_view(product.fields.coupled_mass_source, spray_mass);
    if (status)
      status = runtime_write_view(product.fields.coupled_enthalpy_source,
                                  spray_enthalpy);
    if (status)
      status = runtime_write_view(product.fields.coupled_momentum_source,
                                  spray_momentum);
    for (std::size_t i = 0;
         i < product.fields.coupled_species_sources.size() && status; ++i) {
      status = runtime_write_view(product.fields.coupled_species_sources[i],
                                  spray_sources[i]);
      if (status)
        status =
            runtime_write_view(product.fields.coupled_total_species_sources[i],
                               combined_sources[i]);
    }
    double mass_delta = 0;
    const auto exchange = product.spray.exchange();
    const auto mapping = product.gas_phase().independent;
    if(mapping.size!=product.fields.coupled_species_sources.size())
      status = {StatusCode::invalid_plan, kProductBinding};
    if (status &&
        (!exchange.available ||
         exchange.cell_count != std::size_t(cells.x) * cells.y * cells.z))
      status = {StatusCode::invalid_plan, kProductBinding};
    std::size_t index = 0;
    for (int z = 0; z < cells.z && status; ++z)
      for (int y = 0; y < cells.y; ++y)
        for (int x = 0; x < cells.x; ++x, ++index) {
          const Int3 cell{x, y, z};
          const auto &row = exchange.cells[index];
          const double scale = 1. / (row.volume_m3 * step.dt);
          spray_mass.unchecked(cell, 0) = row.gas.gas_mass_delta_kg * scale;
          spray_enthalpy.unchecked(cell, 0) =
              (row.gas.gas_thermochemical_enthalpy_delta_j +
               (product.equations.enthalpy().conservative_total_energy()
                    ? row.gas.gas_kinetic_energy_delta_j : 0.)) * scale;
          for (unsigned d = 0; d < 3; ++d)
            spray_momentum.unchecked(cell, d) =
                row.gas.gas_momentum_delta_kg_m_per_s[d] * scale;
          for (std::size_t s = 0;
               s < product.fields.coupled_species_sources.size(); ++s)
            spray_sources[s].unchecked(cell, 0) =
                row.gas_species_mass_delta_kg[mapping.data[s]] * scale;
          mass_delta += row.gas.gas_mass_delta_kg;
          phase_sources.mass_kg_s += static_cast<long double>(row.gas.gas_mass_delta_kg) / step.dt;
          phase_sources.energy_w +=
              (static_cast<long double>(row.gas.gas_thermochemical_enthalpy_delta_j) +
               row.gas.gas_kinetic_energy_delta_j) / step.dt;
        }
    status = product.reductions.consensus(status);
    if (status) {
      double global_delta = 0;
      if (MPI_Allreduce(&mass_delta, &global_delta, 1, MPI_DOUBLE, MPI_SUM,
                        run.communicator) != MPI_SUCCESS)
        status = {StatusCode::mpi_failure, kProductCollective};
      attempt_closed_mass_target += global_delta;
      if (!std::isfinite(attempt_closed_mass_target) ||
          attempt_closed_mass_target <= 0)
        status = {StatusCode::rejected_step, kProductBinding};
    }
    if (status) {
      coupled_mass_source = {as_const(spray_mass), product.spray.fingerprint(),
                             step.generation};
      auto &source = momentum_sources[0];
      source.explicit_source_density = as_const(spray_momentum);
      source.conserved_quantity = product.fields.velocity;
      source.units.si_exponents = {1, -2, -2, 0, 0, 0, 0};
      source.stage = 1;
      source.explicit_source_field = product.fields.coupled_momentum_source;
      source.capability = ContributionCapability::parcel_exchange;
      source.source_identity = product.spray.fingerprint();
      momentum_contributions = {momentum_sources.data(), 1};
      enthalpy_sources[0] = source;
      enthalpy_sources[0].explicit_source_density = as_const(spray_enthalpy);
      enthalpy_sources[0].conserved_quantity = product.fields.enthalpy;
      enthalpy_sources[0].units.si_exponents = {1, -1, -3, 0, 0, 0, 0};
      enthalpy_sources[0].stage = 2;
      enthalpy_sources[0].explicit_source_field =
          product.fields.coupled_enthalpy_source;
      enthalpy_contributions = {enthalpy_sources.data(), 1};
      if (cold_method)
        for (std::size_t s=0;s<product.fields.coupled_species_sources.size();++s) {
          auto& species=parcel_species_sources[s];
          species=source;
          species.explicit_source_density=as_const(spray_sources[s]);
          species.conserved_quantity=product.fields.species_conserved[s];
          species.units.si_exponents={1,-3,-1,0,0,0,0};
          species.stage=2;
          species.explicit_source_field=product.fields.coupled_species_sources[s];
        }
      for (std::size_t s = 0; s < run.species_rate_history.size(); ++s)
        run.species_rate_history[s].current = as_const(spray_sources[s]);
    }
  }

  std::array<FieldView, esf::maximum_fields> post_esf{};

  if (status && product.spray.enabled() && product.esf.enabled()) {
    status = runtime_write_view(product.fields.post_enthalpy, post_h);
    if (status)
      status = runtime_write_view(product.fields.post_density, post_rho);
    if (status)
      status = runtime_write_view(product.fields.post_transport, post_cache);
    if (status)
      status =
          runtime_write_view(product.fields.post_enthalpy_rate, post_h_rate);
    if (status)
      status =
          runtime_write_view(product.fields.post_diffusivity, post_diffusivity);
    std::size_t ns = 0, np = 0;
    for (std::size_t i = 0; i < product.fields.scalars.size() && status; ++i) {
      const bool species =
          product.fields.scalar_roles[i] == TransportedScalarRole::species;
      auto &field = species ? post_species[ns] : post_passives[np];
      auto &rate = species ? post_species_rates[ns] : post_passive_rates[np];
      status = runtime_write_view(product.fields.post_scalars[i], field);
      if (status)
        status = runtime_write_view(product.fields.post_scalar_rates[i], rate);
      if (species)
        ++ns;
      else
        ++np;
    }
    const auto nf = product.fields.esf_fields.size();
    for (std::size_t f = 0; f < nf && status; ++f)
      status =
          runtime_write_view(product.fields.post_esf_fields[f], post_esf[f]);
    if (status)
      status = product.esf.deposit_sources(
          product.spray.exchange(), product.reaction, product.thermodynamics,
          product.transport, {step.accepted_step, step.generation, 1},
          rho_history.accepted, pressure_history.accepted, run.pressure_reference,
          {esf_accepted.data(), nf}, esf_transport, post_rho,
          {post_esf.data(), nf}, {post_species.data(), ns}, post_h, post_cache);
    if (status)
      for (std::size_t p = 0; p < np; ++p)
        for (int z = 0; z < cells.z; ++z)
          for (int y = 0; y < cells.y; ++y)
            for (int x = 0; x < cells.x; ++x) {
              const Int3 c{x, y, z};
              post_passives[p].unchecked(c, 0) =
                  rho_history.accepted.unchecked(c, 0) *
                  run.passive_accepted[p].unchecked(c, 0) /
                  post_rho.unchecked(c, 0);
            }
    status = product.reductions.consensus(status);
    std::array<FieldView, UINT8_MAX + 8> exchanged{};
    std::array<ThermophysicalGhostAuthority, UINT8_MAX + 8> authorities{};
    std::size_t count = 0;
    exchanged[count++] = post_h;
    ns = 0;
    np = 0;
    for (auto role : product.fields.scalar_roles)
      exchanged[count++] = role == TransportedScalarRole::species
                               ? post_species[ns++]
                               : post_passives[np++];
    for (std::size_t f = 0; f < nf; ++f)
      exchanged[count++] = post_esf[f];
    exchanged[count++] = post_cache;
    if (status)
      status = product.spray.exchange_source_transport(
          {exchanged.data(), count}, product.boundary.revision(),
          {authorities.data(), count});
    if (product.ibm_equations) {
      status = product.reductions.consensus(
          status ? product.esf.preflight_immersed_exchange(
                       {exchanged.data(), count})
                 : status);
      if (status)
        status = product.esf.exchange_immersed({exchanged.data(), count});
    }
    if (status) {
      // The exchange certifies the registered workspaces; semantic aliases
      // retain their storage/revision when supplied to native h/Y operators.
      post_h = exchanged[0];
      post_h.field = product.fields.enthalpy;
      post_h_ghost = authorities[0];
      post_h_ghost.field = post_h.field;
      ns = 0;
      np = 0;
      for (std::size_t i = 0; i < product.fields.scalars.size(); ++i) {
        auto field = exchanged[i + 1];
        field.field = product.fields.scalars[i];
        auto ghost = authorities[i + 1];
        ghost.field = field.field;
        if (product.fields.scalar_roles[i] == TransportedScalarRole::species) {
          post_species[ns] = field;
          post_species_read[ns] = as_const(field);
          post_species_ghosts[ns++] = ghost;
        } else {
          post_passives[np] = field;
          post_passive_read[np] = as_const(field);
          post_passive_ghosts[np++] = ghost;
        }
      }
      for (std::size_t f = 0; f < nf; ++f)
        post_esf_read[f] =
            as_const(exchanged[1 + product.fields.scalars.size() + f]);
      post_cache = exchanged[count - 1];
      status = resolve_static_boundary_values(
          run.communicator, product.boundary, product.boundary_specs,
          product.patch_inlets, product.geometry, product.patch, product.thermodynamics,
          run.pressure_reference, as_const(post_rho), velocity_history.accepted,
          as_const(post_h), {post_species_read.data(), ns},
          {post_passive_read.data(), np},
          {run.species_values.data(), run.species_values.size()}, run.boundary_scalars,
          run.boundary_vectors, run.boundary_normal_gradients, false);
      std::array<FieldView, UINT8_MAX> post_scalar_aliases{};
      std::size_t si = 0, pi = 0;
      for (std::size_t i = 0; i < product.fields.scalars.size(); ++i)
        post_scalar_aliases[i] =
            product.fields.scalar_roles[i] == TransportedScalarRole::species
                ? post_species[si++]
                : post_passives[pi++];
      if (status)
        status = apply_boundary_ghosts(
            BoundaryStage::scalar, product.boundary,
            {post_scalar_aliases.data(), product.fields.scalars.size()},
            boundary_values);
      if (status)
        status =
            apply_boundary_ghosts(BoundaryStage::enthalpy, product.boundary,
                                  {&post_h, 1}, boundary_values);
      if (status)
        status = close_esf_boundaries(
            {exchanged.data() + 1 + product.fields.scalars.size(), nf},
            post_cache, post_h,
            {post_scalar_aliases.data(), product.fields.scalars.size()},
            as_const(post_rho));
      if (status)
        status = product.esf.source_diffusion(
            product.equations.kernels(), product.equations.enthalpy(),
            as_const(post_cache), as_const(post_h),
            {post_species_read.data(), ns}, post_h_rate,
            {post_species_rates.data(), ns}, {post_passive_read.data(), np},
            {post_passive_rates.data(), np}, post_diffusivity);
      for (std::size_t i = 0; i < ns; ++i)
        run.species_rate_history[i].accepted = as_const(post_species_rates[i]);
      for (std::size_t i = 0; i < np; ++i)
        run.passive_rate_history[i].accepted = as_const(post_passive_rates[i]);
    }
  }
  return true;
}

}  // namespace hundun
