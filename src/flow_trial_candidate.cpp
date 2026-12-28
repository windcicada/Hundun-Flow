// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow_trial_detail.hpp"
#include "data_terminal_audit.h"

namespace hundun {

using plan_detail::exchange_effective_thermal_ghosts;
using plan_detail::kCandidateCorrectionC1Stage;
using plan_detail::kCandidateCorrectionC2Stage;
using plan_detail::kCandidateFinalizerStateC1Stage;
using plan_detail::kCandidateFinalizerStateC2Stage;
using plan_detail::kCandidateStateC1Stage;
using plan_detail::kCandidateStateC2Stage;
using plan_detail::kFnvOffset;
using plan_detail::kIbmCandidateEnergyRateDonorStage;
using plan_detail::kIbmCandidateVelocityDonorStage;
using plan_detail::kProductBinding;
using plan_detail::kProductCollective;
using plan_detail::kProductPressureEnergy;
using plan_detail::product_double_bits;
using plan_detail::refresh_effective_thermal_transport;
using plan_detail::resolve_static_boundary_values;

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
using plan_detail::g_candidate_globalization_diagnostic;
using plan_detail::g_candidate_globalization_published;
using plan_detail::g_candidate_poison_armed;
using plan_detail::g_candidate_poison_corrector;
using plan_detail::g_candidate_poison_kind;
using plan_detail::g_candidate_poison_rank;
using plan_detail::publish_candidate_globalization_diagnostic;
#endif

namespace {

std::uint64_t product_ulp_distance(double left, double right) noexcept {
  if (!std::isfinite(left) || !std::isfinite(right))
    return std::numeric_limits<std::uint64_t>::max();
  const auto ordered = [](double value) noexcept {
    const std::uint64_t bits = product_double_bits(value);
    constexpr std::uint64_t sign = UINT64_C(1) << 63U;
    return (bits & sign) != 0U ? ~bits : bits | sign;
  };
  const std::uint64_t lhs = ordered(left);
  const std::uint64_t rhs = ordered(right);
  return lhs >= rhs ? lhs - rhs : rhs - lhs;
}

}  // namespace

Status ProductDriver::Impl::Trial::evaluate_pressure_energy_candidate(std::uint8_t corrector, const PisoFixedMomentumStageAuthority& bound_state, const PressureCorrectionCertificate& pressure, const PisoFixedMomentumExactCandidateCertificate* exact_baseline, PlanFingerprint direction, double alpha, std::size_t ordinal, ConstFaceFluxView baseline_flux, PressureEnergyCandidateArtifacts& artifacts) {
  detail::LocalPhaseTimer<8U> candidate_timer(
      run.pressure_energy_globalization.last_loop_work
          .local_phase_nanoseconds);
  initialize_candidate_sample(alpha, ordinal, corrector, direction,
                              artifacts);
  const bool full_alpha_zero_oracle =
      alpha == 0.0 && alpha_zero_diagnostic_oracle_armed();
  Status evaluated = revise_pressure_energy_candidate_workspaces();
  if (evaluated &&
      run.pressure_energy_candidate_species.size() != run.species_trial.size())
    evaluated = {StatusCode::invalid_plan, kProductBinding};
  for (std::size_t species = 0U;
       species < run.species_trial.size() && evaluated; ++species)
    if ((evaluated = copy_interior(
             as_const(run.species_trial[species]),
             run.pressure_energy_candidate_species[species]))) {
      run.pressure_energy_candidate_species_const[species] =
          as_const(run.pressure_energy_candidate_species[species]);
      run.pressure_energy_candidate_species_history[species] =
          run.species_history[species];
      run.pressure_energy_candidate_species_history[species].trial =
          run.pressure_energy_candidate_species_const[species];
    }
  evaluated = product.reductions.consensus(evaluated);
  if (!evaluated)
    return Status{evaluated.code,
                  kProductPressureEnergy + 201U};

  const StageId correction_stage =
      corrector == 1U ? kCandidateCorrectionC1Stage
                      : kCandidateCorrectionC2Stage;
  candidate_timer.phase(1U);
  const StageId state_stage =
      corrector == 1U ? kCandidateStateC1Stage
                      : kCandidateStateC2Stage;
  evaluated = product.coupler.form_fixed_momentum_scaled_pressure(
      bound_state, as_const(pressure_correction),
      product.candidate_correction_halo, alpha,
      pressure_energy_candidate_pressure_correction,
      artifacts.pressure_stage);
  if (!evaluated)
    return Status{evaluated.code,
                  kProductPressureEnergy + 202U};
  run.halo_views[0U] = pressure_energy_candidate_pressure_correction;
  evaluated = exchange(product.candidate_correction_halo,
                       correction_stage, 1U, evaluated);
  if (!evaluated)
    return Status{evaluated.code,
                  kProductPressureEnergy + 203U};
  pressure_energy_candidate_pressure_correction = run.halo_views[0U];
  evaluated = product.coupler.stage_fixed_momentum_velocity(
      bound_state, artifacts.pressure_stage,
      product.candidate_correction_halo,
      pressure_energy_candidate_pressure_correction,
      pressure_energy_candidate_velocity, artifacts.velocity_stage);
  if (!evaluated)
    return Status{evaluated.code,
                  kProductPressureEnergy + 204U};

  if (alpha == 0.0) {
    const bool velocity_matches = same_interior_bits(
        as_const(pressure_energy_candidate_velocity),
        as_const(trial_velocity));
    evaluated = product.reductions.consensus(
        velocity_matches
            ? Status{}
            : Status{StatusCode::invalid_plan,
                     kProductPressureEnergy});
    if (!evaluated) return evaluated;
  }

  candidate_timer.phase(2U);
  const double alpha_zero_oracle_tolerance = std::max(
      product.summary.terminal_eos_tolerance,
      256.0 * std::numeric_limits<double>::epsilon());
  double local_alpha_zero_oracle[7U]{};
  std::uint64_t local_alpha_zero_oracle_lineage = detail::product_mix(
      kFnvOffset, UINT64_C(0x61306f7261636c65));
  Status local;
  for (std::int32_t z = 0; z < cells.z && local; ++z) {
    for (std::int32_t y = 0; y < cells.y && local; ++y) {
      for (std::int32_t x = 0; x < cells.x; ++x) {
        const Int3 cell{x, y, z};
        const double scaled_enthalpy =
            alpha == 0.0
                ? 0.0
                : alpha * enthalpy_correction.unchecked(cell, 0U);
        const double candidate_pressure =
            alpha == 0.0
                ? trial_pressure.unchecked(cell, 0U)
                : trial_pressure.unchecked(cell, 0U) +
                      pressure_energy_candidate_pressure_correction
                          .unchecked(cell, 0U);
        const double candidate_enthalpy =
            alpha == 0.0
                ? trial_enthalpy.unchecked(cell, 0U)
                : trial_enthalpy.unchecked(cell, 0U) + scaled_enthalpy;
        pressure_energy_delta_temperature.unchecked(cell, 0U) =
            scaled_enthalpy;
        if (!std::isfinite(candidate_pressure) ||
            !std::isfinite(candidate_enthalpy) ||
            !(attempt_pressure_reference + candidate_pressure > 0.0)) {
          local = {StatusCode::rejected_step,
                   kProductPressureEnergy};
          break;
        }
        pressure_energy_candidate_pressure.unchecked(cell, 0U) =
            candidate_pressure;
        pressure_energy_candidate_enthalpy.unchecked(cell, 0U) =
            candidate_enthalpy;
        if (alpha == 0.0) {
          // The live base is already an EOS-closed state.  In a closed
          // domain it was obtained through the density-authority inverse
          // map; applying the pressure-authority inverse map again can
          // move rho by one ulp even when p/h/T/U are bit identical.
          // Preserve that exact base closure so alpha zero and its
          // frozen total flux share the same density authority.
          const double base_density =
              trial_density.unchecked(cell, 0U);
          const double base_temperature =
              trial_temperature.unchecked(cell, 0U);
          if (full_alpha_zero_oracle) {
            for (std::size_t species = 0U;
                 species < run.pressure_energy_candidate_species.size();
                 ++species)
              run.species_values[species] =
                  run.pressure_energy_candidate_species[species].unchecked(
                      cell, 0U);
            ThermoState oracle{};
            Status oracle_status = product.thermodynamics
                                       .evaluate_from_reference_pressure(
                                           attempt_pressure_reference,
                                           candidate_pressure,
                                           candidate_enthalpy,
                                           {run.species_values.data(),
                                            run.species_values.size()},
                                           {pressure_energy_candidate_velocity
                                                .unchecked(cell, 0U),
                                            pressure_energy_candidate_velocity
                                                .unchecked(cell, 1U),
                                            pressure_energy_candidate_velocity
                                                .unchecked(cell, 2U)},
                                           oracle, base_temperature);
            MolecularTransportState oracle_transport{};
            if (oracle_status)
              oracle_status = product.transport.evaluate(
                  oracle.temperature,
                  {run.species_values.data(), run.species_values.size()},
                  oracle_transport);
            double oracle_conductivity = 0.0;
            double oracle_enthalpy_diffusivity = 0.0;
            if (oracle_status) {
              oracle_conductivity = oracle_transport.conductivity;
              oracle_enthalpy_diffusivity =
                  oracle_transport.conductivity / oracle.cp;
              if (product.transport.has_effective_enthalpy_transport())
                oracle_status =
                    product.transport.effective_enthalpy_transport(
                        oracle_transport.viscosity,
                        effective_viscosity.unchecked(cell, 0U),
                        oracle.cp, oracle_conductivity,
                        oracle_enthalpy_diffusivity);
            }
            const auto normalized_difference =
                [](double left, double right) noexcept {
                  return std::abs(left - right) /
                         std::max(
                             {1.0, std::abs(left), std::abs(right)});
                };
            const double density_difference =
                oracle_status
                    ? std::abs(oracle.rho - base_density)
                    : std::numeric_limits<double>::infinity();
            const double temperature_difference =
                oracle_status
                    ? std::abs(oracle.temperature - base_temperature)
                    : std::numeric_limits<double>::infinity();
            double material_error =
                std::numeric_limits<double>::infinity();
            if (oracle_status) {
              material_error = 0.0;
              const std::array<std::pair<double, double>, 6U>
                  material_pairs{{
                      {oracle_transport.viscosity,
                       molecular_viscosity.unchecked(cell, 0U)},
                      {oracle.drho_dp_hY,
                       compressibility.unchecked(cell, 0U)},
                      {oracle.drho_dh_pY,
                       enthalpy_compressibility.unchecked(cell, 0U)},
                      {oracle_conductivity,
                       conductivity.unchecked(cell, 0U)},
                      {oracle.cp, heat_capacity.unchecked(cell, 0U)},
                      {oracle_enthalpy_diffusivity,
                       enthalpy_diffusivity.unchecked(cell, 0U)},
                  }};
              for (const auto& pair : material_pairs)
                material_error = std::max(
                    material_error,
                    normalized_difference(pair.first, pair.second));
            }
            const double density_error =
                normalized_difference(oracle.rho, base_density);
            const double temperature_error =
                normalized_difference(oracle.temperature,
                                      base_temperature);
            if (!oracle_status || !std::isfinite(density_difference) ||
                !std::isfinite(temperature_difference) ||
                !std::isfinite(material_error) ||
                density_error > alpha_zero_oracle_tolerance ||
                temperature_error > alpha_zero_oracle_tolerance ||
                material_error > alpha_zero_oracle_tolerance) {
              local = {StatusCode::rejected_step,
                       kProductPressureEnergy};
              break;
            }
            local_alpha_zero_oracle[0U] = std::max(
                local_alpha_zero_oracle[0U], density_difference);
            local_alpha_zero_oracle[1U] = std::max(
                local_alpha_zero_oracle[1U], temperature_difference);
            local_alpha_zero_oracle[2U] = std::max(
                local_alpha_zero_oracle[2U], material_error);
            local_alpha_zero_oracle[3U] = std::max(
                local_alpha_zero_oracle[3U], density_error);
            local_alpha_zero_oracle[4U] = std::max(
                local_alpha_zero_oracle[4U], temperature_error);
            local_alpha_zero_oracle[5U] = std::max(
                local_alpha_zero_oracle[5U],
                static_cast<double>(
                    product_ulp_distance(oracle.rho, base_density)));
            local_alpha_zero_oracle[6U] = std::max(
                local_alpha_zero_oracle[6U],
                static_cast<double>(product_ulp_distance(
                    oracle.temperature, base_temperature)));
            for (double value :
                 {candidate_pressure, candidate_enthalpy, oracle.rho,
                  oracle.temperature, oracle.cp, oracle.drho_dp_hY,
                  oracle.drho_dh_pY, oracle_transport.viscosity,
                  oracle_conductivity, oracle_enthalpy_diffusivity})
              local_alpha_zero_oracle_lineage = detail::product_mix(
                  local_alpha_zero_oracle_lineage,
                  product_double_bits(value));
          } else {
            // The production baseline consumes the already-certified
            // live closure.  Mix the actual bytes being reused so the
            // fast path retains a deterministic, nonzero numeric oracle
            // lineage without repeating EOS or transport evaluation.
            for (double value :
                 {candidate_pressure, candidate_enthalpy, base_density,
                  base_temperature,
                  heat_capacity.unchecked(cell, 0U),
                  compressibility.unchecked(cell, 0U),
                  enthalpy_compressibility.unchecked(cell, 0U),
                  molecular_viscosity.unchecked(cell, 0U),
                  conductivity.unchecked(cell, 0U),
                  enthalpy_diffusivity.unchecked(cell, 0U)})
              local_alpha_zero_oracle_lineage = detail::product_mix(
                  local_alpha_zero_oracle_lineage,
                  product_double_bits(value));
          }
          pressure_energy_candidate_density.unchecked(cell, 0U) =
              base_density;
          pressure_energy_candidate_temperature.unchecked(cell, 0U) =
              base_temperature;
          pressure_energy_candidate_molecular_viscosity.unchecked(
              cell, 0U) = molecular_viscosity.unchecked(cell, 0U);
          pressure_energy_candidate_compressibility.unchecked(cell, 0U) =
              compressibility.unchecked(cell, 0U);
          pressure_energy_candidate_enthalpy_compressibility.unchecked(
              cell, 0U) =
              enthalpy_compressibility.unchecked(cell, 0U);
          pressure_energy_candidate_thermal_conductivity.unchecked(
              cell, 0U) = conductivity.unchecked(cell, 0U);
          pressure_energy_candidate_heat_capacity.unchecked(cell, 0U) =
              heat_capacity.unchecked(cell, 0U);
          pressure_energy_candidate_enthalpy_diffusivity.unchecked(
              cell, 0U) = enthalpy_diffusivity.unchecked(cell, 0U);
          continue;
        }
        for (std::size_t species = 0U;
             species < run.pressure_energy_candidate_species.size();
             ++species)
          run.species_values[species] =
              run.pressure_energy_candidate_species[species].unchecked(
                  cell, 0U);
        ThermoState thermo;
        Status point =
            product.thermodynamics.evaluate_from_reference_pressure(
                attempt_pressure_reference, candidate_pressure,
                candidate_enthalpy,
                {run.species_values.data(), run.species_values.size()},
                {pressure_energy_candidate_velocity.unchecked(cell,
                                                                0U),
                 pressure_energy_candidate_velocity.unchecked(cell,
                                                                1U),
                 pressure_energy_candidate_velocity.unchecked(cell,
                                                                2U)},
                thermo, trial_temperature.unchecked(cell, 0U));
        MolecularTransportState transport;
        if (point)
          point = product.transport.evaluate(
              thermo.temperature,
              {run.species_values.data(), run.species_values.size()},
              transport);
        const bool admissible =
            point && std::isfinite(thermo.rho) && thermo.rho > 0.0 &&
            std::isfinite(thermo.temperature) &&
            thermo.temperature > 0.0 && std::isfinite(thermo.cp) &&
            thermo.cp > 0.0 &&
            std::isfinite(thermo.drho_dp_hY) &&
            thermo.drho_dp_hY > 0.0 &&
            std::isfinite(thermo.drho_dh_pY) &&
            thermo.drho_dh_pY < 0.0 &&
            std::isfinite(transport.viscosity) &&
            transport.viscosity > 0.0 &&
            std::isfinite(transport.conductivity) &&
            transport.conductivity > 0.0;
        if (!admissible) {
          local = {StatusCode::rejected_step,
                   kProductPressureEnergy};
          break;
        }
        pressure_energy_candidate_density.unchecked(cell, 0U) =
            thermo.rho;
        pressure_energy_candidate_temperature.unchecked(cell, 0U) =
            thermo.temperature;
        pressure_energy_candidate_molecular_viscosity.unchecked(
            cell, 0U) = transport.viscosity;
        pressure_energy_candidate_compressibility.unchecked(cell,
                                                              0U) =
            thermo.drho_dp_hY;
        pressure_energy_candidate_enthalpy_compressibility.unchecked(
            cell, 0U) = thermo.drho_dh_pY;
        pressure_energy_candidate_thermal_conductivity.unchecked(
            cell, 0U) = transport.conductivity;
        pressure_energy_candidate_heat_capacity.unchecked(cell, 0U) =
            thermo.cp;
        pressure_energy_candidate_enthalpy_diffusivity.unchecked(
            cell, 0U) = transport.conductivity / thermo.cp;
      }
    }
  }
  evaluated = product.reductions.consensus(local);
  if (!evaluated)
    return Status{evaluated.code,
                  kProductPressureEnergy + 205U};
  if (full_alpha_zero_oracle) {
    double global_alpha_zero_oracle[7U]{};
    evaluated = product.reductions.checked_max(
        {local_alpha_zero_oracle, 7U},
        {global_alpha_zero_oracle, 7U});
    if (!evaluated) return evaluated;
    artifacts.alpha_zero_density_oracle_difference =
        global_alpha_zero_oracle[0U];
    artifacts.alpha_zero_temperature_oracle_difference =
        global_alpha_zero_oracle[1U];
    artifacts.alpha_zero_material_oracle_error =
        global_alpha_zero_oracle[2U];
    artifacts.alpha_zero_density_oracle_relative_error =
        global_alpha_zero_oracle[3U];
    artifacts.alpha_zero_temperature_oracle_relative_error =
        global_alpha_zero_oracle[4U];
    artifacts.alpha_zero_density_oracle_ulp =
        static_cast<std::uint64_t>(global_alpha_zero_oracle[5U]);
    artifacts.alpha_zero_temperature_oracle_ulp =
        static_cast<std::uint64_t>(global_alpha_zero_oracle[6U]);
  }

  ConstFieldView candidate_compressibility_semantic = semantic_field(
      as_const(pressure_energy_candidate_compressibility),
      product.fields.compressibility);
  evaluated = prepare_exact_thermodynamic_candidate(
      pressure,
      as_const(pressure_energy_candidate_pressure_correction),
      as_const(pressure_energy_delta_temperature),
      as_const(pressure_energy_candidate_enthalpy),
      as_const(pressure_energy_candidate_density),
      as_const(pressure_energy_candidate_temperature),
      candidate_compressibility_semantic,
      {run.pressure_energy_candidate_species_const.data(),
       run.pressure_energy_candidate_species_const.size()},
      {run.species_accepted.data(), run.species_accepted.size()},
      artifacts.exact);
  if (!evaluated)
    return Status{evaluated.code,
                  kProductPressureEnergy + 206U};
  artifacts.pressure_reference = attempt_pressure_reference;
  if (pressure_reference_kind == PressureReferenceKind::closed_mass) {
    if (!artifacts.exact.closed_gauge.valid())
      return Status{StatusCode::invalid_plan,
                    kProductPressureEnergy};
    artifacts.pressure_reference =
        artifacts.exact.closed_gauge.next_pressure_reference;
    const double shift = artifacts.exact.closed_gauge.shift;
    for (std::int32_t z = 0; z < cells.z; ++z)
      for (std::int32_t y = 0; y < cells.y; ++y)
        for (std::int32_t x = 0; x < cells.x; ++x)
          pressure_energy_candidate_pressure.unchecked({x, y, z},
                                                         0U) -= shift;
  }

  // Establish every candidate neighbour authority before any physical
  // boundary closure mutates face ghosts.  IBM reconstruction is a
  // separate remote-donor authority below; neither route is permitted
  // to borrow the live trial FieldIds.
  candidate_timer.phase(3U);
  run.halo_views[0U] = pressure_energy_candidate_velocity;
  run.halo_views[1U] = pressure_energy_candidate_density;
  run.halo_views[2U] = pressure_energy_candidate_pressure;
  run.halo_views[3U] = pressure_energy_candidate_enthalpy;
  run.halo_views[4U] = pressure_energy_candidate_temperature;
  for (std::size_t species = 0U;
       species < run.pressure_energy_candidate_species.size(); ++species)
    run.halo_views[species + 5U] =
        run.pressure_energy_candidate_species[species];
  const std::size_t candidate_state_halo_count =
      5U + run.pressure_energy_candidate_species.size();
  evaluated =
      exchange(product.candidate_state_halo, state_stage,
               candidate_state_halo_count, evaluated);
  if (!evaluated)
    return Status{evaluated.code,
                  kProductPressureEnergy + 207U};
  pressure_energy_candidate_velocity = run.halo_views[0U];
  pressure_energy_candidate_density = run.halo_views[1U];
  pressure_energy_candidate_pressure = run.halo_views[2U];
  pressure_energy_candidate_enthalpy = run.halo_views[3U];
  pressure_energy_candidate_temperature = run.halo_views[4U];
  for (std::size_t species = 0U;
       species < run.pressure_energy_candidate_species.size(); ++species) {
    run.pressure_energy_candidate_species[species] =
        run.halo_views[species + 5U];
    run.pressure_energy_candidate_species_const[species] =
        as_const(run.pressure_energy_candidate_species[species]);
    run.pressure_energy_candidate_species_history[species].trial =
        run.pressure_energy_candidate_species_const[species];
  }

  if (pressure_reference_kind ==
      PressureReferenceKind::boundary_absolute) {
    halo_count = 0U;
    run.halo_views[halo_count++] = pressure_energy_candidate_pressure;
    run.halo_views[halo_count++] = pressure_energy_candidate_enthalpy;
    run.halo_views[halo_count++] = pressure_energy_candidate_density;
    run.halo_views[halo_count++] = pressure_energy_candidate_temperature;
    run.halo_views[halo_count++] = pressure_energy_candidate_velocity;
    for (FieldView species : run.pressure_energy_candidate_species)
      run.halo_views[halo_count++] = species;
    evaluated = exchange(product.candidate_finalizer_state_halo,
                         corrector == 1U
                             ? kCandidateFinalizerStateC1Stage
                             : kCandidateFinalizerStateC2Stage,
                         halo_count, evaluated);
    if (!evaluated)
      return Status{evaluated.code,
                    kProductPressureEnergy + 252U};
    pressure_energy_candidate_pressure = run.halo_views[0U];
    pressure_energy_candidate_enthalpy = run.halo_views[1U];
    pressure_energy_candidate_density = run.halo_views[2U];
    pressure_energy_candidate_temperature = run.halo_views[3U];
    pressure_energy_candidate_velocity = run.halo_views[4U];
    for (std::size_t species = 0U;
         species < run.pressure_energy_candidate_species.size(); ++species) {
      run.pressure_energy_candidate_species[species] =
          run.halo_views[species + 5U];
      run.pressure_energy_candidate_species_const[species] =
          as_const(run.pressure_energy_candidate_species[species]);
      run.pressure_energy_candidate_species_history[species].trial =
          run.pressure_energy_candidate_species_const[species];
      FieldView semantic_species =
          run.pressure_energy_candidate_species[species];
      semantic_species.field = run.species_trial[species].field;
      run.pressure_energy_candidate_species_boundary_aliases[species] =
          as_const(semantic_species);
    }
    evaluated = resolve_static_boundary_values(
        run.communicator, product.boundary, product.boundary_specs, product.patch_inlets,
        product.geometry, product.patch, product.thermodynamics,
        artifacts.pressure_reference,
        as_const(pressure_energy_candidate_density),
        as_const(pressure_energy_candidate_velocity),
        as_const(pressure_energy_candidate_enthalpy),
        {run.pressure_energy_candidate_species_boundary_aliases.data(),
         run.pressure_energy_candidate_species_boundary_aliases.size()},
        {run.passive_accepted.data(), run.passive_accepted.size()},
        {run.species_values.data(), run.species_values.size()},
        run.boundary_scalars, run.boundary_vectors,
        run.boundary_normal_gradients, true, evaluated, as_const(pressure_energy_candidate_pressure));
    FieldView semantic_pressure = pressure_energy_candidate_pressure;
    semantic_pressure.field = product.fields.pressure;
    FieldView semantic_enthalpy = pressure_energy_candidate_enthalpy;
    semantic_enthalpy.field = product.fields.enthalpy;
    FieldView semantic_velocity = pressure_energy_candidate_velocity;
    semantic_velocity.field = product.fields.velocity;
    if (evaluated)
      evaluated = apply_boundary_ghosts(
          BoundaryStage::pressure, product.boundary,
          {&semantic_pressure, 1U}, boundary_values);
    if (evaluated)
      evaluated = apply_boundary_ghosts(
          BoundaryStage::enthalpy, product.boundary,
          {&semantic_enthalpy, 1U}, boundary_values);
    if (evaluated)
      evaluated = apply_boundary_ghosts(
          BoundaryStage::momentum, product.boundary,
          {&semantic_velocity, 1U}, boundary_values);
    if (evaluated && !product.fields.scalars.empty()) {
      std::size_t species_index = 0U;
      std::size_t passive_index = 0U;
      for (std::size_t scalar = 0U;
           scalar < product.fields.scalars.size(); ++scalar) {
        if (product.fields.scalar_roles[scalar] ==
            TransportedScalarRole::species) {
          if (species_index >=
              run.pressure_energy_candidate_species.size()) {
            evaluated = {StatusCode::invalid_plan, kProductBinding};
            break;
          }
          run.halo_views[scalar] =
              run.pressure_energy_candidate_species[species_index];
          run.halo_views[scalar].field =
              product.fields.scalars[scalar];
          ++species_index;
        } else {
          if (passive_index >= run.passive_low.size()) {
            evaluated = {StatusCode::invalid_plan, kProductBinding};
            break;
          }
          // BoundaryStage::scalar validates the complete transported
          // field set.  Candidate energy/EOS does not consume passive
          // scalars, so use the already-preallocated low-order scratch
          // solely as a non-live carrier for those physical ghosts.
          run.halo_views[scalar] = run.passive_low[passive_index++];
        }
      }
      if (species_index != run.pressure_energy_candidate_species.size() ||
          passive_index != run.passive_trial.size())
        evaluated = {StatusCode::invalid_plan, kProductBinding};
      if (evaluated)
        evaluated = apply_boundary_ghosts(
            BoundaryStage::scalar, product.boundary,
            {run.halo_views.data(), product.fields.scalars.size()},
            boundary_values);
      species_index = 0U;
      passive_index = 0U;
      for (std::size_t scalar = 0U;
           scalar < product.fields.scalars.size() && evaluated;
           ++scalar) {
        if (product.fields.scalar_roles[scalar] ==
            TransportedScalarRole::species) {
          run.pressure_energy_candidate_species_boundary_aliases
              [species_index++] = as_const(run.halo_views[scalar]);
        } else {
          ++passive_index;
        }
      }
    }
    if (evaluated) {
      std::vector<BoundaryGhostFieldAuthority>& authorities =
          run.boundary_thermo_authority_fields;
      if (authorities.size() !=
          run.pressure_energy_candidate_species.size() + 2U) {
        evaluated = {StatusCode::invalid_plan, kProductBinding};
      } else {
        authorities[0U] = make_boundary_ghost_field_authority(
            as_const(semantic_pressure));
        authorities[1U] = make_boundary_ghost_field_authority(
            as_const(semantic_enthalpy));
        for (std::size_t species = 0U;
             species <
             run.pressure_energy_candidate_species_boundary_aliases.size();
             ++species)
          authorities[species + 2U] =
              make_boundary_ghost_field_authority(
                  run.pressure_energy_candidate_species_boundary_aliases
                      [species]);
        std::uint64_t producer = detail::product_mix(
            product.candidate_finalizer_state_halo.instance_identity(),
            state_stage);
        producer = detail::product_mix(
            producer, artifacts.pressure_stage.canonical_lineage());
        if (producer == 0U) producer = 1U;
        const std::int32_t reach_value = std::max(
            {semantic_pressure.ghosts.x, semantic_pressure.ghosts.y,
             semantic_pressure.ghosts.z});
        if (reach_value <= 0 || reach_value > UINT8_MAX) {
          evaluated = {StatusCode::invalid_plan, kProductBinding};
        } else {
          const BoundaryThermophysicalGhostAuthority authority{
              static_cast<std::uintptr_t>(producer),
              product.boundary.revision(),
              product.boundary.local_layout_fingerprint(), cells,
              semantic_pressure.ghosts,
              static_cast<std::uint8_t>(reach_value),
              {authorities.data(), authorities.size()}};
          evaluated = BoundaryThermophysicalFaceClosure::close(
              product.boundary, product.thermodynamics,
              product.transport,
              {artifacts.pressure_reference,
               as_const(semantic_pressure), as_const(semantic_enthalpy),
               {run.pressure_energy_candidate_species_boundary_aliases
                    .data(),
                run.pressure_energy_candidate_species_boundary_aliases
                    .size()},
               authority, BoundaryThermophysicalClosureKind::physical_inlet_face},
              {pressure_energy_candidate_density,
               pressure_energy_candidate_temperature,
               pressure_energy_candidate_heat_capacity,
               pressure_energy_candidate_compressibility,
               pressure_energy_candidate_enthalpy_compressibility,
               pressure_energy_candidate_molecular_viscosity,
               pressure_energy_candidate_thermal_conductivity,
               pressure_energy_candidate_enthalpy_diffusivity},
              {step.generation, product.geometry.fingerprint(),
               pressure_reference_certificate.pressure_reference,
               product.boundary.revision(),
               corrector == 1U
                   ? BoundaryThermophysicalGhostPhase::corrector_one
                   : BoundaryThermophysicalGhostPhase::corrector_two},
              artifacts.boundary_thermophysics);
        }
      }
    }
    evaluated = product.reductions.consensus(evaluated);
    if (!evaluated)
      return Status{evaluated.code,
                    kProductPressureEnergy + 251U};
  }

  if (evaluated && product.ibm_candidate_velocity_donors.has_value()) {
    std::array<FieldView, 1U> donor_fields{
        pressure_energy_candidate_velocity};
    evaluated = product.ibm_candidate_velocity_donors->exchange(
        kIbmCandidateVelocityDonorStage,
        {donor_fields.data(), donor_fields.size()});
    pressure_energy_candidate_velocity = donor_fields[0U];
  }
  evaluated = product.reductions.consensus(evaluated);
  if (!evaluated)
    return Status{evaluated.code,
                  kProductPressureEnergy + 255U};

  if (alpha == 0.0 && !full_alpha_zero_oracle) {
    // Alpha zero has exactly the live primitive state.  Reuse the
    // certified live gradient directly; boundary/IBM and final-flux
    // replay below remain candidate-local and are not bypassed.
    for (std::int32_t z = 0; z < cells.z; ++z)
      for (std::int32_t y = 0; y < cells.y; ++y)
        for (std::int32_t x = 0; x < cells.x; ++x)
          for (std::uint8_t component = 0U; component < 9U;
               ++component) {
            const double value =
                velocity_gradient.unchecked({x, y, z}, component);
            pressure_energy_candidate_velocity_gradient.unchecked(
                {x, y, z}, component) = value;
            local_alpha_zero_oracle_lineage = detail::product_mix(
                local_alpha_zero_oracle_lineage,
                product_double_bits(value));
          }
  } else {
    {
      const std::array<ConstFieldView, 1U> reads{
          as_const(pressure_energy_candidate_velocity)};
      const std::array<FieldView, 1U> writes{
          pressure_energy_candidate_velocity_gradient};
      local = cartesian_gradient(
          product.equations.kernels(),
          {{reads.data(), reads.size()}, {writes.data(), writes.size()},
           full_box, 0U, 0U, 3U, 0U, nullptr});
    }
    if (local && product.ibm_equations.has_value())
      local = product.ibm_equations->correct_velocity_gradient(
          as_const(pressure_energy_candidate_velocity),
          pressure_energy_candidate_velocity_gradient);
    evaluated = product.reductions.consensus(local);
    if (!evaluated)
      return Status{evaluated.code,
                    kProductPressureEnergy + 208U};
  }
  if (full_alpha_zero_oracle) {
    double local_gradient_error = 0.0;
    for (std::int32_t z = 0; z < cells.z; ++z)
      for (std::int32_t y = 0; y < cells.y; ++y)
        for (std::int32_t x = 0; x < cells.x; ++x)
          for (std::uint8_t component = 0U; component < 9U;
               ++component) {
            const double oracle =
                pressure_energy_candidate_velocity_gradient.unchecked(
                    {x, y, z}, component);
            const double base = velocity_gradient.unchecked(
                {x, y, z}, component);
            const double scale =
                std::max({1.0, std::abs(oracle), std::abs(base)});
            local_gradient_error = std::max(
                local_gradient_error, std::abs(oracle - base) / scale);
            local_alpha_zero_oracle_lineage = detail::product_mix(
                local_alpha_zero_oracle_lineage,
                product_double_bits(oracle));
          }
    double global_gradient_error = 0.0;
    evaluated = product.reductions.checked_max(
        {&local_gradient_error, 1U}, {&global_gradient_error, 1U},
        std::isfinite(local_gradient_error) &&
                local_gradient_error <= alpha_zero_oracle_tolerance
            ? Status{}
            : Status{StatusCode::rejected_step,
                     kProductPressureEnergy});
    if (!evaluated) return evaluated;
    artifacts.alpha_zero_gradient_oracle_error =
        global_gradient_error;
    evaluated = copy_interior(
        as_const(velocity_gradient),
        pressure_energy_candidate_velocity_gradient);
    if (!evaluated) return evaluated;
  }
  if (alpha == 0.0 && !full_alpha_zero_oracle) {
    for (std::int32_t z = 0; z < cells.z; ++z)
      for (std::int32_t y = 0; y < cells.y; ++y)
        for (std::int32_t x = 0; x < cells.x; ++x) {
          const double value =
              effective_viscosity.unchecked({x, y, z}, 0U);
          pressure_energy_candidate_effective_viscosity.unchecked(
              {x, y, z}, 0U) = value;
          local_alpha_zero_oracle_lineage = detail::product_mix(
              local_alpha_zero_oracle_lineage,
              product_double_bits(value));
        }
  } else {
    const TurbulenceCandidateInput turbulence_input{
        as_const(pressure_energy_candidate_density),
        as_const(pressure_energy_candidate_molecular_viscosity),
        as_const(pressure_energy_candidate_velocity_gradient),
        pressure_energy_candidate_velocity_gradient.revision};
    // This certificate only authenticates the independently recomputed
    // oracle output.  Alpha zero subsequently restores the conservative
    // live material bytes, so retaining the certificate in the published
    // artifacts would falsely authenticate an overwritten view.
    TurbulenceCandidateCertificate turbulence_oracle;
    evaluated =
        product.turbulence.evaluate_candidate_effective_viscosity(
            turbulence_input,
            pressure_energy_candidate_effective_viscosity,
            turbulence_oracle);
    evaluated = product.reductions.consensus(evaluated);
    if (!evaluated)
      return Status{evaluated.code,
                    kProductPressureEnergy + 209U};
  }
  if (full_alpha_zero_oracle) {
    double local_effective_error = 0.0;
    for (std::int32_t z = 0; z < cells.z; ++z)
      for (std::int32_t y = 0; y < cells.y; ++y)
        for (std::int32_t x = 0; x < cells.x; ++x) {
          const double oracle =
              pressure_energy_candidate_effective_viscosity.unchecked(
                  {x, y, z}, 0U);
          const double base =
              effective_viscosity.unchecked({x, y, z}, 0U);
          const double scale =
              std::max({1.0, std::abs(oracle), std::abs(base)});
          local_effective_error = std::max(
              local_effective_error, std::abs(oracle - base) / scale);
          local_alpha_zero_oracle_lineage = detail::product_mix(
              local_alpha_zero_oracle_lineage,
              product_double_bits(oracle));
        }
    double global_effective_error = 0.0;
    evaluated = product.reductions.checked_max(
        {&local_effective_error, 1U}, {&global_effective_error, 1U},
        std::isfinite(local_effective_error) &&
                local_effective_error <= alpha_zero_oracle_tolerance
            ? Status{}
            : Status{StatusCode::rejected_step,
                     kProductPressureEnergy});
    if (!evaluated) return evaluated;
    artifacts.alpha_zero_effective_viscosity_oracle_error =
        global_effective_error;
    evaluated = copy_interior(
        as_const(effective_viscosity),
        pressure_energy_candidate_effective_viscosity);
    if (!evaluated) return evaluated;
  }
  if (evaluated)
    evaluated = refresh_effective_thermal_transport(
        product.transport,
        as_const(pressure_energy_candidate_molecular_viscosity),
        as_const(pressure_energy_candidate_effective_viscosity),
        as_const(pressure_energy_candidate_heat_capacity),
        pressure_energy_candidate_thermal_conductivity,
        pressure_energy_candidate_enthalpy_diffusivity);
  if (evaluated && product.esf.enabled())
    evaluated = product.esf.refresh_transport(
        product.transport,
        as_const(pressure_energy_candidate_temperature),
        Span<const ConstFieldView>{
            run.pressure_energy_candidate_species_const.data(),
            run.pressure_energy_candidate_species_const.size()},
        as_const(pressure_energy_candidate_molecular_viscosity),
        as_const(pressure_energy_candidate_effective_viscosity),
        as_const(pressure_energy_candidate_heat_capacity),
        pressure_energy_candidate_thermal_conductivity,
        pressure_energy_candidate_enthalpy_diffusivity);
  evaluated = exchange_effective_thermal_ghosts(
      product.candidate_thermal_halo, state_stage, product.boundary,
      pressure_energy_candidate_thermal_conductivity,
      pressure_energy_candidate_enthalpy_diffusivity,
      pressure_energy_candidate_molecular_viscosity,
      pressure_energy_candidate_effective_viscosity,
      pressure_energy_candidate_velocity_gradient, evaluated,
      product.esf.enabled() || product.transport.has_effective_enthalpy_transport());
  evaluated = product.reductions.consensus(evaluated);
  if (!evaluated)
    return Status{evaluated.code,
                  kProductPressureEnergy + 209U};

  // Publish the completed candidate viscosity to the IBM traction
  // donors only after its current velocity-gradient/turbulence update.
  if (evaluated && product.ibm_candidate_rate_donors.has_value()) {
    std::array<FieldView, 3U> donor_fields{
        pressure_energy_candidate_pressure,
        product.unity_lewis_enthalpy ? pressure_energy_candidate_enthalpy : pressure_energy_candidate_temperature,
        pressure_energy_candidate_effective_viscosity};
    evaluated = product.ibm_candidate_rate_donors->exchange(
        kIbmCandidateEnergyRateDonorStage,
        {donor_fields.data(), donor_fields.size()});
    pressure_energy_candidate_pressure = donor_fields[0U];
    (product.unity_lewis_enthalpy ? pressure_energy_candidate_enthalpy : pressure_energy_candidate_temperature) = donor_fields[1U];
    pressure_energy_candidate_effective_viscosity = donor_fields[2U];
  }
  evaluated = product.reductions.consensus(evaluated);
  if (!evaluated)
    return Status{evaluated.code,
                  kProductPressureEnergy + 255U};
  candidate_timer.phase(4U);
  if (evaluated)
    evaluated = BoundaryThermophysicalFaceClosure::refresh_inlet_material(
        product.boundary, product.thermodynamics, product.transport,
        artifacts.pressure_reference, as_const(pressure_energy_candidate_pressure),
        {{}, {}, {}, {}, {}, pressure_energy_candidate_molecular_viscosity,
         pressure_energy_candidate_thermal_conductivity,
         pressure_energy_candidate_enthalpy_diffusivity},
        pressure_energy_candidate_effective_viscosity);
  evaluated = product.reductions.consensus(evaluated);
  if (!evaluated) return evaluated;
  RevisionToken flux_revision = detail::product_mix(
      direction, product_double_bits(alpha));
  flux_revision = detail::product_mix(flux_revision, ordinal + 1U);
  if (flux_revision == 0U) flux_revision = 1U;
  FaceFluxView candidate_flux;
  evaluated = product.phi_workspace.workspace_view(
      2U, flux_revision, candidate_flux);
  if (!evaluated)
    return Status{evaluated.code,
                  kProductPressureEnergy + 210U};
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  if (alpha == 0.0 && g_candidate_globalization_published.load(
                          std::memory_order_acquire)) {
    double local_difference[6U]{};
    for (std::int32_t z = 0; z < cells.z; ++z)
      for (std::int32_t y = 0; y < cells.y; ++y)
        for (std::int32_t x = 0; x < cells.x; ++x) {
          const Int3 cell{x, y, z};
          for (std::uint8_t component = 0U; component < 3U;
               ++component) {
            const double candidate_value =
                pressure_energy_candidate_velocity.unchecked(
                    cell, component);
            const double base_value =
                trial_velocity.unchecked(cell, component);
            local_difference[0U] = std::max(
                local_difference[0U],
                std::abs(candidate_value - base_value));
            if (product_double_bits(candidate_value) !=
                product_double_bits(base_value))
              local_difference[3U] = 1.0;
          }
          const double candidate_density =
              pressure_energy_candidate_density.unchecked(cell, 0U);
          const double base_density =
              trial_density.unchecked(cell, 0U);
          local_difference[1U] = std::max(
              local_difference[1U],
              std::abs(candidate_density - base_density));
          if (product_double_bits(candidate_density) !=
              product_double_bits(base_density))
            local_difference[4U] = 1.0;
          const double candidate_temperature =
              pressure_energy_candidate_temperature.unchecked(cell,
                                                                0U);
          const double base_temperature =
              trial_temperature.unchecked(cell, 0U);
          local_difference[2U] = std::max(
              local_difference[2U],
              std::abs(candidate_temperature - base_temperature));
          if (product_double_bits(candidate_temperature) !=
              product_double_bits(base_temperature))
            local_difference[5U] = 1.0;
        }
    double global_difference[6U]{};
    const Status diagnostic_status = product.reductions.checked_max(
        {local_difference, 6U}, {global_difference, 6U});
    if (diagnostic_status) {
      detail::PressureEnergyCandidateGlobalizationDiagnostic diagnostic =
          g_candidate_globalization_diagnostic;
      diagnostic.alpha_zero_maximum_velocity_difference =
          global_difference[0U];
      diagnostic.alpha_zero_maximum_density_difference =
          artifacts.alpha_zero_density_oracle_difference;
      diagnostic.alpha_zero_maximum_temperature_difference =
          artifacts.alpha_zero_temperature_oracle_difference;
      diagnostic.alpha_zero_maximum_density_relative_error =
          artifacts.alpha_zero_density_oracle_relative_error;
      diagnostic.alpha_zero_maximum_temperature_relative_error =
          artifacts.alpha_zero_temperature_oracle_relative_error;
      diagnostic.alpha_zero_maximum_density_ulp_difference =
          artifacts.alpha_zero_density_oracle_ulp;
      diagnostic.alpha_zero_maximum_temperature_ulp_difference =
          artifacts.alpha_zero_temperature_oracle_ulp;
      diagnostic.alpha_zero_material_oracle_error =
          artifacts.alpha_zero_material_oracle_error;
      diagnostic.alpha_zero_gradient_oracle_error =
          artifacts.alpha_zero_gradient_oracle_error;
      diagnostic.alpha_zero_energy_residual_oracle_error =
          artifacts.alpha_zero_energy_residual_oracle_error;
      diagnostic.alpha_zero_effective_viscosity_oracle_error =
          artifacts.alpha_zero_effective_viscosity_oracle_error;
      diagnostic.alpha_zero_oracle_numeric_lineage =
          artifacts.alpha_zero_oracle_numeric_lineage;
      diagnostic.alpha_zero_velocity_bitwise_equal =
          global_difference[3U] == 0.0;
      diagnostic.alpha_zero_density_bitwise_equal =
          global_difference[4U] == 0.0;
      diagnostic.alpha_zero_temperature_bitwise_equal =
          global_difference[5U] == 0.0;
      publish_candidate_globalization_diagnostic(diagnostic);
    }
  }
#endif
  // stage_frozen_momentum_flux is the single alpha-zero density
  // authority.  It checks the complete face-neighbour envelope against
  // the density snapshot captured by refresh() and publishes any
  // mismatch collectively before forming a face flux.  Do not repeat
  // the same full-field scan and consensus here.
  evaluated = product.coupler.stage_fixed_momentum_flux(
      bound_state, artifacts.velocity_stage,
      as_const(pressure_energy_candidate_density),
      candidate_flux, artifacts.flux_stage);
  if (!evaluated)
    return Status{evaluated.code,
                  kProductPressureEnergy + 211U};
  artifacts.flux = as_const(candidate_flux);
  if (pressure_reference_kind ==
      PressureReferenceKind::boundary_absolute) {
    RevisionToken final_flux_revision = detail::product_mix(
        flux_revision, UINT64_C(0x66696e616c706879));
    if (final_flux_revision == 0U) final_flux_revision = 1U;
    FaceFluxView candidate_final_flux;
    evaluated = product.phi_workspace.workspace_view(
        3U, final_flux_revision, candidate_final_flux);
    if (!evaluated)
      return Status{evaluated.code,
                    kProductPressureEnergy + 253U};
    ConstFieldView semantic_pressure =
        as_const(pressure_energy_candidate_pressure);
    semantic_pressure.field = product.fields.pressure;
    ConstFieldView semantic_enthalpy =
        as_const(pressure_energy_candidate_enthalpy);
    semantic_enthalpy.field = product.fields.enthalpy;
    const PressureEnergyCandidateBoundaryFinalizeInput finalizer_input{
        bound_state,
        artifacts.pressure_stage,
        artifacts.velocity_stage,
        artifacts.flux_stage,
        pressure_reference_certificate,
        artifacts.pressure_reference,
        as_const(pressure_energy_candidate_pressure),
        as_const(pressure_energy_candidate_enthalpy),
        as_const(pressure_energy_candidate_density),
        as_const(pressure_energy_candidate_temperature),
        as_const(pressure_energy_candidate_velocity),
        {run.pressure_energy_candidate_species_const.data(),
         run.pressure_energy_candidate_species_const.size()},
        artifacts.exact.closure.composition,
        {artifacts.boundary_thermophysics,
         {artifacts.pressure_reference, semantic_pressure,
          semantic_enthalpy,
          {run.pressure_energy_candidate_species_boundary_aliases.data(),
           run.pressure_energy_candidate_species_boundary_aliases.size()},
          as_const(pressure_energy_candidate_density),
          BoundaryThermophysicalClosureKind::physical_inlet_face}},
        &product.candidate_finalizer_state_halo,
        as_const(candidate_flux),
        candidate_final_flux};
    evaluated = product.candidate_boundary_finalizer.finalize(
        finalizer_input, product.reductions,
        artifacts.final_boundary);
    if (!evaluated)
      return Status{evaluated.code,
                    kProductPressureEnergy + 254U};
    artifacts.flux = as_const(candidate_final_flux);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
    // One-shot, rank-local mutation after the independent finalizer has
    // sealed the state/flux pair.  Exact certification must detect this
    // no-revision write collectively and leave the live transaction
    // replayable; production builds contain no mutation seam.
    const std::uint8_t poison_corrector =
        g_candidate_poison_corrector.load(std::memory_order_acquire);
    if ((poison_corrector == 0U || poison_corrector == corrector) &&
        g_candidate_poison_armed.exchange(
            false, std::memory_order_acq_rel)) {
      int local_rank = -1;
      if (MPI_Comm_rank(run.communicator, &local_rank) == MPI_SUCCESS &&
          local_rank == g_candidate_poison_rank.load(
                            std::memory_order_acquire) &&
          static_cast<detail::PressureEnergyCandidatePoisonKind>(
              g_candidate_poison_kind.load(
                  std::memory_order_acquire)) ==
              detail::PressureEnergyCandidatePoisonKind::
                  density_without_revision) {
        double& poisoned = pressure_energy_candidate_density.unchecked(
            {0, 0, 0}, 0U);
        poisoned += 0.125;
      }
    }
#endif
  }
  candidate_timer.phase(5U);
  const PisoFixedMomentumExactCandidateInput exact_input{
      as_const(enthalpy_correction),
      as_const(pressure_energy_candidate_pressure_correction),
      as_const(pressure_energy_delta_temperature),
      {trial_velocity, trial_pressure, trial_enthalpy, trial_density,
       trial_temperature},
      as_const(pressure_energy_candidate_pressure),
      artifacts.exact,
      as_const(pressure_energy_candidate_velocity),
      artifacts.flux,
      artifacts.final_boundary,
      {run.pressure_energy_candidate_species_const.data(),
       run.pressure_energy_candidate_species_const.size()}};
  if (alpha == 0.0) {
    if (exact_baseline != nullptr)
      return Status{StatusCode::invalid_plan,
                    kProductPressureEnergy};
    evaluated = product.coupler.certify_fixed_momentum_exact_baseline(
        bound_state, artifacts.pressure_stage, artifacts.velocity_stage,
        artifacts.flux_stage, exact_input, product.reductions,
        artifacts.exact_certificate);
  } else {
    if (exact_baseline == nullptr || !exact_baseline->valid())
      return Status{StatusCode::invalid_plan,
                    kProductPressureEnergy};
    evaluated = product.coupler.certify_fixed_momentum_exact_candidate(
        bound_state, *exact_baseline, artifacts.pressure_stage,
        artifacts.velocity_stage, artifacts.flux_stage, exact_input,
        product.reductions, artifacts.exact_certificate);
  }
  if (!evaluated)
    return Status{evaluated.code,
                  kProductPressureEnergy + 212U};
  if (!artifacts.exact_certificate.valid() ||
      artifacts.exact_certificate.alpha() != alpha ||
      artifacts.exact_certificate.corrector() != corrector) {
    return Status{StatusCode::invalid_plan,
                  kProductPressureEnergy};
  }
  PressureEnergyGlobalizationSample& certified_sample =
      artifacts.sample;
  certified_sample.target_time =
      artifacts.exact_certificate.target_time();
  certified_sample.correction_direction =
      artifacts.exact_certificate.correction_direction();
  certified_sample.state_provenance =
      artifacts.exact_certificate.candidate_state_provenance();
  certified_sample.mass_flux_provenance =
      artifacts.exact_certificate.candidate_mass_flux_provenance();

  candidate_timer.phase(6U);
  EquationStateView candidate_state = equation_state;
  ConstFieldView candidate_density_semantic =
      semantic_field(as_const(pressure_energy_candidate_density),
                     product.fields.rho);
  candidate_state.density.trial = candidate_density_semantic;
  candidate_state.velocity.trial = semantic_field(
      as_const(pressure_energy_candidate_velocity),
      product.fields.velocity);
  candidate_state.pressure_perturbation.trial = semantic_field(
      as_const(pressure_energy_candidate_pressure),
      product.fields.pressure);
  candidate_state.enthalpy.trial = semantic_field(
      as_const(pressure_energy_candidate_enthalpy),
      product.fields.enthalpy);
  candidate_state.temperature.trial = semantic_field(
      as_const(pressure_energy_candidate_temperature),
      product.fields.temperature);
  // The energy equation now consumes Y through species-carried
  // enthalpy diffusion. Rebind only the semantic equation FieldId,
  // preserving the isolated candidate storage/revision authority just
  // as for rho/U/p/h/T above (halo exchange keeps workspace FieldIds).
  for (std::size_t species = 0U;
       species < run.pressure_energy_candidate_species_history.size(); ++species)
    run.pressure_energy_candidate_species_history[species].trial = semantic_field(
        run.pressure_energy_candidate_species_const[species],
        run.species_history[species].trial.field);
  candidate_state.independent_species = {
      run.pressure_energy_candidate_species_history.data(),
      run.pressure_energy_candidate_species_history.size()};
  candidate_state.pressure_reference = artifacts.pressure_reference;
  EquationMaterialView candidate_material = material;
  candidate_material.molecular_viscosity = semantic_field(
      as_const(pressure_energy_candidate_molecular_viscosity),
      product.fields.molecular_viscosity);
  candidate_material.effective_viscosity = semantic_field(
      as_const(pressure_energy_candidate_effective_viscosity),
      product.fields.effective_viscosity);
  candidate_material.thermal_conductivity = semantic_field(
      as_const(pressure_energy_candidate_thermal_conductivity),
      product.fields.thermal_conductivity);
  candidate_material.heat_capacity = semantic_field(
      as_const(pressure_energy_candidate_heat_capacity),
      product.fields.heat_capacity);
  candidate_material.enthalpy_diffusivity = semantic_field(
      as_const(pressure_energy_candidate_enthalpy_diffusivity),
      product.fields.enthalpy_diffusivity);
  candidate_material.pressure_compressibility = semantic_field(
      as_const(pressure_energy_candidate_compressibility),
      product.fields.compressibility);
  ConstFieldView candidate_gradient = semantic_field(
      as_const(pressure_energy_candidate_velocity_gradient),
      product.fields.velocity_gradient);
  EquationAssemblyContext candidate_assembly = assembly;
  candidate_assembly.scope = EquationAssemblyScope::target_coupled;
  candidate_assembly.face_flux = artifacts.flux.revision;
  candidate_assembly.face_flux_authority = 0U;
  candidate_assembly.face_flux_storage = 0U;
  candidate_assembly.face_flux_revision_domain = 0U;
  candidate_assembly.mass_flux = artifacts.flux;
  candidate_assembly.provisional_mass_flux = false;
  candidate_assembly.immersed_interface =
      product.ibm_equations.has_value() ? &*product.ibm_equations
                                        : nullptr;
  candidate_assembly.wall_treatment = product.ibm_equations ? &product.turbulence : nullptr;
  select_enthalpy_sources(candidate_assembly);
  const auto assemble_candidate_energy = [&]() noexcept {
    const TargetCoupledEnthalpyResidualWorkspace residual_workspace{
        pressure_energy_e_h, pressure_energy_r_c,
        pressure_energy_e_p};
    Status assembled = assemble_target_coupled_enthalpy_residual(
        product.equations.enthalpy(), candidate_state, candidate_material,
        candidate_gradient, candidate_assembly, pressure_energy_r_e,
        residual_workspace, artifacts.energy, enthalpy_contributions);
    if (assembled && product.ibm_equations.has_value()) {
      zero_field(pressure_energy_e_p);
      if (!product.equations.enthalpy().conservative_total_energy())
        assembled = product.ibm_equations->correct_pressure_work(
            as_const(pressure_energy_candidate_pressure),
            as_const(pressure_energy_candidate_velocity),
            pressure_energy_e_p);
      for (std::int32_t z = 0; z < cells.z && assembled; ++z)
        for (std::int32_t y = 0; y < cells.y && assembled; ++y)
          for (std::int32_t x = 0; x < cells.x; ++x) {
            const Int3 cell{x, y, z};
            pressure_energy_r_e.unchecked(cell, 0U) -=
                detail::cell_volume(product.equations.kernels(), cell) *
                pressure_energy_e_p.unchecked(cell, 0U);
          }
      if (assembled) {
        zero_field(pressure_energy_e_p);
        assembled = product.ibm_equations->correct_zero_normal_diffusion(
            product.unity_lewis_enthalpy
                ? as_const(pressure_energy_candidate_enthalpy)
                : as_const(pressure_energy_candidate_temperature),
            product.unity_lewis_enthalpy
                ? as_const(pressure_energy_candidate_enthalpy_diffusivity)
                : as_const(
                      pressure_energy_candidate_thermal_conductivity),
            pressure_energy_e_p);
      }
      for (std::int32_t z = 0; z < cells.z && assembled; ++z)
        for (std::int32_t y = 0; y < cells.y && assembled; ++y)
          for (std::int32_t x = 0; x < cells.x; ++x) {
            const Int3 cell{x, y, z};
            pressure_energy_r_e.unchecked(cell, 0U) -=
                detail::cell_volume(product.equations.kernels(), cell) *
                pressure_energy_e_p.unchecked(cell, 0U);
          }
    }
    if (assembled && product.topology.has_value()) {
      const Span<const std::uint8_t> active =
          product.topology->region();
      std::size_t active_offset = 0U;
      for (std::int32_t z = 0; z < cells.z; ++z)
        for (std::int32_t y = 0; y < cells.y; ++y)
          for (std::int32_t x = 0; x < cells.x;
               ++x, ++active_offset)
            if (active.data[active_offset] == 0U)
              pressure_energy_r_e.unchecked({x, y, z}, 0U) = 0.0;
    }
    return assembled;
  };
  local = assemble_candidate_energy();
  local = product.reductions.consensus(local);
  if (!local) return local;
  if (alpha == 0.0) {
    const std::size_t expected_energy_values =
        static_cast<std::size_t>(cells.x) *
        static_cast<std::size_t>(cells.y) *
        static_cast<std::size_t>(cells.z);
    double local_energy_error = 0.0;
    bool local_energy_bitwise_equal = true;
    std::size_t energy_offset = 0U;
    if (run.pressure_energy_baseline_energy_residual.size() !=
        expected_energy_values)
      local = {StatusCode::invalid_plan, kProductBinding};
    // Open-boundary alpha zero is defined by the independent finalizer:
    // the same-layer EOS-closed state plus its final physical boundary
    // flux.  The pre-finalizer residual was assembled with provisional
    // mechanical flux and is not that physical baseline.  Preserve the
    // first full assembly.  An armed diagnostic repeats the complete
    // energy path and demands deterministic equality; production uses
    // the first physical assembly as both baseline and oracle.
    if (local && pressure_reference_kind ==
                     PressureReferenceKind::boundary_absolute) {
      for (std::int32_t z = 0; z < cells.z; ++z)
        for (std::int32_t y = 0; y < cells.y; ++y)
          for (std::int32_t x = 0; x < cells.x;
               ++x, ++energy_offset)
            run.pressure_energy_baseline_energy_residual[energy_offset] =
                pressure_energy_r_e.unchecked({x, y, z}, 0U);
      if (full_alpha_zero_oracle) {
        local = assemble_candidate_energy();
        local = product.reductions.consensus(local);
        if (!local) return local;
      }
      energy_offset = 0U;
    }
    for (std::int32_t z = 0; z < cells.z && local; ++z)
      for (std::int32_t y = 0; y < cells.y && local; ++y)
        for (std::int32_t x = 0; x < cells.x;
             ++x, ++energy_offset) {
          const double assembled_residual =
              pressure_energy_r_e.unchecked({x, y, z}, 0U);
          const double oracle =
              !full_alpha_zero_oracle &&
                      pressure_reference_kind ==
                          PressureReferenceKind::boundary_absolute
                  ? run.pressure_energy_baseline_energy_residual[energy_offset]
                  : assembled_residual;
          if (full_alpha_zero_oracle) {
            const double base =
                run.pressure_energy_baseline_energy_residual[energy_offset];
            local_energy_bitwise_equal &=
                product_double_bits(oracle) ==
                product_double_bits(base);
            const Int3 cell{x, y, z};
            const double volume =
                detail::cell_volume(product.equations.kernels(), cell);
            double temporal_operand_scale = 0.0;
            if (!pressure_energy_temporal_scale(
                    artifacts.pressure_reference,
                    as_const(pressure_energy_candidate_density),
                    as_const(pressure_energy_candidate_enthalpy),
                    as_const(pressure_energy_candidate_pressure), cell,
                    volume, temporal_operand_scale)) {
              local = {StatusCode::numerical_failure,
                       kProductPressureEnergy};
              break;
            }
            // The residual may be a near-zero cancellation of large
            // temporal and pressure operands.  Scale its replay error by
            // those operands, not by the cancelled residual itself.
            const double scale = std::max(
                {1.0, std::abs(oracle), std::abs(base),
                 temporal_operand_scale});
            local_energy_error = std::max(
                local_energy_error, std::abs(oracle - base) / scale);
          }
          local_alpha_zero_oracle_lineage = detail::product_mix(
              local_alpha_zero_oracle_lineage,
              product_double_bits(oracle));
        }
    if (full_alpha_zero_oracle) {
      double global_energy_error = 0.0;
      const bool gauge_representation_shifted =
          pressure_reference_kind == PressureReferenceKind::closed_mass &&
          artifacts.exact.closed_gauge.shift != 0.0;
      // A closed-mass gauge shift preserves absolute pressure but can
      // change the rounded pressure-work cancellation when p_ref + pi
      // is reconstructed on a different rank decomposition.  The
      // pressure oracle below independently certifies that gauge
      // equivalence.  Keep the stronger byte oracle for an unshifted
      // representation; for a shifted gauge require the recorded
      // residual difference to remain inside an independent
      // machine-roundoff bound.  The physical EOS tolerance is much
      // too wide to certify replay equivalence.
      const bool local_energy_oracle_equivalent =
          detail::alpha_zero_energy_replay_equivalent(
              local_energy_bitwise_equal,
              gauge_representation_shifted, local_energy_error);
      evaluated = product.reductions.checked_max(
          {&local_energy_error, 1U}, {&global_energy_error, 1U},
          local && local_energy_oracle_equivalent &&
                  std::isfinite(local_energy_error) &&
                  local_energy_error <=
                      detail::kAlphaZeroEnergyReplayRoundoffTolerance
              ? Status{}
              : Status{StatusCode::rejected_step,
                       kProductPressureEnergy});
      if (!evaluated) return evaluated;
      artifacts.alpha_zero_energy_residual_oracle_error =
          global_energy_error;
    }
  }
  evaluated = product.reductions.consensus(local);
  if (!evaluated) return evaluated;

  double local_metrics[2U]{};
  std::size_t offset = 0U;
  for (std::int32_t z = 0; z < cells.z && local; ++z) {
    for (std::int32_t y = 0; y < cells.y && local; ++y) {
      for (std::int32_t x = 0; x < cells.x; ++x, ++offset) {
        if (!pressure_energy_active(offset)) continue;
        const Int3 cell{x, y, z};
        const double rho =
            pressure_energy_candidate_density.unchecked(cell, 0U);
        const double rho_n =
            rho_history.accepted.unchecked(cell, 0U);
        const double rho_nm1 =
            run.effective_bdf.order == 2U
                ? rho_history.previous.unchecked(cell, 0U)
                : 0.0;
        const double volume =
            detail::cell_volume(product.equations.kernels(), cell);
        double eos_residual = 0.0;
        double continuity_residual = 0.0;
        double mass = 0.0;
        double volume_sum = 0.0;
        double absolute_pi = 0.0;
        double compressibility_moment = 0.0;
        double compressibility_weight = 0.0;
        const int terminal = hf_reference_common_terminal_cell_v2(
            rho, rho, rho_n, rho_nm1, volume, run.effective_bdf.a0,
            run.effective_bdf.a1, run.effective_bdf.a2,
            artifacts.flux.x.unchecked(cell),
            artifacts.flux.x.unchecked({x + 1, y, z}),
            artifacts.flux.y.unchecked(cell),
            artifacts.flux.y.unchecked({x, y + 1, z}),
            artifacts.flux.z.unchecked(cell),
            artifacts.flux.z.unchecked({x, y, z + 1}),
            coupled_mass_source.identity
                ? coupled_mass_source.rate.unchecked(cell, 0)
                : 0.,
            pressure_energy_candidate_pressure.unchecked(cell, 0U),
            pressure_reference_kind == PressureReferenceKind::closed_mass
                ? 1
                : 0,
            pressure_energy_candidate_compressibility.unchecked(cell, 0U),
            &eos_residual, &continuity_residual, &mass, &volume_sum,
            &absolute_pi, &compressibility_moment,
            &compressibility_weight);
        const double h =
            pressure_energy_candidate_enthalpy.unchecked(cell, 0U);
        const double temperature =
            pressure_energy_candidate_temperature.unchecked(cell, 0U);
        const double cp =
            pressure_energy_candidate_heat_capacity.unchecked(cell,
                                                                0U);
        const double p_abs =
            artifacts.pressure_reference +
            pressure_energy_candidate_pressure.unchecked(cell, 0U);
        double energy_scale = 0.0;
        const bool energy_scale_valid =
            pressure_energy_temporal_scale(
                artifacts.pressure_reference,
                as_const(pressure_energy_candidate_density),
                as_const(pressure_energy_candidate_enthalpy),
                as_const(pressure_energy_candidate_pressure), cell,
                volume, energy_scale);
        const double energy_metric =
            std::abs(pressure_energy_r_e.unchecked(cell, 0U)) /
            energy_scale;
        if (terminal != 0 || !std::isfinite(continuity_residual) ||
            !std::isfinite(h) || !std::isfinite(temperature) ||
            !(temperature > 0.0) || !std::isfinite(cp) ||
            !(cp > 0.0) || !std::isfinite(p_abs) ||
            !(p_abs > 0.0) || !energy_scale_valid ||
            !std::isfinite(energy_metric)) {
          local = {StatusCode::rejected_step,
                   kProductPressureEnergy};
          break;
        }
        local_metrics[0U] =
            std::max(local_metrics[0U], continuity_residual);
        local_metrics[1U] =
            std::max(local_metrics[1U], energy_metric);
      }
    }
  }
  double global_metrics[2U]{};
  evaluated = product.reductions.checked_max(
      {local_metrics, 2U}, {global_metrics, 2U}, local);
  if (!evaluated) return evaluated;

  PressureEnergyGlobalizationSample& sample = artifacts.sample;
  sample.global_normalized_continuity = global_metrics[0U];
  sample.global_normalized_energy = global_metrics[1U];
  sample.thermodynamically_admissible = true;
  sample.state_and_flux_finite = true;

  candidate_timer.phase(7U);
  bool alpha_zero_pressure_equivalent = true;
  bool alpha_zero_gauge_certified = true;
  if (alpha == 0.0) {
    double local_pressure_error[2U]{};
    Status local_pressure_status;
    if (pressure_reference_kind == PressureReferenceKind::closed_mass) {
      alpha_zero_gauge_certified =
          artifacts.exact.closed_gauge.valid() &&
          artifacts.exact.closed_gauge.predecessor_pressure_reference ==
              pressure_reference_certificate.pressure_reference &&
          product_double_bits(artifacts.pressure_reference) ==
              product_double_bits(
                  artifacts.exact.closed_gauge.next_pressure_reference);
    }
    for (std::int32_t z = 0; z < cells.z && local_pressure_status; ++z) {
      for (std::int32_t y = 0; y < cells.y && local_pressure_status; ++y) {
        for (std::int32_t x = 0; x < cells.x; ++x) {
          const Int3 cell{x, y, z};
          const double candidate_pi =
              pressure_energy_candidate_pressure.unchecked(cell, 0U);
          const double base_pi = trial_pressure.unchecked(cell, 0U);
          if (pressure_reference_kind !=
              PressureReferenceKind::closed_mass) {
            if (product_double_bits(candidate_pi) !=
                product_double_bits(base_pi)) {
              local_pressure_status = {
                  StatusCode::invalid_plan, kProductPressureEnergy};
              break;
            }
            continue;
          }
          const double candidate_absolute =
              artifacts.pressure_reference + candidate_pi;
          const double base_absolute =
              attempt_pressure_reference + base_pi;
          const double difference =
              std::abs(candidate_absolute - base_absolute);
          const double scale = std::max(
              {1.0, std::abs(candidate_absolute),
               std::abs(base_absolute)});
          const double relative = difference / scale;
          if (!std::isfinite(difference) || !std::isfinite(relative) ||
              relative > alpha_zero_oracle_tolerance) {
            local_pressure_status = {
                StatusCode::invalid_plan, kProductPressureEnergy};
            break;
          }
          if (full_alpha_zero_oracle) {
            local_pressure_error[0U] =
                std::max(local_pressure_error[0U], difference);
            local_pressure_error[1U] =
                std::max(local_pressure_error[1U], relative);
          }
          local_alpha_zero_oracle_lineage = detail::product_mix(
              local_alpha_zero_oracle_lineage,
              product_double_bits(candidate_absolute));
          local_alpha_zero_oracle_lineage = detail::product_mix(
              local_alpha_zero_oracle_lineage,
              product_double_bits(base_absolute));
        }
      }
    }
    if (full_alpha_zero_oracle) {
      double global_pressure_error[2U]{};
      evaluated = product.reductions.checked_max(
          {local_pressure_error, 2U}, {global_pressure_error, 2U},
          local_pressure_status && alpha_zero_gauge_certified
              ? Status{}
              : Status{StatusCode::invalid_plan,
                       kProductPressureEnergy});
      if (!evaluated) return evaluated;
      artifacts.alpha_zero_pressure_oracle_difference =
          global_pressure_error[0U];
      artifacts.alpha_zero_pressure_oracle_relative_error =
          global_pressure_error[1U];
    } else {
      evaluated = product.reductions.consensus(
          local_pressure_status && alpha_zero_gauge_certified
              ? Status{}
              : Status{StatusCode::invalid_plan,
                       kProductPressureEnergy});
      if (!evaluated) return evaluated;
    }
    std::uint64_t lineage_xor = 0U;
    std::uint64_t lineage_sum = 0U;
    int communicator_size = 0;
    const int xor_result = MPI_Allreduce(
        &local_alpha_zero_oracle_lineage, &lineage_xor, 1,
        MPI_UINT64_T, MPI_BXOR, run.communicator);
    const int sum_result = MPI_Allreduce(
        &local_alpha_zero_oracle_lineage, &lineage_sum, 1,
        MPI_UINT64_T, MPI_SUM, run.communicator);
    const int size_result =
        MPI_Comm_size(run.communicator, &communicator_size);
    Status oracle_collective_status =
        xor_result == MPI_SUCCESS && sum_result == MPI_SUCCESS &&
                size_result == MPI_SUCCESS && communicator_size > 0
            ? Status{}
            : Status{StatusCode::mpi_failure, kProductCollective};
    oracle_collective_status =
        product.reductions.consensus(oracle_collective_status);
    if (!oracle_collective_status) return oracle_collective_status;
    std::uint64_t oracle_lineage = detail::product_mix(
        UINT64_C(0x61306f72636c676c), lineage_xor);
    oracle_lineage = detail::product_mix(oracle_lineage, lineage_sum);
    oracle_lineage = detail::product_mix(
        oracle_lineage, static_cast<std::uint64_t>(communicator_size));
    oracle_lineage = detail::product_mix(
        oracle_lineage,
        product_double_bits(
            pressure_reference_kind == PressureReferenceKind::closed_mass
                ? artifacts.exact.closed_gauge.post_shift_gauge_residual
                : 0.0));
    artifacts.alpha_zero_oracle_numeric_lineage =
        oracle_lineage == 0U ? PlanFingerprint{1U} : oracle_lineage;
    alpha_zero_pressure_equivalent = true;
  }

  bool alpha_zero_state_bits_match = alpha_zero_pressure_equivalent;
  bool alpha_zero_flux_bits_match = true;
  const auto has_cell_shape = [&](ConstFieldView field) noexcept {
    return field.interior.x == cells.x &&
           field.interior.y == cells.y &&
           field.interior.z == cells.z && field.components != 0U;
  };
  const auto mix_candidate_field_numeric =
      [&](std::uint64_t hash, ConstFieldView candidate,
          ConstFieldView live,
          const ConstFieldView* second_live = nullptr) noexcept {
        if (alpha != 0.0) return mix_field_numeric(hash, candidate);
        hash = detail::product_mix(hash, candidate.components);
        const bool candidate_shape = has_cell_shape(candidate);
        const bool live_shape =
            has_cell_shape(live) &&
            candidate.components == live.components;
        const bool second_shape =
            second_live == nullptr ||
            (has_cell_shape(*second_live) &&
             candidate.components == second_live->components);
        const bool comparable =
            candidate_shape && live_shape && second_shape;
        if (!comparable) alpha_zero_state_bits_match = false;
        if (!candidate_shape) return hash;
        for (std::uint8_t component = 0U;
             component < candidate.components; ++component)
          for (std::int32_t z = 0; z < cells.z; ++z)
            for (std::int32_t y = 0; y < cells.y; ++y)
              for (std::int32_t x = 0; x < cells.x; ++x) {
                const Int3 cell{x, y, z};
                const std::uint64_t candidate_bits =
                    product_double_bits(
                        candidate.unchecked(cell, component));
                hash = detail::product_mix(hash, candidate_bits);
                if (comparable &&
                    (candidate_bits !=
                         product_double_bits(
                             live.unchecked(cell, component)) ||
                     (second_live != nullptr &&
                      candidate_bits !=
                          product_double_bits(second_live->unchecked(
                              cell, component)))))
                  alpha_zero_state_bits_match = false;
              }
        return hash;
      };
  const auto mix_candidate_flux_numeric =
      [&](std::uint64_t hash, ConstFaceFluxView candidate,
          ConstFaceFluxView live) noexcept {
        if (alpha != 0.0) return mix_flux_numeric(hash, candidate);
        const std::array<ConstFaceFieldView, 3U> candidate_faces{
            candidate.x, candidate.y, candidate.z};
        const std::array<ConstFaceFieldView, 3U> live_faces{
            live.x, live.y, live.z};
        const std::array<Int3, 3U> expected_extents{{
            {cells.x + 1, cells.y, cells.z},
            {cells.x, cells.y + 1, cells.z},
            {cells.x, cells.y, cells.z + 1},
        }};
        for (std::size_t axis = 0U; axis < candidate_faces.size();
             ++axis) {
          const ConstFaceFieldView candidate_face =
              candidate_faces[axis];
          const ConstFaceFieldView live_face = live_faces[axis];
          const Int3 expected = expected_extents[axis];
          const bool candidate_shape =
              candidate_face.extents.x == expected.x &&
              candidate_face.extents.y == expected.y &&
              candidate_face.extents.z == expected.z;
          const bool comparable =
              candidate_shape && live_face.extents.x == expected.x &&
              live_face.extents.y == expected.y &&
              live_face.extents.z == expected.z;
          if (!comparable) alpha_zero_flux_bits_match = false;
          if (!candidate_shape) continue;
          for (std::int32_t z = 0; z < candidate_face.extents.z; ++z)
            for (std::int32_t y = 0; y < candidate_face.extents.y; ++y)
              for (std::int32_t x = 0; x < candidate_face.extents.x;
                   ++x) {
                const Int3 face{x, y, z};
                const std::uint64_t candidate_bits = product_double_bits(
                    candidate_face.unchecked(face));
                hash = detail::product_mix(hash, candidate_bits);
                if (comparable &&
                    candidate_bits != product_double_bits(
                                          live_face.unchecked(face)))
                  alpha_zero_flux_bits_match = false;
              }
        }
        return hash;
      };

  std::uint64_t residual = detail::product_mix(
      artifacts.exact_certificate.canonical_lineage(),
      UINT64_C(0x726573696475616c));
  residual = detail::product_mix(
      residual, product.turbulence.fingerprint());
  residual = detail::product_mix(
      residual, product.equations.semantic_fingerprint());
  residual = detail::product_mix(
      residual, product_double_bits(artifacts.pressure_reference));
  if (pressure_reference_kind == PressureReferenceKind::closed_mass) {
    residual = detail::product_mix(
        residual,
        product_double_bits(artifacts.exact.closed_gauge.shift));
    residual = detail::product_mix(
        residual,
        product_double_bits(artifacts.exact.closed_gauge.global_moment));
    residual = detail::product_mix(
        residual,
        product_double_bits(artifacts.exact.closed_gauge.global_weight));
  }
  residual = mix_field_numeric(
      residual, as_const(pressure_energy_candidate_pressure));
  residual = mix_candidate_field_numeric(
      residual, as_const(pressure_energy_candidate_enthalpy),
      as_const(trial_enthalpy));
  const ConstFieldView eos_density_baseline = as_const(eos_density);
  residual = mix_candidate_field_numeric(
      residual, as_const(pressure_energy_candidate_density),
      as_const(trial_density), &eos_density_baseline);
  residual = mix_candidate_field_numeric(
      residual, as_const(pressure_energy_candidate_temperature),
      as_const(trial_temperature));
  residual = mix_candidate_field_numeric(
      residual, as_const(pressure_energy_candidate_velocity),
      as_const(trial_velocity));
  residual = mix_candidate_field_numeric(
      residual,
      as_const(pressure_energy_candidate_molecular_viscosity),
      as_const(molecular_viscosity));
  residual = mix_candidate_field_numeric(
      residual,
      as_const(pressure_energy_candidate_effective_viscosity),
      as_const(effective_viscosity));
  residual = mix_candidate_field_numeric(
      residual,
      as_const(pressure_energy_candidate_velocity_gradient),
      as_const(velocity_gradient));
  residual = mix_candidate_field_numeric(
      residual, as_const(pressure_energy_candidate_compressibility),
      as_const(compressibility));
  residual = mix_candidate_field_numeric(
      residual,
      as_const(pressure_energy_candidate_enthalpy_compressibility),
      as_const(enthalpy_compressibility));
  residual = mix_candidate_field_numeric(
      residual,
      as_const(pressure_energy_candidate_thermal_conductivity),
      as_const(conductivity));
  residual = mix_candidate_field_numeric(
      residual, as_const(pressure_energy_candidate_heat_capacity),
      as_const(heat_capacity));
  residual = mix_candidate_field_numeric(
      residual,
      as_const(pressure_energy_candidate_enthalpy_diffusivity),
      as_const(enthalpy_diffusivity));
  residual = mix_field_numeric(residual, as_const(pressure_energy_r_e));
  residual = mix_candidate_flux_numeric(residual, artifacts.flux,
                                        baseline_flux);
  residual = detail::product_mix(
      residual, product_double_bits(global_metrics[0U]));
  residual = detail::product_mix(
      residual, product_double_bits(global_metrics[1U]));
  if (alpha == 0.0) {
    residual = detail::product_mix(
        residual,
        product_double_bits(
            artifacts.alpha_zero_pressure_oracle_difference));
    residual = detail::product_mix(
        residual,
        product_double_bits(
            artifacts.alpha_zero_pressure_oracle_relative_error));
    residual = detail::product_mix(
        residual,
        product_double_bits(
            artifacts.alpha_zero_density_oracle_difference));
    residual = detail::product_mix(
        residual,
        product_double_bits(
            artifacts.alpha_zero_density_oracle_relative_error));
    residual = detail::product_mix(
        residual, artifacts.alpha_zero_density_oracle_ulp);
    residual = detail::product_mix(
        residual,
        product_double_bits(
            artifacts.alpha_zero_temperature_oracle_difference));
    residual = detail::product_mix(
        residual,
        product_double_bits(
            artifacts.alpha_zero_temperature_oracle_relative_error));
    residual = detail::product_mix(
        residual, artifacts.alpha_zero_temperature_oracle_ulp);
    residual = detail::product_mix(
        residual,
        product_double_bits(artifacts.alpha_zero_material_oracle_error));
    residual = detail::product_mix(
        residual,
        product_double_bits(artifacts.alpha_zero_gradient_oracle_error));
    residual = detail::product_mix(
        residual,
        product_double_bits(
            artifacts.alpha_zero_energy_residual_oracle_error));
    residual = detail::product_mix(
        residual,
        product_double_bits(
            artifacts.alpha_zero_effective_viscosity_oracle_error));
    residual = detail::product_mix(
        residual, artifacts.alpha_zero_oracle_numeric_lineage);
  }
  artifacts.residual_replay_provenance =
      residual == 0U ? PlanFingerprint{1U} : residual;

  if (alpha == 0.0) {
    const double local_alpha_zero_mismatch =
        alpha_zero_state_bits_match && alpha_zero_gauge_certified &&
                alpha_zero_flux_bits_match
            ? 0.0
            : 1.0;
    double global_alpha_zero_mismatch = 1.0;
    evaluated = product.reductions.checked_max(
        {&local_alpha_zero_mismatch, 1U},
        {&global_alpha_zero_mismatch, 1U});
    if (!evaluated) return evaluated;
    artifacts.alpha_zero_byte_equivalent =
        global_alpha_zero_mismatch == 0.0;
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
    if (g_candidate_globalization_published.load(
            std::memory_order_acquire)) {
      detail::PressureEnergyCandidateGlobalizationDiagnostic diagnostic =
          g_candidate_globalization_diagnostic;
      diagnostic.alpha_zero_maximum_pressure_difference =
          artifacts.alpha_zero_pressure_oracle_difference;
      diagnostic.alpha_zero_maximum_pressure_relative_error =
          artifacts.alpha_zero_pressure_oracle_relative_error;
      diagnostic.alpha_zero_maximum_density_difference =
          artifacts.alpha_zero_density_oracle_difference;
      diagnostic.alpha_zero_maximum_density_relative_error =
          artifacts.alpha_zero_density_oracle_relative_error;
      diagnostic.alpha_zero_maximum_density_ulp_difference =
          artifacts.alpha_zero_density_oracle_ulp;
      diagnostic.alpha_zero_maximum_temperature_difference =
          artifacts.alpha_zero_temperature_oracle_difference;
      diagnostic.alpha_zero_maximum_temperature_relative_error =
          artifacts.alpha_zero_temperature_oracle_relative_error;
      diagnostic.alpha_zero_maximum_temperature_ulp_difference =
          artifacts.alpha_zero_temperature_oracle_ulp;
      diagnostic.alpha_zero_material_oracle_error =
          artifacts.alpha_zero_material_oracle_error;
      diagnostic.alpha_zero_gradient_oracle_error =
          artifacts.alpha_zero_gradient_oracle_error;
      diagnostic.alpha_zero_energy_residual_oracle_error =
          artifacts.alpha_zero_energy_residual_oracle_error;
      diagnostic.alpha_zero_effective_viscosity_oracle_error =
          artifacts.alpha_zero_effective_viscosity_oracle_error;
      diagnostic.alpha_zero_oracle_numeric_lineage =
          artifacts.alpha_zero_oracle_numeric_lineage;
      publish_candidate_globalization_diagnostic(diagnostic);
    }
#endif
  }
  return evaluated;
}

}  // namespace hundun
