// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow_trial_detail.hpp"

namespace hundun {

using plan_detail::diagnostic_global_cell;
using plan_detail::product_double_bits;

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
using plan_detail::consume_candidate_globalization_arm;
using plan_detail::g_candidate_globalization_diagnostic;
using plan_detail::g_candidate_globalization_published;
using plan_detail::publish_candidate_globalization_diagnostic;
#endif

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
void ProductDriver::Impl::Trial::observe_pressure_energy_candidate_globalization(std::uint8_t corrector) noexcept {
  if (!consume_candidate_globalization_arm()) return;

  constexpr std::size_t samples =
      detail::kPressureEnergyCandidateGlobalizationSampleCapacity;
  constexpr std::uint64_t absent_cell =
      std::numeric_limits<std::uint64_t>::max();
  constexpr std::uint32_t absent_reason =
      std::numeric_limits<std::uint32_t>::max();
  const double infinity = std::numeric_limits<double>::infinity();
  detail::PressureEnergyCandidateGlobalizationDiagnostic diagnostic;
  diagnostic.attempted_step =
      step.accepted_step == std::numeric_limits<std::uint64_t>::max()
          ? step.accepted_step
          : step.accepted_step + 1U;
  diagnostic.generation = step.generation;
  diagnostic.attempt = step.attempt;
  diagnostic.corrector = corrector;
  diagnostic.sample_count = static_cast<std::uint8_t>(samples);

  std::array<std::uint64_t, samples> local_first_cell{};
  std::array<std::uint64_t, samples> global_first_cell{};
  std::array<std::uint32_t, samples> local_first_reason{};
  std::array<std::uint32_t, samples> global_first_reason{};
  std::array<double, samples> local_minimum_pressure{};
  std::array<double, samples> global_minimum_pressure{};
  std::array<double, samples> local_minimum_temperature{};
  std::array<double, samples> global_minimum_temperature{};
  std::array<double, samples> local_minimum_density{};
  std::array<double, samples> global_minimum_density{};
  local_first_cell.fill(absent_cell);
  local_first_reason.fill(absent_reason);
  local_minimum_pressure.fill(infinity);
  local_minimum_temperature.fill(infinity);
  local_minimum_density.fill(infinity);

  const auto record_failure =
      [&](std::size_t sample, Int3 cell,
          detail::PressureEnergyCandidateFailureReason reason) {
        const Int3 global{product.patch.begin.x + cell.x,
                          product.patch.begin.y + cell.y,
                          product.patch.begin.z + cell.z};
        const std::uint64_t gid = diagnostic_global_cell(
            global, product.geometry.global_cells());
        if (gid < local_first_cell[sample]) {
          local_first_cell[sample] = gid;
          local_first_reason[sample] =
              static_cast<std::uint32_t>(reason);
        }
      };

  double local_maximum_correction[2U]{0.0, 0.0};
  for (std::int32_t z = 0; z < cells.z; ++z) {
    for (std::int32_t y = 0; y < cells.y; ++y) {
      for (std::int32_t x = 0; x < cells.x; ++x) {
        const Int3 cell{x, y, z};
        const double delta_pressure =
            pressure_correction.unchecked(cell, 0U);
        const double delta_enthalpy =
            enthalpy_correction.unchecked(cell, 0U);
        if (std::isfinite(delta_pressure))
          local_maximum_correction[0U] =
              std::max(local_maximum_correction[0U],
                       std::abs(delta_pressure));
        else
          local_maximum_correction[0U] = infinity;
        if (std::isfinite(delta_enthalpy))
          local_maximum_correction[1U] =
              std::max(local_maximum_correction[1U],
                       std::abs(delta_enthalpy));
        else
          local_maximum_correction[1U] = infinity;
      }
    }
  }

  // The fixed certificate covers alpha = 1, 1/2, ..., 2^-24.  This is
  // small enough to distinguish a globalization opportunity from an
  // inadmissible base state without silently treating alpha=0 as a
  // candidate correction.
  for (std::size_t sample = 0U; sample < samples; ++sample) {
    const double alpha = std::ldexp(1.0, -static_cast<int>(sample));
    diagnostic.samples[sample].alpha = alpha;
    std::size_t offset = 0U;
    for (std::int32_t z = 0; z < cells.z; ++z) {
      for (std::int32_t y = 0; y < cells.y; ++y) {
        for (std::int32_t x = 0; x < cells.x; ++x, ++offset) {
          const Int3 cell{x, y, z};
          const double delta_pressure =
              pressure_correction.unchecked(cell, 0U);
          const double delta_enthalpy =
              enthalpy_correction.unchecked(cell, 0U);
          const double candidate_pressure =
              trial_pressure.unchecked(cell, 0U) +
              alpha * delta_pressure;
          const double candidate_enthalpy =
              trial_enthalpy.unchecked(cell, 0U) +
              alpha * delta_enthalpy;
          const double absolute_pressure =
              attempt_pressure_reference + candidate_pressure;
          if (std::isfinite(absolute_pressure))
            local_minimum_pressure[sample] =
                std::min(local_minimum_pressure[sample],
                         absolute_pressure);

          using Failure =
              detail::PressureEnergyCandidateFailureReason;
          if (!std::isfinite(candidate_pressure)) {
            record_failure(sample, cell, Failure::nonfinite_pressure);
            continue;
          }
          if (!std::isfinite(candidate_enthalpy)) {
            record_failure(sample, cell, Failure::nonfinite_enthalpy);
            continue;
          }
          if (!(absolute_pressure > 0.0)) {
            record_failure(sample, cell,
                           Failure::nonpositive_absolute_pressure);
            continue;
          }
          if (!pressure_energy_active(offset)) {
            if (delta_pressure != 0.0 || delta_enthalpy != 0.0) {
              record_failure(sample, cell,
                             Failure::inactive_nonzero_correction);
            } else if (!std::isfinite(
                           trial_density.unchecked(cell, 0U)) ||
                       !(trial_density.unchecked(cell, 0U) > 0.0)) {
              record_failure(sample, cell, Failure::inactive_density);
            } else if (!std::isfinite(
                           trial_temperature.unchecked(cell, 0U)) ||
                       !(trial_temperature.unchecked(cell, 0U) > 0.0)) {
              record_failure(sample, cell,
                             Failure::inactive_temperature);
            } else {
              local_minimum_density[sample] =
                  std::min(local_minimum_density[sample],
                           trial_density.unchecked(cell, 0U));
              local_minimum_temperature[sample] =
                  std::min(local_minimum_temperature[sample],
                           trial_temperature.unchecked(cell, 0U));
            }
            continue;
          }
          for (std::size_t species = 0U;
               species < run.species_trial.size(); ++species)
            run.species_values[species] =
                run.species_trial[species].unchecked(cell, 0U);
          ThermoState thermo;
          const Status evaluated =
              product.thermodynamics.evaluate_from_reference_pressure(
                  attempt_pressure_reference, candidate_pressure,
                  candidate_enthalpy,
                  {run.species_values.data(), run.species_values.size()},
                  {trial_velocity.unchecked(cell, 0U),
                   trial_velocity.unchecked(cell, 1U),
                   trial_velocity.unchecked(cell, 2U)},
                  thermo, trial_temperature.unchecked(cell, 0U));
          if (!evaluated) {
            record_failure(sample, cell,
                           Failure::thermodynamic_evaluation);
            continue;
          }
          if (std::isfinite(thermo.rho))
            local_minimum_density[sample] =
                std::min(local_minimum_density[sample], thermo.rho);
          if (std::isfinite(thermo.temperature))
            local_minimum_temperature[sample] =
                std::min(local_minimum_temperature[sample],
                         thermo.temperature);
          if (!std::isfinite(thermo.rho) || !(thermo.rho > 0.0)) {
            record_failure(sample, cell, Failure::density);
            continue;
          }
          if (!std::isfinite(thermo.temperature) ||
              !(thermo.temperature > 0.0)) {
            record_failure(sample, cell, Failure::temperature);
            continue;
          }
          if (!std::isfinite(thermo.cp) || !(thermo.cp > 0.0)) {
            record_failure(sample, cell, Failure::heat_capacity);
            continue;
          }
          if (!std::isfinite(thermo.drho_dp_hY) ||
              !(thermo.drho_dp_hY > 0.0)) {
            record_failure(sample, cell,
                           Failure::pressure_compressibility);
            continue;
          }
          if (!std::isfinite(thermo.drho_dh_pY) ||
              !(thermo.drho_dh_pY < 0.0)) {
            record_failure(sample, cell,
                           Failure::enthalpy_compressibility);
            continue;
          }
          MolecularTransportState transport;
          const Status transported = product.transport.evaluate(
              thermo.temperature,
              {run.species_values.data(), run.species_values.size()},
              transport);
          if (!transported) {
            record_failure(sample, cell,
                           Failure::transport_evaluation);
            continue;
          }
          if (!std::isfinite(transport.viscosity) ||
              !(transport.viscosity > 0.0)) {
            record_failure(sample, cell, Failure::viscosity);
            continue;
          }
          if (!std::isfinite(transport.conductivity) ||
              !(transport.conductivity > 0.0)) {
            record_failure(sample, cell, Failure::conductivity);
          }
        }
      }
    }
  }

  double global_maximum_correction[2U]{};
  bool collected = true;
  collected =
      (MPI_Allreduce(local_maximum_correction,
                     global_maximum_correction, 2, MPI_DOUBLE, MPI_MAX,
                     run.communicator) == MPI_SUCCESS) &&
      collected;
  collected =
      (MPI_Allreduce(local_first_cell.data(), global_first_cell.data(),
                     static_cast<int>(samples), MPI_UINT64_T, MPI_MIN,
                     run.communicator) == MPI_SUCCESS) &&
      collected;
  collected =
      (MPI_Allreduce(local_minimum_pressure.data(),
                     global_minimum_pressure.data(),
                     static_cast<int>(samples), MPI_DOUBLE, MPI_MIN,
                     run.communicator) == MPI_SUCCESS) &&
      collected;
  collected =
      (MPI_Allreduce(local_minimum_temperature.data(),
                     global_minimum_temperature.data(),
                     static_cast<int>(samples), MPI_DOUBLE, MPI_MIN,
                     run.communicator) == MPI_SUCCESS) &&
      collected;
  collected =
      (MPI_Allreduce(local_minimum_density.data(),
                     global_minimum_density.data(),
                     static_cast<int>(samples), MPI_DOUBLE, MPI_MIN,
                     run.communicator) == MPI_SUCCESS) &&
      collected;
  for (std::size_t sample = 0U; sample < samples; ++sample)
    if (local_first_cell[sample] != global_first_cell[sample])
      local_first_reason[sample] = absent_reason;
  collected =
      (MPI_Allreduce(local_first_reason.data(),
                     global_first_reason.data(),
                     static_cast<int>(samples), MPI_UINT32_T, MPI_MIN,
                     run.communicator) == MPI_SUCCESS) &&
      collected;
  if (!collected) {
    publish_candidate_globalization_diagnostic(diagnostic);
    return;
  }

  diagnostic.maximum_absolute_pressure_correction =
      global_maximum_correction[0U];
  diagnostic.maximum_absolute_enthalpy_correction =
      global_maximum_correction[1U];
  for (std::size_t sample = 0U; sample < samples; ++sample) {
    auto& result = diagnostic.samples[sample];
    result.admissible = global_first_cell[sample] == absent_cell;
    result.first_failing_global_cell = global_first_cell[sample];
    result.first_failure_reason =
        result.admissible
            ? detail::PressureEnergyCandidateFailureReason::none
            : static_cast<
                  detail::PressureEnergyCandidateFailureReason>(
                  global_first_reason[sample]);
    result.minimum_absolute_pressure =
        global_minimum_pressure[sample];
    result.minimum_temperature = global_minimum_temperature[sample];
    result.minimum_density = global_minimum_density[sample];
    if (result.admissible &&
        diagnostic.first_admissible_sample ==
            std::numeric_limits<std::uint8_t>::max())
      diagnostic.first_admissible_sample =
          static_cast<std::uint8_t>(sample);
  }
  diagnostic.valid = true;
  publish_candidate_globalization_diagnostic(diagnostic);
}
#endif

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
void ProductDriver::Impl::Trial::publish_pressure_energy_candidate_loop_diagnostic(const PressureEnergyGlobalizationSample& baseline, const std::array<PressureEnergyGlobalizationSample, kPressureEnergyGlobalizationCandidateCount>& candidates, const PressureEnergyCandidateLoopResult& loop, bool selection_valid, bool committed) noexcept {
  if (!g_candidate_globalization_published.load(
          std::memory_order_acquire))
    return;
  detail::PressureEnergyCandidateGlobalizationDiagnostic diagnostic =
      g_candidate_globalization_diagnostic;
  diagnostic.production_candidate_loop = true;
  diagnostic.corrector = baseline.corrector;
  diagnostic.sample_count = loop.evaluated_candidates;
  diagnostic.baseline_commit = loop.stationary.valid();
  diagnostic.selection_valid = selection_valid;
  diagnostic.replay_valid = loop.replay_valid;
  diagnostic.committed = committed;
  diagnostic.baseline_normalized_continuity =
      baseline.global_normalized_continuity;
  diagnostic.baseline_normalized_energy =
      baseline.global_normalized_energy;
  diagnostic.selected_normalized_continuity =
      loop.replay.sample.global_normalized_continuity;
  diagnostic.selected_normalized_energy =
      loop.replay.sample.global_normalized_energy;
  diagnostic.selected_alpha = loop.selected_alpha;
  if (baseline.corrector == 1U) {
    diagnostic.corrector_one_baseline_normalized_continuity =
        baseline.global_normalized_continuity;
    diagnostic.corrector_one_baseline_normalized_energy =
        baseline.global_normalized_energy;
    diagnostic.corrector_one_selected_normalized_continuity =
        loop.replay.sample.global_normalized_continuity;
    diagnostic.corrector_one_selected_normalized_energy =
        loop.replay.sample.global_normalized_energy;
    diagnostic.corrector_one_selected_alpha = loop.selected_alpha;
  }
  if (pressure_energy_linear_predictions[0U].valid) {
    diagnostic.corrector_one_linear_predicted_normalized_continuity =
        pressure_energy_linear_predictions[0U].normalized_continuity;
    diagnostic.corrector_one_linear_predicted_normalized_energy =
        pressure_energy_linear_predictions[0U].normalized_energy;
  }
  if (pressure_energy_linear_predictions[1U].valid) {
    diagnostic.corrector_two_linear_predicted_normalized_continuity =
        pressure_energy_linear_predictions[1U].normalized_continuity;
    diagnostic.corrector_two_linear_predicted_normalized_energy =
        pressure_energy_linear_predictions[1U].normalized_energy;
  }
  diagnostic.correction_direction = loop.direction;
  diagnostic.selected_state_provenance =
      loop.replay.sample.state_provenance;
  diagnostic.selected_mass_flux_provenance =
      loop.replay.sample.mass_flux_provenance;
  diagnostic.final_boundary_flux_certified =
      loop.replay.final_boundary.valid() &&
      loop.replay.exact_certificate.final_boundary_flux_certified() &&
      loop.replay.exact_certificate.final_boundary_flux_provenance() ==
          loop.replay.final_boundary.final_flux_provenance();
  if (diagnostic.final_boundary_flux_certified) {
    diagnostic.final_boundary_canonical_lineage =
        loop.replay.final_boundary.canonical_lineage();
    diagnostic.final_physical_flux_provenance =
        loop.replay.final_boundary.final_flux_provenance();
    diagnostic.final_inlet_mass_target =
        loop.replay.final_boundary.inlet_mass_target();
  diagnostic.final_inlet_mass_achieved =
        loop.replay.final_boundary.inlet_mass_achieved();
  }
  diagnostic.candidate_runtime_halo_messages =
      loop.runtime_halo_messages;
  diagnostic.candidate_runtime_halo_bytes = loop.runtime_halo_bytes;
  diagnostic.candidate_sealed_halo_messages =
      loop.sealed_halo_messages;
  diagnostic.candidate_sealed_halo_bytes = loop.sealed_halo_bytes;
  if (product.topology.has_value()) {
    const Span<const ImmersedLink> links = product.topology->links();
    diagnostic.local_ibm_interface_links = links.size;
    for (std::size_t index = 0U; index < links.size; ++index) {
      const ImmersedLink& link = links.data[index];
      const Int3 cell = link.fluid_local_index;
      double value = 0.0;
      switch (link.direction) {
        case ImmersedFaceDirection::x_negative:
          value = loop.replay.flux.x.unchecked(cell);
          break;
        case ImmersedFaceDirection::x_positive:
          value = loop.replay.flux.x.unchecked(
              {cell.x + 1, cell.y, cell.z});
          break;
        case ImmersedFaceDirection::y_negative:
          value = loop.replay.flux.y.unchecked(cell);
          break;
        case ImmersedFaceDirection::y_positive:
          value = loop.replay.flux.y.unchecked(
              {cell.x, cell.y + 1, cell.z});
          break;
        case ImmersedFaceDirection::z_negative:
          value = loop.replay.flux.z.unchecked(cell);
          break;
        case ImmersedFaceDirection::z_positive:
          value = loop.replay.flux.z.unchecked(
              {cell.x, cell.y, cell.z + 1});
          break;
      }
      if (product_double_bits(value) != product_double_bits(0.0)) {
        ++diagnostic.local_ibm_interface_nonzero_count;
        if (value == 0.0)
          ++diagnostic.local_ibm_interface_negative_zero_count;
      }
    }
  }
  diagnostic.first_admissible_sample =
      std::numeric_limits<std::uint8_t>::max();
  for (std::size_t index = 0U; index < candidates.size(); ++index) {
    auto& alpha_diagnostic = diagnostic.samples[index];
    if (index >= loop.evaluated_candidates) {
      alpha_diagnostic = {};
      continue;
    }
    alpha_diagnostic.alpha = candidates[index].alpha;
    alpha_diagnostic.admissible =
        candidates[index].thermodynamically_admissible &&
        candidates[index].state_and_flux_finite;
    if (baseline.corrector != 1U) {
      alpha_diagnostic.first_failing_global_cell =
          std::numeric_limits<std::uint64_t>::max();
      alpha_diagnostic.first_failure_reason =
          alpha_diagnostic.admissible
              ? detail::PressureEnergyCandidateFailureReason::none
              : detail::PressureEnergyCandidateFailureReason::
                    production_candidate_evaluation;
      alpha_diagnostic.minimum_absolute_pressure =
          std::numeric_limits<double>::infinity();
      alpha_diagnostic.minimum_temperature =
          std::numeric_limits<double>::infinity();
      alpha_diagnostic.minimum_density =
          std::numeric_limits<double>::infinity();
    }
    if (alpha_diagnostic.admissible &&
        diagnostic.first_admissible_sample ==
            std::numeric_limits<std::uint8_t>::max())
      diagnostic.first_admissible_sample =
          static_cast<std::uint8_t>(index);
    alpha_diagnostic.normalized_continuity =
        candidates[index].global_normalized_continuity;
    alpha_diagnostic.normalized_energy =
        candidates[index].global_normalized_energy;
    alpha_diagnostic.state_and_flux_finite =
        candidates[index].state_and_flux_finite;
  }
  diagnostic.valid = true;
  publish_candidate_globalization_diagnostic(diagnostic);
}
#endif

}  // namespace hundun
