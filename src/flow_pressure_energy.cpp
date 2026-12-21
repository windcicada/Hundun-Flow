// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow.hpp"
#include "ibm.hpp"

#include "data_view_interval_detail.hpp"
#include "linsys_equation_detail.hpp"
#include "flow_conservative_energy_detail.hpp"
#include "flow_ibm_scalar_transport_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <utility>

#include "flow_energy_binding_detail.hpp"

namespace hundun {

using energy_detail::active_cell;
using energy_detail::cell_count;
using energy_detail::double_bits;
using energy_detail::for_each_cell;
using energy_detail::hash_mix;
using energy_detail::kFnvOffset;
using energy_detail::kPressureEnergyDiagonalBinding;
using energy_detail::mix_collective_view;
using energy_detail::mix_identity;
using energy_detail::nonzero_hash;
using energy_detail::overlaps;
using energy_detail::same_bits;
using energy_detail::valid_activity;
using energy_detail::valid_identity;
using energy_detail::valid_scalar_view;

namespace {

constexpr std::uint32_t kPressureEnergyThermo = 5781U;

constexpr std::uint32_t kPressureEnergyTemporal = 5785U;

constexpr std::uint32_t kPressureEnergyDiagonalApply = 5787U;

constexpr std::uint32_t kPressureEnergyGlobalization = 5792U;

constexpr std::uint64_t kPressureEnergyDiagonalSchema =
    UINT64_C(0x7630347068656467);

// The joint Euclidean merit is a different policy from the
// original componentwise L-infinity globalization and must sign a distinct
// provenance lineage.
constexpr std::uint64_t kPressureEnergyGlobalizationSchema =
    UINT64_C(0x7630347065676c32);

// A bounded alpha>1 exact candidate is deliberately distinct
// from the legacy alpha=1,1/2,... globalization ladder.
constexpr std::uint64_t kPressureEnergyExtrapolationSchema =
    UINT64_C(0x7630347065617831);

double pressure_energy_globalization_merit(
    const PressureEnergyGlobalizationSample& sample) noexcept {
  // A coupled Newton direction may exchange residual between the continuity
  // and energy blocks while reducing their joint norm.  A componentwise max
  // is nonsmooth at the active-block switch and falsely rejects that valid
  // descent.  hypot is the overflow-safe Euclidean merit for the two already
  // normalized residuals.
  return std::hypot(sample.global_normalized_continuity,
                    sample.energy_merit_weight * sample.global_normalized_energy);
}

bool valid_merit_weight(double weight) noexcept {
  return std::isfinite(weight) && weight > 0.0;
}

std::uint64_t mix_merit_policy(std::uint64_t hash, double weight) noexcept {
  // Tolerance-aware L2, distinct from both legacy ladder schemas.
  if (weight == 1.0) return hash;
  return hash_mix(hash_mix(hash, UINT64_C(0x7630347065777431)),
                  double_bits(weight));
}

PlanFingerprint pressure_energy_globalization_selection_provenance(
    const PressureEnergyGlobalizationSample& baseline,
    const PressureEnergyGlobalizationSample& selected,
    std::uint8_t selected_halvings) noexcept {
  std::uint64_t hash = hash_mix(kFnvOffset, kPressureEnergyGlobalizationSchema);
  hash = mix_merit_policy(hash, baseline.energy_merit_weight);
  hash = hash_mix(hash, baseline.corrector);
  hash = hash_mix(hash, baseline.target_time);
  hash = hash_mix(hash, baseline.correction_direction);
  hash = hash_mix(hash, baseline.state_provenance);
  hash = hash_mix(hash, baseline.mass_flux_provenance);
  hash = hash_mix(hash, selected_halvings);
  hash = hash_mix(hash, double_bits(selected.alpha));
  hash = hash_mix(hash, selected.state_provenance);
  hash = hash_mix(hash, selected.mass_flux_provenance);
  hash = hash_mix(hash,
                  double_bits(baseline.global_normalized_continuity));
  hash = hash_mix(hash, double_bits(baseline.global_normalized_energy));
  hash = hash_mix(hash,
                  double_bits(selected.global_normalized_continuity));
  hash = hash_mix(hash, double_bits(selected.global_normalized_energy));
  return nonzero_hash(hash);
}

PlanFingerprint pressure_energy_extrapolation_selection_provenance(
    const PressureEnergyGlobalizationSample& baseline,
    const PressureEnergyGlobalizationSample& selected) noexcept {
  std::uint64_t hash =
      hash_mix(kFnvOffset, kPressureEnergyExtrapolationSchema);
  hash = mix_merit_policy(hash, baseline.energy_merit_weight);
  hash = hash_mix(hash, baseline.corrector);
  hash = hash_mix(hash, baseline.target_time);
  hash = hash_mix(hash, baseline.correction_direction);
  hash = hash_mix(hash, baseline.state_provenance);
  hash = hash_mix(hash, baseline.mass_flux_provenance);
  hash = hash_mix(hash, double_bits(selected.alpha));
  hash = hash_mix(hash, selected.state_provenance);
  hash = hash_mix(hash, selected.mass_flux_provenance);
  hash = hash_mix(hash,
                  double_bits(baseline.global_normalized_continuity));
  hash = hash_mix(hash, double_bits(baseline.global_normalized_energy));
  hash = hash_mix(hash,
                  double_bits(selected.global_normalized_continuity));
  hash = hash_mix(hash, double_bits(selected.global_normalized_energy));
  return nonzero_hash(hash);
}

Status certify_pressure_energy_globalization_selection(
    const PressureEnergyGlobalizationSample& baseline,
    const PressureEnergyGlobalizationSample& selected,
    std::uint8_t selected_halvings, bool extrapolated,
    PressureEnergyGlobalizationSelectionCertificate& certificate) noexcept {
  const double baseline_merit = pressure_energy_globalization_merit(baseline);
  const double candidate_merit = pressure_energy_globalization_merit(selected);
  const double armijo_upper_bound =
      (1.0 - kPressureEnergyGlobalizationArmijoCoefficient * selected.alpha) *
      baseline_merit;
  const bool acceptable =
      selected.thermodynamically_admissible &&
      selected.state_and_flux_finite && std::isfinite(candidate_merit) &&
      selected.global_normalized_continuity >= 0.0 &&
      selected.global_normalized_energy >= 0.0 &&
      candidate_merit < baseline_merit &&
      candidate_merit <= armijo_upper_bound;
  if (!acceptable)
    return {StatusCode::rejected_step, kPressureEnergyGlobalization};

  PressureEnergyGlobalizationSelectionCertificate selected_certificate;
  selected_certificate.energy_merit_weight = baseline.energy_merit_weight;
  selected_certificate.scope = PressureEnergyGlobalizationScope::
      fixed_momentum_continuity_energy_globalization;
  selected_certificate.alpha = selected.alpha;
  selected_certificate.baseline_normalized_continuity =
      baseline.global_normalized_continuity;
  selected_certificate.baseline_normalized_energy =
      baseline.global_normalized_energy;
  selected_certificate.candidate_normalized_continuity =
      selected.global_normalized_continuity;
  selected_certificate.candidate_normalized_energy =
      selected.global_normalized_energy;
  selected_certificate.baseline_merit = baseline_merit;
  selected_certificate.candidate_merit = candidate_merit;
  selected_certificate.armijo_upper_bound = armijo_upper_bound;
  selected_certificate.target_time = baseline.target_time;
  selected_certificate.correction_direction = baseline.correction_direction;
  selected_certificate.baseline_state_provenance =
      baseline.state_provenance;
  selected_certificate.baseline_mass_flux_provenance =
      baseline.mass_flux_provenance;
  selected_certificate.candidate_state_provenance =
      selected.state_provenance;
  selected_certificate.candidate_mass_flux_provenance =
      selected.mass_flux_provenance;
  selected_certificate.corrector = baseline.corrector;
  selected_certificate.selected_halvings = selected_halvings;
  selected_certificate.thermodynamically_admissible = true;
  selected_certificate.state_and_flux_finite = true;
  selected_certificate.strict_merit_decrease = true;
  selected_certificate.armijo_sufficient_decrease = true;
  selected_certificate.full_nonlinear_newton = false;
  selected_certificate.extrapolated = extrapolated;
  selected_certificate.selection_provenance =
      extrapolated
          ? pressure_energy_extrapolation_selection_provenance(baseline,
                                                                selected)
          : pressure_energy_globalization_selection_provenance(
                baseline, selected, selected_halvings);
  if (!selected_certificate.valid())
    return {StatusCode::invalid_plan, kPressureEnergyGlobalization};
  certificate = selected_certificate;
  return {};
}

PlanFingerprint diagonal_collective_fingerprint(
    const PressureEnergyDiagonalBinding& binding) noexcept {
  std::uint64_t hash = hash_mix(kFnvOffset, kPressureEnergyDiagonalSchema);
  hash = mix_identity(hash, binding.identity);
  hash = mix_collective_view(hash, binding.diagonal);
  hash = hash_mix(hash, double_bits(binding.inactive_diagonal));
  hash = hash_mix(hash, binding.activity.collective_fingerprint);
  return nonzero_hash(hash);
}

}  // namespace

bool PressureEnergyGlobalizationSelectionCertificate::valid() const noexcept {
  const double expected_alpha =
      std::ldexp(1.0, -static_cast<int>(selected_halvings));
  const bool valid_alpha =
      extrapolated
          ? selected_halvings == 0U && std::isfinite(alpha) && alpha > 1.0 &&
                alpha <= kPressureEnergyAitkenMaximumAlpha
          : std::isfinite(alpha) && alpha == expected_alpha;
  const double expected_baseline_merit = std::hypot(
      baseline_normalized_continuity, energy_merit_weight * baseline_normalized_energy);
  const double expected_candidate_merit = std::hypot(
      candidate_normalized_continuity, energy_merit_weight * candidate_normalized_energy);
  const double expected_armijo =
      (1.0 - kPressureEnergyGlobalizationArmijoCoefficient * alpha) *
      baseline_merit;
  if (scope != PressureEnergyGlobalizationScope::
                   fixed_momentum_continuity_energy_globalization ||
      (corrector != 1U && corrector != 2U) || target_time == 0U ||
      correction_direction == 0U || baseline_state_provenance == 0U ||
      baseline_mass_flux_provenance == 0U ||
      candidate_state_provenance == 0U ||
      candidate_mass_flux_provenance == 0U ||
      candidate_state_provenance == baseline_state_provenance ||
      candidate_mass_flux_provenance == baseline_mass_flux_provenance ||
      selected_halvings >= kPressureEnergyGlobalizationCandidateCount ||
      !valid_alpha || !valid_merit_weight(energy_merit_weight) ||
      !std::isfinite(baseline_normalized_continuity) ||
      baseline_normalized_continuity < 0.0 ||
      !std::isfinite(baseline_normalized_energy) ||
      baseline_normalized_energy < 0.0 ||
      !std::isfinite(candidate_normalized_continuity) ||
      candidate_normalized_continuity < 0.0 ||
      !std::isfinite(candidate_normalized_energy) ||
      candidate_normalized_energy < 0.0 ||
      !std::isfinite(baseline_merit) ||
      baseline_merit != expected_baseline_merit ||
      !std::isfinite(candidate_merit) ||
      candidate_merit != expected_candidate_merit ||
      !std::isfinite(armijo_upper_bound) ||
      armijo_upper_bound != expected_armijo ||
      !thermodynamically_admissible || !state_and_flux_finite ||
      !strict_merit_decrease || !(candidate_merit < baseline_merit) ||
      !armijo_sufficient_decrease ||
      !(candidate_merit <= armijo_upper_bound) || full_nonlinear_newton) {
    return false;
  }

  PressureEnergyGlobalizationSample baseline;
  baseline.energy_merit_weight = energy_merit_weight;
  baseline.alpha = 0.0;
  baseline.global_normalized_continuity = baseline_normalized_continuity;
  baseline.global_normalized_energy = baseline_normalized_energy;
  baseline.thermodynamically_admissible = true;
  baseline.state_and_flux_finite = true;
  baseline.corrector = corrector;
  baseline.target_time = target_time;
  baseline.correction_direction = correction_direction;
  baseline.state_provenance = baseline_state_provenance;
  baseline.mass_flux_provenance = baseline_mass_flux_provenance;
  PressureEnergyGlobalizationSample selected = baseline;
  selected.alpha = alpha;
  selected.global_normalized_continuity = candidate_normalized_continuity;
  selected.global_normalized_energy = candidate_normalized_energy;
  selected.state_provenance = candidate_state_provenance;
  selected.mass_flux_provenance = candidate_mass_flux_provenance;
  const PlanFingerprint expected_provenance =
      extrapolated
          ? pressure_energy_extrapolation_selection_provenance(baseline,
                                                                selected)
          : pressure_energy_globalization_selection_provenance(
                baseline, selected, selected_halvings);
  return selection_provenance == expected_provenance;
}

Status form_pressure_energy_thermo_jacobian(
    double pressure_absolute, double enthalpy, const ThermoState& state,
    PressureEnergyThermoJacobian& jacobian) noexcept {
  if (!std::isfinite(state.temperature) || state.temperature <= 0.0 ||
      !std::isfinite(state.cp) || state.cp <= 0.0)
    return {StatusCode::numerical_failure, kPressureEnergyThermo};
  return form_pressure_energy_density_jacobian(pressure_absolute,enthalpy,
      {state.rho,state.drho_dp_hY,state.drho_dh_pY},jacobian);
}

Status form_pressure_energy_density_jacobian(
    double pressure_absolute,double enthalpy,const PressureThermoState& state,
    PressureEnergyThermoJacobian& jacobian) noexcept {
  if (!std::isfinite(pressure_absolute) || pressure_absolute <= 0.0 ||
      !std::isfinite(enthalpy) || !std::isfinite(state.rho) ||
      state.rho <= 0.0 || !std::isfinite(state.drho_dp_hY) ||
      state.drho_dp_hY <= 0.0 || !std::isfinite(state.drho_dh_pY) ||
      state.drho_dh_pY >= 0.0) {
    return {StatusCode::numerical_failure, kPressureEnergyThermo};
  }
  const double eos_density = pressure_absolute * state.drho_dp_hY;
  const double eos_scale =
      std::max({1.0, std::abs(state.rho), std::abs(eos_density)});
  const double eos_tolerance =
      128.0 * std::numeric_limits<double>::epsilon() * eos_scale;
  if (!std::isfinite(eos_density) || eos_density <= 0.0 ||
      std::abs(eos_density - state.rho) > eos_tolerance) {
    return {StatusCode::numerical_failure, kPressureEnergyThermo};
  }
  PressureEnergyThermoJacobian candidate;
  candidate.density = state.rho;
  candidate.drho_dp_hY = state.drho_dp_hY;
  candidate.drho_dh_pY = state.drho_dh_pY;
  candidate.dq_dp_hY = enthalpy * state.drho_dp_hY - 1.0;
  candidate.dq_dh_pY = state.rho + enthalpy * state.drho_dh_pY;
  if (!std::isfinite(candidate.dq_dp_hY) ||
      !std::isfinite(candidate.dq_dh_pY)) {
    return {StatusCode::numerical_failure, kPressureEnergyThermo};
  }
  jacobian = candidate;
  return {};
}

Status linearize_pressure_energy_temporal(
    const PressureEnergyTemporalPoint& point,
    PressureEnergyTemporalLinearization& linearization) noexcept {
  const bool bdf2 = point.bdf.order == 2U;
  const bool valid_current =
      detail::valid_bdf_coefficients(point.bdf) &&
      std::isfinite(point.cell_volume) && point.cell_volume > 0.0 &&
      std::isfinite(point.pressure_absolute) &&
      point.pressure_absolute > 0.0 && std::isfinite(point.density) &&
      point.density > 0.0 && std::isfinite(point.enthalpy) &&
      std::isfinite(point.accepted_pressure_absolute) &&
      point.accepted_pressure_absolute > 0.0 &&
      std::isfinite(point.accepted_density) &&
      point.accepted_density > 0.0 &&
      std::isfinite(point.accepted_enthalpy) &&
      std::isfinite(point.target_thermo.density) &&
      point.target_thermo.density > 0.0 &&
      std::isfinite(point.target_thermo.drho_dp_hY) &&
      point.target_thermo.drho_dp_hY > 0.0 &&
      std::isfinite(point.target_thermo.drho_dh_pY) &&
      point.target_thermo.drho_dh_pY < 0.0 &&
      std::isfinite(point.target_thermo.dq_dp_hY) &&
      std::isfinite(point.target_thermo.dq_dh_pY);
  const bool valid_previous =
      !bdf2 ||
      (std::isfinite(point.previous_pressure_absolute) &&
       point.previous_pressure_absolute > 0.0 &&
       std::isfinite(point.previous_density) &&
       point.previous_density > 0.0 &&
       std::isfinite(point.previous_enthalpy));
  const double density_scale =
      std::max({1.0, std::abs(point.density),
                std::abs(point.target_thermo.density)});
  const bool same_target_density =
      valid_current &&
      std::abs(point.density - point.target_thermo.density) <=
          128.0 * std::numeric_limits<double>::epsilon() * density_scale;
  if (!valid_current || !valid_previous || !same_target_density) {
    return {StatusCode::numerical_failure, kPressureEnergyTemporal};
  }

  PressureEnergyTemporalLinearization candidate;
  candidate.target_q =
      point.density * point.enthalpy - point.pressure_absolute;
  candidate.accepted_q = point.accepted_density * point.accepted_enthalpy -
                         point.accepted_pressure_absolute;
  candidate.previous_q =
      bdf2 ? point.previous_density * point.previous_enthalpy -
                 point.previous_pressure_absolute
           : 0.0;
  candidate.continuity_residual =
      point.cell_volume *
      (point.bdf.a0 * point.density +
       point.bdf.a1 * point.accepted_density +
       point.bdf.a2 * (bdf2 ? point.previous_density : 0.0));
  candidate.energy_residual =
      point.cell_volume *
      (point.bdf.a0 * candidate.target_q +
       point.bdf.a1 * candidate.accepted_q +
       point.bdf.a2 * candidate.previous_q);
  const double temporal_scale = point.cell_volume * point.bdf.a0;
  candidate.continuity_pressure =
      temporal_scale * point.target_thermo.drho_dp_hY;
  candidate.continuity_enthalpy =
      temporal_scale * point.target_thermo.drho_dh_pY;
  candidate.energy_pressure =
      temporal_scale * point.target_thermo.dq_dp_hY;
  candidate.energy_enthalpy =
      temporal_scale * point.target_thermo.dq_dh_pY;
  const double outputs[]{
      candidate.target_q,
      candidate.accepted_q,
      candidate.previous_q,
      candidate.continuity_residual,
      candidate.energy_residual,
      candidate.continuity_pressure,
      candidate.continuity_enthalpy,
      candidate.energy_pressure,
      candidate.energy_enthalpy,
  };
  for (double value : outputs) {
    if (!std::isfinite(value)) {
      return {StatusCode::numerical_failure, kPressureEnergyTemporal};
    }
  }
  linearization = candidate;
  return {};
}

Status select_pressure_energy_globalization(
    const PressureEnergyGlobalizationSample& baseline,
    Span<const PressureEnergyGlobalizationSample> candidates,
    PressureEnergyGlobalizationSelectionCertificate& certificate) noexcept {
  certificate = {};
  const bool valid_baseline =
      valid_merit_weight(baseline.energy_merit_weight) &&
      baseline.alpha == 0.0 &&
      std::isfinite(baseline.global_normalized_continuity) &&
      baseline.global_normalized_continuity >= 0.0 &&
      std::isfinite(baseline.global_normalized_energy) &&
      baseline.global_normalized_energy >= 0.0 &&
      baseline.thermodynamically_admissible &&
      baseline.state_and_flux_finite &&
      (baseline.corrector == 1U || baseline.corrector == 2U) &&
      baseline.target_time != 0U && baseline.correction_direction != 0U &&
      baseline.state_provenance != 0U &&
      baseline.mass_flux_provenance != 0U;
  if (!valid_baseline || candidates.data == nullptr ||
      candidates.size == 0U ||
      candidates.size > kPressureEnergyGlobalizationCandidateCount) {
    return {StatusCode::invalid_plan, kPressureEnergyGlobalization};
  }

  for (std::size_t index = 0U; index < candidates.size; ++index) {
    const PressureEnergyGlobalizationSample& sample = candidates.data[index];
    const double expected_alpha =
        std::ldexp(1.0, -static_cast<int>(index));
    const bool valid_continuity_norm =
        !std::isfinite(sample.global_normalized_continuity) ||
        sample.global_normalized_continuity >= 0.0;
    const bool valid_energy_norm =
        !std::isfinite(sample.global_normalized_energy) ||
        sample.global_normalized_energy >= 0.0;
    const bool matching_context =
        same_bits(sample.energy_merit_weight, baseline.energy_merit_weight) &&
        sample.alpha == expected_alpha &&
        sample.corrector == baseline.corrector &&
        sample.target_time == baseline.target_time &&
        sample.correction_direction == baseline.correction_direction &&
        sample.state_provenance != 0U &&
        sample.mass_flux_provenance != 0U &&
        sample.state_provenance != baseline.state_provenance &&
        sample.mass_flux_provenance != baseline.mass_flux_provenance &&
        valid_continuity_norm && valid_energy_norm;
    if (!matching_context) {
      return {StatusCode::invalid_plan, kPressureEnergyGlobalization};
    }
    for (std::size_t prior = 0U; prior < index; ++prior) {
      const PressureEnergyGlobalizationSample& previous =
          candidates.data[prior];
      if (sample.state_provenance == previous.state_provenance ||
          sample.mass_flux_provenance == previous.mass_flux_provenance) {
        return {StatusCode::invalid_plan, kPressureEnergyGlobalization};
      }
    }
  }

  const double baseline_merit =
      pressure_energy_globalization_merit(baseline);
  const PressureEnergyGlobalizationSample* selected = nullptr;
  double candidate_merit = 0.0;
  double armijo_upper_bound = 0.0;
  std::uint8_t selected_halvings = 0U;
  for (std::size_t index = 0U; index < candidates.size; ++index) {
    const PressureEnergyGlobalizationSample& sample = candidates.data[index];
    const double sample_merit = pressure_energy_globalization_merit(sample);
    const double sample_armijo =
        (1.0 - kPressureEnergyGlobalizationArmijoCoefficient * sample.alpha) *
        baseline_merit;
    const bool acceptable =
        sample.thermodynamically_admissible &&
        sample.state_and_flux_finite && std::isfinite(sample_merit) &&
        sample.global_normalized_continuity >= 0.0 &&
        sample.global_normalized_energy >= 0.0 &&
        sample_merit < baseline_merit && sample_merit <= sample_armijo;
    if (acceptable) {
      selected = &sample;
      candidate_merit = sample_merit;
      armijo_upper_bound = sample_armijo;
      selected_halvings = static_cast<std::uint8_t>(index);
      break;
    }
  }
  if (selected == nullptr) {
    return {StatusCode::rejected_step, kPressureEnergyGlobalization};
  }

  PressureEnergyGlobalizationSelectionCertificate selected_certificate;
  selected_certificate.energy_merit_weight = baseline.energy_merit_weight;
  selected_certificate.scope = PressureEnergyGlobalizationScope::
      fixed_momentum_continuity_energy_globalization;
  selected_certificate.alpha = selected->alpha;
  selected_certificate.baseline_normalized_continuity =
      baseline.global_normalized_continuity;
  selected_certificate.baseline_normalized_energy =
      baseline.global_normalized_energy;
  selected_certificate.candidate_normalized_continuity =
      selected->global_normalized_continuity;
  selected_certificate.candidate_normalized_energy =
      selected->global_normalized_energy;
  selected_certificate.baseline_merit = baseline_merit;
  selected_certificate.candidate_merit = candidate_merit;
  selected_certificate.armijo_upper_bound = armijo_upper_bound;
  selected_certificate.target_time = baseline.target_time;
  selected_certificate.correction_direction =
      baseline.correction_direction;
  selected_certificate.baseline_state_provenance =
      baseline.state_provenance;
  selected_certificate.baseline_mass_flux_provenance =
      baseline.mass_flux_provenance;
  selected_certificate.candidate_state_provenance =
      selected->state_provenance;
  selected_certificate.candidate_mass_flux_provenance =
      selected->mass_flux_provenance;
  selected_certificate.corrector = baseline.corrector;
  selected_certificate.selected_halvings = selected_halvings;
  selected_certificate.thermodynamically_admissible = true;
  selected_certificate.state_and_flux_finite = true;
  selected_certificate.strict_merit_decrease = true;
  selected_certificate.armijo_sufficient_decrease = true;
  selected_certificate.full_nonlinear_newton = false;
  selected_certificate.selection_provenance =
      pressure_energy_globalization_selection_provenance(
          baseline, *selected, selected_certificate.selected_halvings);
  if (!selected_certificate.valid()) {
    return {StatusCode::invalid_plan, kPressureEnergyGlobalization};
  }
  certificate = selected_certificate;
  return {};
}

Status select_pressure_energy_extrapolation(
    const PressureEnergyGlobalizationSample& baseline,
    const PressureEnergyGlobalizationSample& candidate,
    PressureEnergyGlobalizationSelectionCertificate& certificate) noexcept {
  certificate = {};
  const bool valid_baseline =
      valid_merit_weight(baseline.energy_merit_weight) &&
      baseline.alpha == 0.0 &&
      std::isfinite(baseline.global_normalized_continuity) &&
      baseline.global_normalized_continuity >= 0.0 &&
      std::isfinite(baseline.global_normalized_energy) &&
      baseline.global_normalized_energy >= 0.0 &&
      baseline.thermodynamically_admissible &&
      baseline.state_and_flux_finite &&
      (baseline.corrector == 1U || baseline.corrector == 2U) &&
      baseline.target_time != 0U && baseline.correction_direction != 0U &&
      baseline.state_provenance != 0U &&
      baseline.mass_flux_provenance != 0U;
  const bool valid_continuity_norm =
      !std::isfinite(candidate.global_normalized_continuity) ||
      candidate.global_normalized_continuity >= 0.0;
  const bool valid_energy_norm =
      !std::isfinite(candidate.global_normalized_energy) ||
      candidate.global_normalized_energy >= 0.0;
  const bool matching_candidate =
      same_bits(candidate.energy_merit_weight, baseline.energy_merit_weight) &&
      std::isfinite(candidate.alpha) && candidate.alpha > 1.0 &&
      candidate.alpha <= kPressureEnergyAitkenMaximumAlpha &&
      candidate.corrector == baseline.corrector &&
      candidate.target_time == baseline.target_time &&
      candidate.correction_direction == baseline.correction_direction &&
      candidate.state_provenance != 0U &&
      candidate.mass_flux_provenance != 0U &&
      candidate.state_provenance != baseline.state_provenance &&
      candidate.mass_flux_provenance != baseline.mass_flux_provenance &&
      valid_continuity_norm && valid_energy_norm;
  if (!valid_baseline || !matching_candidate)
    return {StatusCode::invalid_plan, kPressureEnergyGlobalization};
  return certify_pressure_energy_globalization_selection(
      baseline, candidate, 0U, true, certificate);
}

Status PressureEnergyDiagonalOperator::bind(
    const PressureEnergyDiagonalBinding& binding,
    PressureEnergyDiagonalOperator& out,
    PressureEnergyDiagonalCertificate& certificate) noexcept {
  certificate = {};
  const Int3 shape = binding.diagonal.interior;
  if (shape.x <= 0 || shape.y <= 0 || shape.z <= 0 ||
      !valid_identity(binding.identity) ||
      !valid_scalar_view(binding.diagonal, shape) ||
      !valid_activity(binding.activity, shape) ||
      !std::isfinite(binding.inactive_diagonal)) {
    return {StatusCode::invalid_plan, kPressureEnergyDiagonalBinding};
  }

  std::size_t active_cells = 0U;
  bool admissible = true;
  for_each_cell(shape, [&](Int3 cell) {
    if (!active_cell(binding.activity, shape, cell)) return;
    ++active_cells;
    if (!std::isfinite(binding.diagonal.unchecked(cell, 0U))) {
      admissible = false;
    }
  });
  if (!admissible) {
    return {StatusCode::rejected_step, kPressureEnergyDiagonalBinding};
  }

  PressureEnergyDiagonalOperator candidate;
  candidate.diagonal_ = binding.diagonal;
  candidate.activity_ = binding.activity;
  candidate.inactive_diagonal_ = binding.inactive_diagonal;
  candidate.certificate_.linear = {
      binding.identity, diagonal_collective_fingerprint(binding), shape,
      LinearOperatorClass::nonsymmetric};
  candidate.certificate_.diagonal_revision = binding.diagonal.revision;
  candidate.certificate_.inactive_diagonal = binding.inactive_diagonal;
  candidate.certificate_.activity_local_fingerprint =
      binding.activity.local_fingerprint;
  candidate.certificate_.activity_collective_fingerprint =
      binding.activity.collective_fingerprint;
  candidate.certificate_.active_cells = active_cells;
  candidate.certificate_.inactive_cells = cell_count(shape) - active_cells;
  candidate.certificate_.cell_local = true;
  if (!candidate.certificate_.valid()) {
    return {StatusCode::invalid_plan, kPressureEnergyDiagonalBinding};
  }
  out = std::move(candidate);
  certificate = out.certificate_;
  return {};
}

Status PressureEnergyDiagonalOperator::apply(FieldView input,
                                             FieldView output) const noexcept {
  failure_ = {};
  const Int3 shape = certificate_.linear.local_shape;
  if (!certificate_.valid() || !valid_scalar_view(input, shape) ||
      !valid_scalar_view(output, shape) ||
      overlaps(as_const(input), as_const(output)) ||
      overlaps(as_const(input), diagonal_) ||
      overlaps(as_const(output), diagonal_)) {
    const Status status{StatusCode::invalid_plan,
                        kPressureEnergyDiagonalApply};
    failure_ = {status, LinearOperatorStatusScope::rank_local, -1};
    return status;
  }
  for_each_cell(shape, [&](Int3 cell) {
    const double coefficient = active_cell(activity_, shape, cell)
                                   ? diagonal_.unchecked(cell, 0U)
                                   : inactive_diagonal_;
    output.unchecked(cell, 0U) =
        coefficient * input.unchecked(cell, 0U);
  });
  return {};
}

}  // namespace hundun
