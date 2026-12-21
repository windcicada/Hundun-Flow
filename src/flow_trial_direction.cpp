// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow_trial_detail.hpp"

namespace hundun {

using plan_detail::kFnvOffset;
using plan_detail::kProductBinding;
using plan_detail::kProductPressureEnergy;
using plan_detail::product_double_bits;

ConstFieldView ProductDriver::Impl::Trial::semantic_field(ConstFieldView view, FieldId field) noexcept {
  view.field = field;
  return view;
}

Status ProductDriver::Impl::Trial::prepare_exact_thermodynamic_candidate(const PressureCorrectionCertificate& pressure, ConstFieldView candidate_pressure_correction, ConstFieldView candidate_enthalpy_correction, ConstFieldView candidate_enthalpy, ConstFieldView candidate_density, ConstFieldView candidate_temperature, ConstFieldView candidate_pressure_compressibility, Span<const ConstFieldView> candidate_species, Span<const ConstFieldView> semantic_species, PisoExactThermodynamicCandidateView& candidate) {
  candidate = {};
  if (candidate_species.size != semantic_species.size ||
      (candidate_species.size != 0U &&
       (candidate_species.data == nullptr ||
        semantic_species.data == nullptr)))
    return Status{StatusCode::invalid_plan, kProductBinding};
  // Canonical composition is a physical EOS input.  Candidate scratch
  // FieldId/revision/storage differ on every replay and therefore belong
  // only to the exact certificate's rank-local scratch binding.
  std::uint64_t composition = detail::product_mix(
      kFnvOffset, UINT64_C(0x706563636f6d706f));
  composition = detail::product_mix(
      composition, product.thermodynamics.fingerprint());
  composition = detail::product_mix(
      composition,
      static_cast<std::uint64_t>(
          candidate_species.size));
  for (std::size_t species_index = 0U;
       species_index < candidate_species.size; ++species_index) {
    const ConstFieldView species = candidate_species.data[species_index];
    composition = mix_field_numeric(composition, species);
  }
  if (composition == 0U) composition = 1U;
  PisoExactEosClosureIdentity closure;
  closure.thermodynamics = pressure_reference_certificate.thermodynamics;
  closure.pressure_reference =
      pressure_reference_certificate.pressure_reference;
  closure.composition = composition;
  closure.pressure_state = make_piso_field_revision_identity(
      as_const(trial_pressure));
  closure.pressure_correction =
      make_piso_field_revision_identity(candidate_pressure_correction);
  closure.enthalpy_state = make_piso_field_revision_identity(
      as_const(trial_enthalpy));
  closure.enthalpy_correction =
      make_piso_field_revision_identity(candidate_enthalpy_correction);
  closure.candidate_enthalpy =
      make_piso_field_revision_identity(candidate_enthalpy);
  closure.candidate_density =
      make_piso_field_revision_identity(candidate_density);
  closure.candidate_temperature =
      make_piso_field_revision_identity(candidate_temperature);
  std::uint64_t closure_state = kFnvOffset;
  closure_state = detail::product_mix(
      closure_state, UINT64_C(0x7068656f73636c6f));
  closure_state = detail::product_mix(closure_state, pressure.state);
  closure_state = detail::product_mix(
      closure_state, pressure_reference_certificate.closure);
  closure_state = detail::product_mix(closure_state, composition);
  // This is the semantic EOS result, not its scratch allocation.  A
  // replay revises every candidate workspace, so revision tokens belong
  // in the field identities/scratch binding but must not perturb the
  // canonical closure carried by the closed-gauge result.
  closure_state = mix_field_numeric(
      closure_state, candidate_pressure_correction);
  closure_state = mix_field_numeric(
      closure_state, candidate_enthalpy_correction);
  closure_state = mix_field_numeric(closure_state,
                                    candidate_enthalpy);
  closure_state = mix_field_numeric(closure_state,
                                    candidate_density);
  closure_state = mix_field_numeric(closure_state,
                                    candidate_temperature);
  closure.closure = closure_state == 0U ? 1U : closure_state;
  candidate.enthalpy = candidate_enthalpy;
  candidate.density = candidate_density;
  candidate.temperature = candidate_temperature;
  candidate.closure = closure;
  candidate.independent_species = semantic_species;
  if (pressure_reference_kind == PressureReferenceKind::closed_mass) {
    candidate.pressure_compressibility =
        candidate_pressure_compressibility;
    ClosedGaugeCorrectionPrepareInput gauge;
    gauge.predecessor = pressure_reference_certificate;
    gauge.pressure_reference = attempt_pressure_reference;
    gauge.corrector = pressure.corrector;
    gauge.time = pressure.time;
    gauge.geometry = pressure.geometry;
    gauge.pressure_correction_authority = pressure.state;
    gauge.target_thermodynamic_closure = closure.closure;
    gauge.pressure_perturbation = as_const(trial_pressure);
    gauge.raw_pressure_correction = candidate_pressure_correction;
    gauge.candidate_pressure_compressibility =
        candidate.pressure_compressibility;
    gauge.activity = pressure_energy_activity;
    return product.equations.pressure_reference()
        .prepare_closed_gauge_correction(
            gauge, product.reductions, candidate.closed_gauge);
  }
  return Status{};
}

PlanFingerprint ProductDriver::Impl::Trial::pressure_energy_direction_fingerprint(std::uint8_t corrector, const PressureCorrectionCertificate& pressure, double (&local_maximum)[2U], Status& local) noexcept {
  local = {};
  local_maximum[0U] = 0.0;
  local_maximum[1U] = 0.0;
  std::uint64_t fingerprint = detail::product_mix(
      kFnvOffset, UINT64_C(0x7630347068646972));
  fingerprint = detail::product_mix(fingerprint, pressure.state);
  fingerprint = detail::product_mix(fingerprint, corrector);
  fingerprint = detail::product_mix(fingerprint, step.generation);
  const ConstFieldView pressure_direction =
      as_const(pressure_correction);
  const ConstFieldView enthalpy_direction =
      as_const(enthalpy_correction);
  const auto scalar_direction_shape = [&](ConstFieldView field) noexcept {
    return field.interior.x == cells.x &&
           field.interior.y == cells.y &&
           field.interior.z == cells.z && field.components == 1U;
  };
  if (!scalar_direction_shape(pressure_direction) ||
      !scalar_direction_shape(enthalpy_direction)) {
    local = {StatusCode::invalid_plan, kProductBinding};
    return fingerprint == 0U ? PlanFingerprint{1U} : fingerprint;
  }

  // Preserve the canonical fingerprint order: all dp bits precede all
  // dh bits.  The dh hash pass also consumes the corresponding dp value
  // for the existing paired finite/max certificate, removing the later
  // third traversal without changing its first-failure semantics.
  fingerprint = detail::product_mix(fingerprint,
                                    pressure_direction.components);
  for (std::int32_t z = 0; z < cells.z; ++z)
    for (std::int32_t y = 0; y < cells.y; ++y)
      for (std::int32_t x = 0; x < cells.x; ++x)
        fingerprint = detail::product_mix(
            fingerprint,
            product_double_bits(
                pressure_direction.unchecked({x, y, z}, 0U)));
  fingerprint = detail::product_mix(fingerprint,
                                    enthalpy_direction.components);
  for (std::int32_t z = 0; z < cells.z; ++z)
    for (std::int32_t y = 0; y < cells.y; ++y)
      for (std::int32_t x = 0; x < cells.x; ++x) {
        const Int3 cell{x, y, z};
        const double dh = enthalpy_direction.unchecked(cell, 0U);
        fingerprint = detail::product_mix(
            fingerprint, product_double_bits(dh));
        if (!local) continue;
        const double dp = pressure_direction.unchecked(cell, 0U);
        if (!std::isfinite(dp) || !std::isfinite(dh)) {
          local = {StatusCode::rejected_step,
                   kProductPressureEnergy};
          continue;
        }
        local_maximum[0U] =
            std::max(local_maximum[0U], std::abs(dp));
        local_maximum[1U] =
            std::max(local_maximum[1U], std::abs(dh));
      }
  return fingerprint == 0U ? PlanFingerprint{1U} : fingerprint;
}

void ProductDriver::Impl::Trial::initialize_candidate_sample(double alpha, std::size_t ordinal, std::uint8_t corrector, PlanFingerprint direction, PressureEnergyCandidateArtifacts& artifacts) noexcept {
  artifacts = {};
  PressureEnergyGlobalizationSample& sample = artifacts.sample;
  sample.energy_merit_weight = energy_merit_weight;
  sample.alpha = alpha;
  sample.global_normalized_continuity =
      std::numeric_limits<double>::infinity();
  sample.global_normalized_energy =
      std::numeric_limits<double>::infinity();
  sample.corrector = corrector;
  sample.target_time = step.generation;
  sample.correction_direction = direction;
  std::uint64_t state = detail::product_mix(
      direction, UINT64_C(0x63616e6473746174));
  state = detail::product_mix(state, ordinal + 1U);
  state = detail::product_mix(state, product_double_bits(alpha));
  sample.state_provenance = state == 0U ? PlanFingerprint{1U} : state;
  std::uint64_t flux = detail::product_mix(
      direction, UINT64_C(0x63616e64666c7578));
  flux = detail::product_mix(flux, ordinal + 1U);
  flux = detail::product_mix(flux, product_double_bits(alpha));
  sample.mass_flux_provenance =
      flux == 0U ? PlanFingerprint{1U} : flux;
}

bool ProductDriver::Impl::Trial::alpha_zero_diagnostic_oracle_armed() noexcept {
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  return alpha_zero_diagnostic_oracle_requested;
#else
  return false;
#endif
}

Status ProductDriver::Impl::Trial::preflight_pressure_energy_candidate() {
  Status admissible;
  std::size_t offset = 0U;
  for (std::int32_t z = 0; z < cells.z && admissible; ++z) {
    for (std::int32_t y = 0; y < cells.y && admissible; ++y) {
      for (std::int32_t x = 0; x < cells.x; ++x, ++offset) {
        const Int3 cell{x, y, z};
        const double delta_pressure =
            pressure_correction.unchecked(cell, 0U);
        const double delta_enthalpy =
            enthalpy_correction.unchecked(cell, 0U);
        const double candidate_pressure =
            trial_pressure.unchecked(cell, 0U) +
            delta_pressure;
        const double candidate_enthalpy =
            trial_enthalpy.unchecked(cell, 0U) +
            delta_enthalpy;
        if (!std::isfinite(candidate_pressure) ||
            !std::isfinite(candidate_enthalpy) ||
            !(attempt_pressure_reference + candidate_pressure > 0.0)) {
          admissible = {StatusCode::rejected_step,
                        kProductPressureEnergy};
          break;
        }
        if (!pressure_energy_active(offset)) {
          if (delta_pressure != 0.0 || delta_enthalpy != 0.0 ||
              !std::isfinite(trial_density.unchecked(cell, 0U)) ||
              !(trial_density.unchecked(cell, 0U) > 0.0) ||
              !std::isfinite(trial_temperature.unchecked(cell, 0U)) ||
              !(trial_temperature.unchecked(cell, 0U) > 0.0)) {
            admissible = {StatusCode::rejected_step,
                          kProductPressureEnergy};
            break;
          }
          pressure_energy_candidate_enthalpy.unchecked(cell, 0U) =
              candidate_enthalpy;
          pressure_energy_candidate_density.unchecked(cell, 0U) =
              trial_density.unchecked(cell, 0U);
          pressure_energy_candidate_temperature.unchecked(cell, 0U) =
              trial_temperature.unchecked(cell, 0U);
          continue;
        }
        for (std::size_t species = 0U;
             species < run.species_trial.size(); ++species)
          run.species_values[species] =
              run.species_trial[species].unchecked(cell, 0U);
        ThermoState thermo;
        Status evaluated =
            product.thermodynamics.evaluate_from_reference_pressure(
                attempt_pressure_reference, candidate_pressure,
                candidate_enthalpy,
                {run.species_values.data(), run.species_values.size()},
                {trial_velocity.unchecked(cell, 0U),
                 trial_velocity.unchecked(cell, 1U),
                 trial_velocity.unchecked(cell, 2U)},
                thermo, trial_temperature.unchecked(cell, 0U));
        MolecularTransportState transport;
        if (evaluated)
          evaluated = product.transport.evaluate(
              thermo.temperature,
              {run.species_values.data(), run.species_values.size()}, transport);
        if (!evaluated || !std::isfinite(thermo.rho) ||
            !(thermo.rho > 0.0) ||
            !std::isfinite(thermo.temperature) ||
            !(thermo.temperature > 0.0) || !std::isfinite(thermo.cp) ||
            !(thermo.cp > 0.0) ||
            !std::isfinite(thermo.drho_dp_hY) ||
            !(thermo.drho_dp_hY > 0.0) ||
            !std::isfinite(thermo.drho_dh_pY) ||
            !(thermo.drho_dh_pY < 0.0) ||
            !std::isfinite(transport.viscosity) ||
            !(transport.viscosity > 0.0) ||
            !std::isfinite(transport.conductivity) ||
            !(transport.conductivity > 0.0)) {
          admissible = {StatusCode::rejected_step,
                        kProductPressureEnergy};
          break;
        }
        pressure_energy_candidate_enthalpy.unchecked(cell, 0U) =
            candidate_enthalpy;
        pressure_energy_candidate_density.unchecked(cell, 0U) =
            thermo.rho;
        pressure_energy_candidate_temperature.unchecked(cell, 0U) =
            thermo.temperature;
        molecular_viscosity.unchecked(cell, 0U) = transport.viscosity;
        effective_viscosity.unchecked(cell, 0U) = transport.viscosity;
        compressibility.unchecked(cell, 0U) = thermo.drho_dp_hY;
        enthalpy_compressibility.unchecked(cell, 0U) =
            thermo.drho_dh_pY;
        conductivity.unchecked(cell, 0U) = transport.conductivity;
        heat_capacity.unchecked(cell, 0U) = thermo.cp;
        enthalpy_diffusivity.unchecked(cell, 0U) =
            transport.conductivity / thermo.cp;
        eos_density.unchecked(cell, 0U) = thermo.rho;
      }
    }
  }
  return product.reductions.consensus(admissible);
}

}  // namespace hundun
