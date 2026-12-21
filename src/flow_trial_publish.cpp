// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow_trial_detail.hpp"

namespace hundun {

using plan_detail::kProductBinding;
using plan_detail::product_double_bits;

Status ProductDriver::Impl::Trial::revise_coupled_trial_views() {
  Status revised;
  const std::array<FieldId, 5U> fields{
      product.fields.velocity, product.fields.pressure,
      product.fields.rho, product.fields.enthalpy,
      product.fields.temperature};
  for (FieldId field : fields)
    if (revised) revised = run.transaction.revise_trial(field);
  if (revised)
    revised = product.layers.view(StateRole::trial,
                                  product.fields.velocity,
                                  trial_velocity);
  if (revised)
    revised = product.layers.view(StateRole::trial,
                                  product.fields.pressure,
                                  trial_pressure);
  if (revised)
    revised = product.layers.view(StateRole::trial, product.fields.rho,
                                  trial_density);
  if (revised)
    revised = product.layers.view(StateRole::trial,
                                  product.fields.enthalpy,
                                  trial_enthalpy);
  if (revised)
    revised = product.layers.view(StateRole::trial,
                                  product.fields.temperature,
                                  trial_temperature);
  return revised;
}

Status ProductDriver::Impl::Trial::revise_exact_thermodynamic_workspaces() {
  Status revised = runtime_write_view(product.fields.molecular_viscosity,
                                      molecular_viscosity);
  if (revised)
    revised = runtime_write_view(product.fields.effective_viscosity,
                                 effective_viscosity);
  if (revised)
    revised = runtime_write_view(product.fields.compressibility,
                                 compressibility);
  if (revised)
    revised = runtime_write_view(
        product.fields.enthalpy_compressibility,
        enthalpy_compressibility);
  if (revised)
    revised = runtime_write_view(product.fields.thermal_conductivity,
                                 conductivity);
  if (revised)
    revised = runtime_write_view(product.fields.heat_capacity,
                                 heat_capacity);
  if (revised)
    revised = runtime_write_view(product.fields.enthalpy_diffusivity,
                                 enthalpy_diffusivity);
  if (revised)
    revised = runtime_write_view(product.fields.eos_density,
                                 eos_density);
  return revised;
}

bool ProductDriver::Impl::Trial::same_field_shape(ConstFieldView source, ConstFieldView target) noexcept {
  return source.base != nullptr && target.base != nullptr &&
         source.interior.x == target.interior.x &&
         source.interior.y == target.interior.y &&
         source.interior.z == target.interior.z &&
         source.components == target.components;
}

std::array<ConstFieldView, 9U> ProductDriver::Impl::Trial::candidate_material_sources() noexcept {
  return std::array<ConstFieldView, 9U>{
      as_const(pressure_energy_candidate_molecular_viscosity),
      as_const(pressure_energy_candidate_effective_viscosity),
      as_const(pressure_energy_candidate_velocity_gradient),
      as_const(pressure_energy_candidate_compressibility),
      as_const(pressure_energy_candidate_enthalpy_compressibility),
      as_const(pressure_energy_candidate_thermal_conductivity),
      as_const(pressure_energy_candidate_heat_capacity),
      as_const(pressure_energy_candidate_enthalpy_diffusivity),
      as_const(pressure_energy_candidate_density)};
}

std::array<FieldView, 9U> ProductDriver::Impl::Trial::candidate_material_destinations() noexcept {
  return std::array<FieldView, 9U>{
      molecular_viscosity, effective_viscosity, velocity_gradient,
      compressibility, enthalpy_compressibility, conductivity,
      heat_capacity, enthalpy_diffusivity, eos_density};
}

Status ProductDriver::Impl::Trial::prepare_pressure_energy_candidate_material_publication() {
  // Reserve every destination revision and validate the complete copy graph
  // before the coupler reaches its collective no-fail publication boundary.
  // The matching publish step below performs only unchecked scalar stores.
  Status prepared = runtime_write_view(
      product.fields.molecular_viscosity, molecular_viscosity);
  if (prepared)
    prepared = runtime_write_view(product.fields.effective_viscosity,
                                  effective_viscosity);
  if (prepared)
    prepared = runtime_write_view(product.fields.velocity_gradient,
                                  velocity_gradient);
  if (prepared)
    prepared = runtime_write_view(product.fields.compressibility,
                                  compressibility);
  if (prepared)
    prepared = runtime_write_view(product.fields.enthalpy_compressibility,
                                  enthalpy_compressibility);
  if (prepared)
    prepared = runtime_write_view(product.fields.thermal_conductivity,
                                  conductivity);
  if (prepared)
    prepared = runtime_write_view(product.fields.heat_capacity,
                                  heat_capacity);
  if (prepared)
    prepared = runtime_write_view(product.fields.enthalpy_diffusivity,
                                  enthalpy_diffusivity);
  if (prepared)
    prepared = runtime_write_view(product.fields.eos_density, eos_density);
  if (!prepared) return product.reductions.consensus(prepared);

  const auto sources = candidate_material_sources();
  const auto destinations = candidate_material_destinations();
  bool valid = true;
  for (std::size_t index = 0U; index < sources.size(); ++index) {
    valid = valid && same_field_shape(
                         sources[index], as_const(destinations[index]));
    for (FieldView destination : destinations)
      valid = valid && !detail::field_views_overlap(
                           sources[index], as_const(destination));
    for (std::size_t other = index + 1U; other < sources.size(); ++other) {
      valid = valid && !detail::field_views_overlap(
                           sources[index], sources[other]);
      valid = valid && !detail::field_views_overlap(
                           as_const(destinations[index]),
                           as_const(destinations[other]));
    }
  }
  return product.reductions.consensus(
      valid ? Status{}
            : Status{StatusCode::invalid_plan, kProductBinding});
}

void ProductDriver::Impl::Trial::publish_pressure_energy_candidate_materials() noexcept {
  const auto sources = candidate_material_sources();
  const auto destinations = candidate_material_destinations();
  for (std::size_t index = 0U; index < sources.size(); ++index) {
    const ConstFieldView source = sources[index];
    const FieldView destination = destinations[index];
    for (std::uint8_t component = 0U; component < source.components;
         ++component)
      for (std::int32_t z = 0; z < cells.z; ++z)
        for (std::int32_t y = 0; y < cells.y; ++y)
          for (std::int32_t x = 0; x < cells.x; ++x)
            destination.unchecked({x, y, z}, component) =
                source.unchecked({x, y, z}, component);
  }
}

bool ProductDriver::Impl::Trial::same_pressure_reference(const PressureReferenceCertificate& left, const PressureReferenceCertificate& right) noexcept {
  return left.plan == right.plan &&
         left.predictor == right.predictor &&
         left.thermodynamics == right.thermodynamics &&
         left.closure == right.closure && left.time == right.time &&
         left.pressure_reference == right.pressure_reference &&
         left.kind == right.kind;
}

bool ProductDriver::Impl::Trial::same_pressure_reference_semantics(const PressureReferenceCertificate& left, const PressureReferenceCertificate& right) noexcept {
  return left.valid() && right.valid() && left.plan == right.plan &&
         left.predictor == right.predictor &&
         left.thermodynamics == right.thermodynamics &&
         left.closure == right.closure && left.time == right.time &&
         left.kind == right.kind;
}

bool ProductDriver::Impl::Trial::candidate_reference_transition_valid(const PressureEnergyCandidateArtifacts& candidate) noexcept {
  if (pressure_reference_kind ==
      PressureReferenceKind::boundary_absolute)
    return !candidate.exact.closed_gauge.valid() &&
           candidate.final_boundary.valid() &&
           product_double_bits(candidate.pressure_reference) ==
               product_double_bits(attempt_pressure_reference);
  if (pressure_reference_kind != PressureReferenceKind::closed_mass)
    return false;
  const ClosedGaugeCorrectionCertificate& gauge =
      candidate.exact.closed_gauge;
  return gauge.valid() &&
         gauge.predecessor_pressure_reference ==
             pressure_reference_certificate.pressure_reference &&
         same_pressure_reference_semantics(
             gauge.output_pressure_reference,
             pressure_reference_certificate) &&
         product_double_bits(candidate.pressure_reference) ==
             product_double_bits(gauge.next_pressure_reference);
}

}  // namespace hundun
