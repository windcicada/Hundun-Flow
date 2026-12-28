// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "app_init_gas_detail.hpp"

namespace hundun {

using plan_detail::fill_field;
using plan_detail::kProductBinding;

namespace plan_detail {

void fill_field(FieldView view, Span<const double> components) noexcept {
  for (std::uint8_t component = 0U; component < view.components; ++component)
    for (std::int32_t z = -view.ghosts.z;
         z < view.interior.z + view.ghosts.z; ++z)
      for (std::int32_t y = -view.ghosts.y;
           y < view.interior.y + view.ghosts.y; ++y)
        for (std::int32_t x = -view.ghosts.x;
             x < view.interior.x + view.ghosts.x; ++x)
          view.unchecked({x, y, z}, component) = components.data[component];
}

void fill_field(FieldView view, double value) noexcept {
  for (std::uint8_t component = 0U; component < view.components; ++component)
    for (std::int32_t z = -view.ghosts.z;
         z < view.interior.z + view.ghosts.z; ++z)
      for (std::int32_t y = -view.ghosts.y;
           y < view.interior.y + view.ghosts.y; ++y)
        for (std::int32_t x = -view.ghosts.x;
             x < view.interior.x + view.ghosts.x; ++x)
          view.unchecked({x, y, z}, component) = value;
}

}  // namespace plan_detail

Status ProductDriver::Impl::initialize_common_fields(
    const DriverInitialState& initial, double enthalpy,
    const ThermoState& thermo, const MolecularTransportState& transport,
    double heat_capacity, bool seed_stochastic_fields) noexcept {
  CompiledCasePlan::Impl& product = *plan.implementation_;
  plan_detail::InitialBoxes boxes;
  Status status = boxes.prepare(product, initial);
  if (!status) return status;
  const plan_detail::InitialGas background{initial.temperature, enthalpy, heat_capacity,
                                           thermo, transport, initial.transported_scalars};
  const auto seed = [&](FieldView field, auto property) {
    fill_field(field, property(background));
    boxes.overlay(field, property);
  };
  const std::array<StateRole, 3U> roles{{
      StateRole::accepted_n, StateRole::accepted_n_minus_one,
      StateRole::trial}};
  const std::array<double, 3U> velocity{{
      initial.velocity.x, initial.velocity.y, initial.velocity.z}};
  for (StateRole role : roles) {
    FieldView field;
    if (!(status = product.layers.view(role, product.fields.rho, field))) break;
    seed(field, [&](const auto& g) { return g.thermo.rho; });
    if (!(status = product.layers.view(role, product.fields.velocity, field)))
      break;
    fill_field(field, {velocity.data(), velocity.size()});
    boxes.velocity(field);
    if (!(status = product.layers.view(role, product.fields.pressure, field)))
      break;
    fill_field(field, 0.0);
    boxes.gauge(field);
    if (!(status = product.layers.view(role, product.fields.enthalpy, field)))
      break;
    seed(field, [&](const auto& g) { return g.enthalpy; });
    if (!(status = product.layers.view(role, product.fields.temperature,
                                       field)))
      break;
    seed(field, [&](const auto& g) { return g.temperature; });
    for (std::size_t index = 0U; index < product.fields.scalars.size(); ++index) {
      if (!(status = product.layers.view(role, product.fields.scalars[index],
                                         field)))
        break;
      seed(field, [&](const auto& g) { return g.scalars.data[index]; });
    }
    if (status) {
      status = product.layers.view(
          role, product.fields.enthalpy_nonadvective_rate, field);
      if (status) fill_field(field, 0.0);
    }
    for (std::size_t index = 0U;
         index < product.fields.scalar_nonadvective_rates.size() && status;
         ++index) {
      status = product.layers.view(
          role, product.fields.scalar_nonadvective_rates[index], field);
      if (status) fill_field(field, 0.0);
    }
    if (status && product.esf.enabled() && seed_stochastic_fields) {
      std::array<FieldView, esf::maximum_fields> ensemble{};
      std::vector<ConstFieldView> mean_species;
      for (std::size_t s = 0; s < product.fields.scalars.size() && status;
           ++s) {
        if (product.fields.scalar_roles[s] != TransportedScalarRole::species)
          continue;
        ConstFieldView value;
        status = product.layers.view(role, product.fields.scalars[s], value);
        if (status)
          mean_species.push_back(value);
      }
      ConstFieldView mean_h;
      if (status)
        status = product.layers.view(role, product.fields.enthalpy, mean_h);
      for (std::size_t f = 0; f < product.fields.esf_fields.size() && status;
           ++f)
        status = product.layers.view(role, product.fields.esf_fields[f],
                                     ensemble[f]);
      if (status)
        status = product.esf.initialize(
            {ensemble.data(), product.fields.esf_fields.size()},
            {mean_species.data(), mean_species.size()}, mean_h,
            product.reaction, product.thermodynamics,
            initial.pressure_reference);
      if (status)
        status = product.layers.view(role, product.fields.esf_auxiliary, field);
      if (status)
        status = product.esf.capture_auxiliary(
            {ensemble.data(), product.fields.esf_fields.size()}, field);
      if (status)
        status = product.layers.view(role, product.fields.esf_transport, field);
      const std::array<double, detail::ProductEsf::transport_components> transport_values{
          transport.conductivity / heat_capacity, 0.0, transport.viscosity, 0.0};
      if (status)
        fill_field(field, {transport_values.data(), transport_values.size()});
    }
    if (!status) break;
  }
  const auto bind_runtime = [&](FieldId id, FieldView& field) {
    Status viewed = product.layers.revise_runtime(
        FieldLifetime::persistent_workspace, id);
    if (viewed)
      viewed = product.layers.runtime_view(
          FieldLifetime::persistent_workspace, id, field);
    return viewed;
  };
  const auto fill_runtime = [&](FieldId id, double value) {
    FieldView field;
    auto viewed = bind_runtime(id, field);
    if (viewed) fill_field(field, value);
    return viewed;
  };
  const auto seed_runtime = [&](FieldId id, auto property) {
    FieldView field;
    auto viewed = bind_runtime(id, field);
    if (viewed) seed(field, property);
    return viewed;
  };
  if (status)
    status = seed_runtime(product.fields.molecular_viscosity,
                          [](const auto& g) { return g.transport.viscosity; });
  if (status)
    status = seed_runtime(product.fields.effective_viscosity,
                          [](const auto& g) { return g.transport.viscosity; });
  if (status)
    status = seed_runtime(product.fields.compressibility,
                          [](const auto& g) { return g.thermo.drho_dp_hY; });
  if (status)
    status = seed_runtime(product.fields.enthalpy_compressibility,
                          [](const auto& g) { return g.thermo.drho_dh_pY; });
  if (status)
    status = seed_runtime(product.fields.thermal_conductivity,
                          [](const auto& g) { return g.transport.conductivity; });
  if (status)
    status = seed_runtime(product.fields.heat_capacity,
                          [](const auto& g) { return g.heat_capacity; });
  if (status)
    status = seed_runtime(product.fields.enthalpy_diffusivity,
                          [](const auto& g) { return g.diffusivity(); });
  if (status) status = fill_runtime(product.fields.predictor_density, 0.0);
  if (status)
    status = fill_runtime(product.fields.predictor_accepted_advection, 0.0);
  if (status)
    status = fill_runtime(product.fields.predictor_previous_advection, 0.0);
  if (status)
    status = fill_runtime(product.fields.predictor_low_bundle, 0.0);
  if (status) status = seed_runtime(product.fields.eos_density,
                          [](const auto& g) { return g.thermo.rho; });
  if (status) status = fill_runtime(product.fields.scalar_diffusivity, 0.0);
  if (status) status = fill_runtime(product.fields.pressure_diagonal, 0.0);
  if (status) status = fill_runtime(product.fields.pressure_rhs, 0.0);
  if (status) status = fill_runtime(product.fields.pressure_correction, 0.0);
  if (status)
    status = fill_runtime(product.fields.pressure_energy_c_h, 0.0);
  if (status)
    status = fill_runtime(product.fields.pressure_energy_c_h_row_scale, 0.0);
  if (status)
    status = fill_runtime(product.fields.pressure_energy_e_p, 0.0);
  if (status)
    status = fill_runtime(product.fields.pressure_energy_e_h, 0.0);
  if (status)
    status = fill_runtime(
        product.fields.pressure_energy_continuity_residual, 0.0);
  if (status)
    status = fill_runtime(product.fields.pressure_energy_energy_residual, 0.0);
  if (status)
    status = fill_runtime(product.fields.enthalpy_correction, 0.0);
  if (status)
    status = fill_runtime(
        product.fields.pressure_energy_delta_temperature, 0.0);
  if (status) {
    FieldView pressure;
    status=bind_runtime(product.fields.pressure_energy_candidate_pressure,pressure);
    if(status) {
      fill_field(pressure,0.);
      boxes.gauge(pressure);
    }
  }
  if (status)
    status = fill_runtime(
        product.fields.pressure_energy_candidate_pressure_correction, 0.0);
  if (status)
    status = seed_runtime(product.fields.pressure_energy_candidate_enthalpy,
                          [](const auto& g) { return g.enthalpy; });
  if (status)
    status = seed_runtime(product.fields.pressure_energy_candidate_density,
                          [](const auto& g) { return g.thermo.rho; });
  if (status)
    status = seed_runtime(product.fields.pressure_energy_candidate_temperature,
                          [](const auto& g) { return g.thermo.temperature; });
  if (status)
    status = seed_runtime(product.fields.pressure_energy_candidate_molecular_viscosity,
                          [](const auto& g) { return g.transport.viscosity; });
  if (status)
    status = seed_runtime(product.fields.pressure_energy_candidate_effective_viscosity,
                          [](const auto& g) { return g.transport.viscosity; });
  if (status)
    status = seed_runtime(product.fields.pressure_energy_candidate_compressibility,
                          [](const auto& g) { return g.thermo.drho_dp_hY; });
  if (status)
    status = seed_runtime(product.fields.pressure_energy_candidate_enthalpy_compressibility,
                          [](const auto& g) { return g.thermo.drho_dh_pY; });
  if (status)
    status = seed_runtime(product.fields.pressure_energy_candidate_thermal_conductivity,
                          [](const auto& g) { return g.transport.conductivity; });
  if (status)
    status = seed_runtime(product.fields.pressure_energy_candidate_heat_capacity,
                          [](const auto& g) { return g.heat_capacity; });
  if (status)
    status = seed_runtime(product.fields.pressure_energy_candidate_enthalpy_diffusivity,
                          [](const auto& g) { return g.diffusivity(); });
  std::size_t candidate_species_index = 0U;
  for (std::size_t scalar = 0U;
       scalar < product.fields.scalars.size() && status; ++scalar) {
    if (product.fields.scalar_roles[scalar] !=
        TransportedScalarRole::species)
      continue;
    if (candidate_species_index >=
        product.fields.pressure_energy_candidate_species.size()) {
      status = {StatusCode::invalid_plan, kProductBinding};
      break;
    }
    status = seed_runtime(
        product.fields.pressure_energy_candidate_species[candidate_species_index++],
        [&](const auto& g) { return g.scalars.data[scalar]; });
  }
  if (status && candidate_species_index !=
                    product.fields.pressure_energy_candidate_species.size())
    status = {StatusCode::invalid_plan, kProductBinding};
  if (status)
    status = fill_runtime(product.fields.schur_continuity_response, 0.0);
  if (status)
    status = fill_runtime(product.fields.schur_eliminated_enthalpy, 0.0);
  if (status)
    status = fill_runtime(product.fields.schur_energy_response, 0.0);
  FieldView vector_field;
  const std::array<double, 3U> zero_vector{{0.0, 0.0, 0.0}};
  const std::array<double, 3U> unit_vector{{1.0, 1.0, 1.0}};
  const auto vector_runtime_view_for_write = [&](FieldId id, FieldView& out) {
    Status revised = product.layers.revise_runtime(
        FieldLifetime::persistent_workspace, id);
    return revised ? product.layers.runtime_view(
                         FieldLifetime::persistent_workspace, id, out)
                   : revised;
  };
  if (status) {
    status = vector_runtime_view_for_write(product.fields.momentum_diagonal,
                                           vector_field);
    if (status)
      fill_field(vector_field, {unit_vector.data(), unit_vector.size()});
  }
  if (status) {
    status = vector_runtime_view_for_write(product.fields.momentum_rhs,
                                           vector_field);
    if (status)
      fill_field(vector_field, {zero_vector.data(), zero_vector.size()});
  }
  if (status) {
    status = vector_runtime_view_for_write(product.fields.momentum_residual,
                                           vector_field);
    if (status)
      fill_field(vector_field, {zero_vector.data(), zero_vector.size()});
  }
  if (status) {
    status = vector_runtime_view_for_write(product.fields.r_au, vector_field);
    if (status)
      fill_field(vector_field, {unit_vector.data(), unit_vector.size()});
  }
  if (status) {
    status = vector_runtime_view_for_write(product.fields.h_by_a,
                                           vector_field);
    if (status) {
      fill_field(vector_field,{velocity.data(),velocity.size()});
      boxes.velocity(vector_field);
    }
  }
  if (status) {
    status = vector_runtime_view_for_write(product.fields.pressure_gradient,
                                           vector_field);
    if (status)
      fill_field(vector_field, {zero_vector.data(), zero_vector.size()});
  }
  if (status) {
    status = vector_runtime_view_for_write(
        product.fields.pressure_energy_candidate_velocity, vector_field);
    if (status) {
      fill_field(vector_field,{velocity.data(),velocity.size()});
      boxes.velocity(vector_field);
    }
  }
  if (status) {
    status = vector_runtime_view_for_write(
        product.fields.pressure_energy_candidate_velocity_gradient,
        vector_field);
    if (status) {
      const std::array<double, 9U> zero_gradient{};
      fill_field(vector_field,
                 {zero_gradient.data(), zero_gradient.size()});
    }
  }
  if (status) {
    status = vector_runtime_view_for_write(product.fields.velocity_gradient,
                                           vector_field);
    if (status) {
      const std::array<double, 9U> zero_gradient{};
      fill_field(vector_field, {zero_gradient.data(), zero_gradient.size()});
    }
  }
  return boxes.valid ? status : detail::kInitialGasField;
}

BoundaryResolvedValues ProductDriver::Impl::resolved_boundary_values() const noexcept {
  return {{boundary_scalars.data(), boundary_scalars.size()},
          {boundary_vectors.data(), boundary_vectors.size()},
          {boundary_normal_gradients.data(),
           boundary_normal_gradients.size()}};
}

}  // namespace hundun
