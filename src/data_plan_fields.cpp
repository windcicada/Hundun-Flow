// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "data_driver_detail.hpp"
#include "pdf_count_detail.hpp"

namespace hundun {

using plan_detail::ProductFields;
using plan_detail::kProductRegistration;
using plan_detail::register_fields;
using plan_detail::state_field;

namespace {

Status require(FieldRegistry& registry, const char* name,
               std::uint8_t components, std::uint8_t ghosts,
               FieldId& field) noexcept {
  return registry.require_field(name, components, ghosts, field);
}

}  // namespace

namespace plan_detail {

Status register_fields(FieldRegistry& registry, ProductFields& fields,
                       const ValidatedModel& model, std::uint8_t ghosts,
                       const LinearWorkspaceRequirements& krylov,
                       const LinearWorkspaceRequirements& auxiliary_krylov,
                       const MgWorkspaceRequirements& mg) {
  Status status = require(registry, "rho", 1U, ghosts, fields.rho);
  if (status) status = require(registry, "U", 3U, ghosts, fields.velocity);
  if (status) status = require(registry, "pi", 1U, ghosts, fields.pressure);
  if (status) status = require(registry, "h", 1U, ghosts, fields.enthalpy);
  if (status)
    status = require(registry, "T", 1U, ghosts, fields.temperature);
  if (status)
    status = require(registry, "mu", 1U, ghosts,
                     fields.molecular_viscosity);
  if (status)
    status = require(registry, "mu_eff", 1U, ghosts,
                     fields.effective_viscosity);
  if (status)
    status = require(registry, "drho_dp_hY", 1U, ghosts,
                     fields.compressibility);
  if (status)
    status = require(registry, "drho_dh_pY", 1U, ghosts,
                     fields.enthalpy_compressibility);
  if (status)
    status = require(registry, "grad_U", 9U, ghosts,
                     fields.velocity_gradient);
  if (status)
    status = require(registry, "lambda", 1U, ghosts,
                     fields.thermal_conductivity);
  if (status && model.turbulent_prandtl)
    status = require(registry, "lambda_molecular", 1U, 0U,
                     fields.molecular_conductivity.emplace());
  if (status)
    status = require(registry, "cp", 1U, ghosts, fields.heat_capacity);
  if (status)
    status = require(registry, "lambda_over_cp", 1U, ghosts,
                     fields.enthalpy_diffusivity);
  if (status)
    status = require(registry, "momentum_diagonal", 3U, 0U,
                     fields.momentum_diagonal);
  if (status)
    status = require(registry, "momentum_rhs", 3U, 0U,
                     fields.momentum_rhs);
  if (status)
    status = require(registry, "momentum_residual", 3U, 0U,
                     fields.momentum_residual);
  if (status)
    status = require(registry, "pressure_diagonal", 1U, 0U,
                     fields.pressure_diagonal);
  if (status)
    status = require(registry, "pressure_rhs", 1U, 0U,
                     fields.pressure_rhs);
  if (status)
    status = require(registry, "delta_pi", 1U, ghosts,
                     fields.pressure_correction);
  if (status) status = require(registry, "rAU", 3U, 1U, fields.r_au);
  if (status) status = require(registry, "HbyA", 3U, ghosts, fields.h_by_a);
  if (status)
    status = require(registry, "grad_delta_pi", 3U, 1U,
                     fields.pressure_gradient);
  if (status)
    status = require(registry, "predictor_rho_star", 1U, 0U,
                     fields.predictor_density);
  if (status)
    status = require(registry, "predictor_advection_n", 1U, 0U,
                     fields.predictor_accepted_advection);
  if (status)
    status = require(registry, "predictor_advection_nm1", 1U, 0U,
                     fields.predictor_previous_advection);
  if (status && model.transported_scalars.size() > kTransportedScalarLimit)
    status = {StatusCode::invalid_case, kProductRegistration};
  if (status)
    status = require(
        registry, "predictor_low_bundle",
        static_cast<std::uint8_t>(2U + model.transported_scalars.size()),
        ghosts, fields.predictor_low_bundle);
  if (status)
    status = require(registry, "terminal_eos_rho", 1U, 0U,
                     fields.eos_density);
  if (status)
    status = require(registry, "rhs_nonadv_h", 1U, 0U,
                     fields.enthalpy_nonadvective_rate);
  if (status)
    status = require(registry, "scalar_mass_diffusivity", 1U, 1U,
                     fields.scalar_diffusivity);
  if (status)
    status = require(registry, "pressure_energy_C_h", 1U, 0U,
                     fields.pressure_energy_c_h);
  if (status)
    status = require(registry, "pressure_energy_C_h_row_scale", 1U, 0U,
                     fields.pressure_energy_c_h_row_scale);
  if (status)
    status = require(registry, "pressure_energy_E_p", 1U, 0U,
                     fields.pressure_energy_e_p);
  if (status)
    status = require(registry, "pressure_energy_E_h", 1U, 0U,
                     fields.pressure_energy_e_h);
  if (status)
    status = require(registry, "pressure_energy_R_C", 1U, 0U,
                     fields.pressure_energy_continuity_residual);
  if (status)
    status = require(registry, "pressure_energy_R_E", 1U, 0U,
                     fields.pressure_energy_energy_residual);
  if (status)
    status = require(registry, "delta_h", 1U, 0U,
                     fields.enthalpy_correction);
  if (status)
    status = require(registry, "pressure_energy_delta_T", 1U, 1U,
                     fields.pressure_energy_delta_temperature);
  if (status)
    status = require(registry, "pressure_energy_candidate_pi", 1U, ghosts,
                     fields.pressure_energy_candidate_pressure);
  if (status)
    status = require(registry, "pressure_energy_candidate_delta_pi", 1U,
                     ghosts,
                     fields.pressure_energy_candidate_pressure_correction);
  if (status)
    status = require(registry, "pressure_energy_candidate_h", 1U, ghosts,
                     fields.pressure_energy_candidate_enthalpy);
  if (status)
    status = require(registry, "pressure_energy_candidate_rho", 1U, ghosts,
                     fields.pressure_energy_candidate_density);
  if (status)
    status = require(registry, "pressure_energy_candidate_T", 1U, ghosts,
                     fields.pressure_energy_candidate_temperature);
  if (status)
    status = require(registry, "pressure_energy_candidate_U", 3U, ghosts,
                     fields.pressure_energy_candidate_velocity);
  if (status)
    status = require(registry, "pressure_energy_candidate_mu", 1U, ghosts,
                     fields.pressure_energy_candidate_molecular_viscosity);
  if (status)
    status = require(registry, "pressure_energy_candidate_mu_eff", 1U, ghosts,
                     fields.pressure_energy_candidate_effective_viscosity);
  if (status)
    status = require(registry, "pressure_energy_candidate_grad_U", 9U, ghosts,
                     fields.pressure_energy_candidate_velocity_gradient);
  if (status)
    status = require(registry, "pressure_energy_candidate_drho_dp_hY", 1U,
                     ghosts,
                     fields.pressure_energy_candidate_compressibility);
  if (status)
    status = require(
        registry, "pressure_energy_candidate_drho_dh_pY", 1U, ghosts,
        fields.pressure_energy_candidate_enthalpy_compressibility);
  if (status)
    status = require(registry, "pressure_energy_candidate_lambda", 1U, ghosts,
                     fields.pressure_energy_candidate_thermal_conductivity);
  if (status)
    status = require(registry, "pressure_energy_candidate_cp", 1U, ghosts,
                     fields.pressure_energy_candidate_heat_capacity);
  if (status)
    status = require(registry, "pressure_energy_candidate_lambda_over_cp", 1U,
                     ghosts,
                     fields.pressure_energy_candidate_enthalpy_diffusivity);
  if (status)
    status = require(registry,
                     "pressure_energy_schur_continuity_response", 1U, 0U,
                     fields.schur_continuity_response);
  if (status)
    status = require(registry, "pressure_energy_schur_eliminated_h", 1U, 2U,
                     fields.schur_eliminated_enthalpy);
  if (status)
    status = require(registry, "pressure_energy_schur_energy_response", 1U,
                     0U, fields.schur_energy_response);
  if (status)
    status = require(
        registry, "krylov_vectors",
        std::max(krylov.vector_slots, auxiliary_krylov.vector_slots),
        std::max(krylov.ghost_width, auxiliary_krylov.ghost_width),
        fields.krylov_vectors);
  if (status)
    status = require(registry, "krylov_scalars", 1U, 0U,
                     fields.krylov_scalars);
  if (status)
    // The linear bundle already contains every level's padded ghost cells.
    // Level views (and their halo contracts) still have their own ghost width.
    status = require(registry, "mg_arena", 1U, 0U, fields.mg_arena);
  if (!status) return status;
  try {
    fields.scalars.reserve(model.transported_scalars.size());
    fields.pressure_energy_candidate_species.reserve(
        model.transported_scalars.size());
    fields.scalar_nonadvective_rates.reserve(
        model.transported_scalars.size());
    fields.scalar_roles.reserve(model.transported_scalars.size());
    fields.scalar_bindings.reserve(model.transported_scalars.size());
    std::size_t species_slot = 0U, passive_slot = 0U;
    for (const TransportedScalarSpec& scalar : model.transported_scalars) {
      FieldId id = 0U;
      status = registry.require_field(scalar.stable_name, 1U, ghosts, id);
      if (!status) return status;
      fields.scalars.push_back(id);
      fields.scalar_roles.push_back(scalar.role);
      fields.scalar_bindings.push_back({id, scalar.role,
          scalar.role == TransportedScalarRole::species ? species_slot++ : passive_slot++,
          fields.scalars.size() - 1U});
      if (scalar.role == TransportedScalarRole::species) {
        FieldId candidate_species = 0U;
        const std::string candidate_name =
            "pressure_energy_candidate_" + scalar.stable_name;
        status = registry.require_field(candidate_name, 1U, ghosts,
                                        candidate_species);
        if (!status) return status;
        fields.pressure_energy_candidate_species.push_back(
            candidate_species);
        // A transported species can receive parcel mass without chemistry.
        fields.species_conserved.push_back(id);
        if (model.reaction.mode != ReactionMode::none) {
          FieldId source{};
          status = registry.require_field("chemical_source_" + scalar.stable_name, 1U, 0U, source);
          if (!status) return status;
          fields.reaction_sources.push_back(source);
        }
        if (model.spray) {
          FieldId source{}, total{};
          status = registry.require_field("parcel_source_" + scalar.stable_name,
                                          1U, 0U, source);
          if (status)
            status = registry.require_field(
                "current_source_" + scalar.stable_name, 1U, 0U, total);
          if (!status)
            return status;
          fields.coupled_species_sources.push_back(source);
          fields.coupled_total_species_sources.push_back(total);
        }
      }
      FieldId rate = 0U;
      const std::string rate_name = "rhs_nonadv_" + scalar.stable_name;
      status = registry.require_field(rate_name, 1U, 0U, rate);
      if (!status) return status;
      fields.scalar_nonadvective_rates.push_back(rate);
    }
  } catch (const std::bad_alloc&) {
    return {StatusCode::allocation_failure, kProductRegistration};
  }
  if (model.reaction.esf.has_value() || detail::split_pasr(model)) {
    const auto count = model.reaction.esf ? model.reaction.esf->fields : 1U;
    const auto components = model.thermophysics.species.size() + 1U;
    if (components > UINT8_MAX || count > esf::maximum_fields)
      return {StatusCode::invalid_plan, kProductRegistration};
    fields.esf_components = static_cast<std::uint8_t>(components);
    for (std::size_t f = 0; f < count; ++f) {
      FieldId id{};
      status = registry.require_field("esf_" + std::to_string(f),
                                      fields.esf_components, ghosts, id);
      if (!status)
        return status;
      fields.esf_fields.push_back(id);
    }
    status =
        require(registry, "esf_transport", detail::ProductEsf::transport_components,
                ghosts, fields.esf_transport);
    if (!status)
      return status;
    status = require(registry, "esf_mean", fields.esf_components, ghosts,
                     fields.esf_mean);
    if (status)
      status = require(registry, "esf_old", fields.esf_components, ghosts,
                       fields.esf_old);
    if (status)
      status = require(registry, "esf_iter", fields.esf_components, ghosts,
                       fields.esf_iter);
    for (std::size_t c = 0; c < components - 1 && status; ++c) {
      FieldId source{}, sink{};
      status = registry.require_field("esf_rhs_" + std::to_string(c), 1U, 0U,
                                      source);
      if (status)
        status = registry.require_field("esf_sink_" + std::to_string(c), 1U,
                                        0U, sink);
      if (status) {
        fields.esf_transport_sources.push_back(source);
        fields.esf_transport_sinks.push_back(sink);
      }
    }
    if (!status)
      return status;
  }
  if (model.reaction.esf || detail::split_pasr(model) || model.spray) {
    if (status)
      status = require(registry, "coupled_mass_source", 1U, 0U,
                       fields.coupled_mass_source);
    if (status)
      status = require(registry, "coupled_enthalpy_source", 1U, 0U,
                       fields.coupled_enthalpy_source);
    if (!status)
      return status;
  }
  if (model.spray) {
    status = require(registry, "coupled_momentum_source", 3U, 0U,
                     fields.coupled_momentum_source);
    if (!status)
      return status;
  }
  if (model.spray && (model.reaction.esf || detail::split_pasr(model))) {
    const auto scalar = [&](const std::string &name, std::uint8_t components,
                            std::uint8_t width, FieldId &id) {
      return require(registry, name.c_str(), components, width, id);
    };
    status = scalar("post_source_density", 1, 0, fields.post_density);
    if (status)
      status = scalar("post_source_h", 1, ghosts, fields.post_enthalpy);
    if (status)
      status =
          scalar("post_source_h_diffusion", 1, 0, fields.post_enthalpy_rate);
    if (status)
      status =
          scalar("post_source_transport", detail::ProductEsf::transport_components,
                 ghosts, fields.post_transport);
    if (status)
      status =
          scalar("post_source_diffusivity", 1, ghosts, fields.post_diffusivity);
    for (std::size_t i = 0; i < fields.scalars.size() && status; ++i) {
      FieldId value{}, rate{};
      status =
          scalar("post_source_scalar_" + std::to_string(i), 1, ghosts, value);
      if (status)
        status = scalar("post_source_scalar_diffusion_" + std::to_string(i), 1,
                        0, rate);
      fields.post_scalars.push_back(value);
      fields.post_scalar_rates.push_back(rate);
    }
    for (std::size_t f = 0; f < fields.esf_fields.size() && status; ++f) {
      FieldId field{};
      status = scalar("post_source_esf_" + std::to_string(f),
                      fields.esf_components, ghosts, field);
      fields.post_esf_fields.push_back(field);
    }
    if (!status)
      return status;
  }
  if (model.reaction.esf || detail::split_pasr(model)) {
    status = require(registry, "esf_auxiliary", fields.esf_components, 0,
                     fields.esf_auxiliary);
    if (!status) return status;
  }
  (void)mg;
  return {};
}

bool state_field(FieldId field, const ProductFields& fields) noexcept {
  if (field == fields.rho || field == fields.velocity ||
      field == fields.pressure || field == fields.enthalpy ||
      field == fields.temperature ||
      field == fields.enthalpy_nonadvective_rate) {
    return true;
  }
  if (!fields.esf_fields.empty() &&
      (field == fields.esf_transport || field == fields.esf_auxiliary ||
       std::find(fields.esf_fields.begin(), fields.esf_fields.end(), field) !=
           fields.esf_fields.end()))
    return true;
  return std::find(fields.scalars.begin(), fields.scalars.end(), field) !=
             fields.scalars.end() ||
         std::find(fields.scalar_nonadvective_rates.begin(),
                   fields.scalar_nonadvective_rates.end(), field) !=
             fields.scalar_nonadvective_rates.end();
}

}  // namespace plan_detail

}  // namespace hundun
