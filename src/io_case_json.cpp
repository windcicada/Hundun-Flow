// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "turb_model_detail.hpp"
#include "bc_swirl_detail.hpp"
#include "io_case_json_detail.hpp"
#include "chem_control_detail.hpp"
#include "app_spray_detail.hpp"
#include "pdf_mix_registry_detail.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <unordered_set>
#include <utility>
#include <vector>

namespace hundun::case_input {

bool object_has_exact_keys(yyjson_val* object,
                           std::initializer_list<std::string_view> required) {
  if (!yyjson_is_obj(object) || yyjson_obj_size(object) != required.size()) {
    return false;
  }
  for (const std::string_view key : required) {
    if (yyjson_obj_getn(object, key.data(), key.size()) == nullptr) {
      return false;
    }
  }
  return true;
}

bool root_has_case_keys(yyjson_val* root) {
  if (!yyjson_is_obj(root)) {
    return false;
  }
  constexpr std::array<std::string_view, 10U> required{
      "schema_version", "units", "mesh", "flow", "solver", "boundaries",
      "schemes", "time", "transported_scalars", "thermophysics"};
  for (const std::string_view key : required) {
    if (yyjson_obj_getn(root, key.data(), key.size()) == nullptr) {
      return false;
    }
  }
  const bool has_turbulence = yyjson_obj_get(root, "turbulence") != nullptr;
  return yyjson_obj_size(root) ==
         required.size() + (has_turbulence ? 1U : 0U) +
              (yyjson_obj_get(root, "patch_inlets") != nullptr ? 1U : 0U) +
             (yyjson_obj_get(root, "reaction") != nullptr ? 1U : 0U) +
             (yyjson_obj_get(root, "spray") != nullptr ? 1U : 0U);
}

bool parse_immersed_fluid_side(std::string_view value,
                               ImmersedFluidSide& out) noexcept {
  if (value == "outside") {
    out = ImmersedFluidSide::outside;
    return true;
  }
  if (value == "inside") {
    out = ImmersedFluidSide::inside;
    return true;
  }
  return false;
}

bool parse_ibm_reconstruction_policy(
    std::string_view value, IbmReconstructionPolicy& out) noexcept {
  if (value == "strict_quadratic") {
    out = IbmReconstructionPolicy::strict_quadratic;
    return true;
  }
  if (value == "adaptive_order") {
    out = IbmReconstructionPolicy::adaptive_order;
    return true;
  }
  return false;
}

std::optional<std::string_view> string_value(yyjson_val* object,
                                             std::string_view key) {
  yyjson_val* value = yyjson_obj_getn(object, key.data(), key.size());
  if (!yyjson_is_str(value)) {
    return std::nullopt;
  }
  return std::string_view{yyjson_get_str(value), yyjson_get_len(value)};
}

bool equals(std::optional<std::string_view> value,
            std::string_view expected) noexcept {
  return value.has_value() && *value == expected;
}

bool parse_geometry(std::string_view value, GeometryKind& out) noexcept {
  if (value == "uniform") {
    out = GeometryKind::uniform;
    return true;
  }
  if (value == "tensor_stretched") {
    out = GeometryKind::tensor_stretched;
    return true;
  }
  if (format_name(value,"runtime_axes_v1")) {
    out = GeometryKind::runtime_axes_v1;
    return true;
  }
  return false;
}

bool parse_turbulence(std::string_view value, TurbulenceKind& out) noexcept {
  const auto* model = detail::turbulence_model(value);
  if (!model) return false;
  out = model->kind;
  return true;
}

bool turbulence_options(yyjson_val* obj, TurbulenceKind kind,
                        double& smagorinsky, bool allow_wall) noexcept {
  const auto* model = detail::turbulence_model(kind);
  if (!model || (!allow_wall && model->wall != WallTreatmentKind::resolved))
    return false;
  auto* c = obj ? yyjson_obj_get(obj, "coefficient") : nullptr;
  return !c || (kind == TurbulenceKind::smagorinsky &&
                finite_real(c, smagorinsky) && smagorinsky >= 0.);
}

bool parse_time_control(std::string_view value,
                        TimeControlKind& out) noexcept {
  if (value == "fixed") {
    out = TimeControlKind::fixed;
    return true;
  }
  if (value == "adaptive_flow") {
    out = TimeControlKind::adaptive_flow;
    return true;
  }
  if (value == "adaptive_acoustic") {
    out = TimeControlKind::adaptive_acoustic;
    return true;
  }
  return false;
}

bool parse_pressure_reference(std::string_view value,
                              PressureReferenceKind& out) noexcept {
  if (value == "boundary_absolute") {
    out = PressureReferenceKind::boundary_absolute;
    return true;
  }
  if (value == "closed_mass") {
    out = PressureReferenceKind::closed_mass;
    return true;
  }
  return false;
}

bool parse_linear_algorithm(std::string_view value,
                            LinearAlgorithm &out) noexcept {
  if (value == "fgmres") {
    out = LinearAlgorithm::fgmres;
  } else if (value == "pcg") {
    out = LinearAlgorithm::pcg;
  } else if (value == "bicgstab") {
    out = LinearAlgorithm::bicgstab;
  } else {
    return false;
  }
  return true;
}

bool parse_boundary_kind(std::string_view value, BoundaryKind& out) noexcept {
  constexpr std::array<std::pair<std::string_view, BoundaryKind>, 17U> values{{
      {"none", BoundaryKind::none},
      {"velocity_inlet", BoundaryKind::velocity_inlet},
      {"mass_flow_inlet", BoundaryKind::mass_flow_inlet},
      {"static_state_inlet", BoundaryKind::static_state_inlet},
      {"total_state_inlet", BoundaryKind::total_state_inlet},
      {"pressure_outlet", BoundaryKind::pressure_outlet},
      {"zero_gradient_mass_outlet", BoundaryKind::zero_gradient_mass_outlet},
      {"nscbc_inlet", BoundaryKind::nscbc_inlet},
      {"nscbc_outlet", BoundaryKind::nscbc_outlet},
      {"no_slip_wall", BoundaryKind::no_slip_wall},
      {"moving_wall", BoundaryKind::moving_wall},
      {"slip", BoundaryKind::slip},
      {"symmetry", BoundaryKind::symmetry},
      {"periodic", BoundaryKind::periodic},
      {"adiabatic_wall", BoundaryKind::adiabatic_wall},
      {"isothermal_wall", BoundaryKind::isothermal_wall},
      {"heat_flux_wall", BoundaryKind::heat_flux_wall},
  }};
  for (const auto& candidate : values) {
    if (candidate.first == value) {
      out = candidate.second;
      return true;
    }
  }
  return false;
}

bool parse_scalar_boundary_kind(std::string_view value,
                                ScalarBoundaryKind& out) noexcept {
  if (value == "dirichlet") {
    out = ScalarBoundaryKind::dirichlet;
  } else if (value == "normal_flux") {
    out = ScalarBoundaryKind::normal_flux;
  } else if (value == "zero_gradient") {
    out = ScalarBoundaryKind::zero_gradient;
  } else if (value == "convective") {
    out = ScalarBoundaryKind::convective;
  } else {
    return false;
  }
  return true;
}

bool parse_transported_scalar_role(std::string_view value,
                                   TransportedScalarRole& out) noexcept {
  if (value == "species") {
    out = TransportedScalarRole::species;
  } else if (value == "passive_scalar") {
    out = TransportedScalarRole::passive_scalar;
  } else {
    return false;
  }
  return true;
}

bool parse_convection(std::string_view value, ConvectionScheme& out) noexcept {
  if (value == "central2") {
    out = ConvectionScheme::central2;
  } else if (value == "limited_central2") {
    out = ConvectionScheme::limited_central2;
  } else if (value == "tvd2") {
    out = ConvectionScheme::tvd2;
  } else {
    return false;
  }
  return true;
}

bool parse_diffusion(std::string_view value, DiffusionScheme& out) noexcept {
  if (value != "central2") {
    return false;
  }
  out = DiffusionScheme::central2;
  return true;
}

bool parse_time_scheme(std::string_view value, TimeScheme& out) noexcept {
  if (value == "backward_euler") {
    out = TimeScheme::backward_euler;
  } else if (value == "variable_bdf2") {
    out = TimeScheme::variable_bdf2;
  } else if (format_name(value,"cn_be")) {
    out = TimeScheme::cn_be;
  } else {
    return false;
  }
  return true;
}

bool parse_uint32(yyjson_val* value, std::uint32_t& out) noexcept {
  if (!yyjson_is_uint(value)) {
    return false;
  }
  const std::uint64_t parsed = yyjson_get_uint(value);
  if (parsed > std::numeric_limits<std::uint32_t>::max()) {
    return false;
  }
  out = static_cast<std::uint32_t>(parsed);
  return true;
}

bool parse_boundary_face(yyjson_val* value, BoundaryFaceSpec& out) {
  if (!object_has_exact_keys(
          value, {"flow_kind", "thermal_kind", "velocity", "direction",
                  "backflow_velocity", "mass_flow_rate", "pressure",
                  "temperature", "total_pressure", "total_temperature",
                  "backflow_temperature", "heat_flux", "relaxation",
                  "mach_limit", "allow_backflow", "scalars"})) {
    return false;
  }
  const auto flow = string_value(value, "flow_kind");
  const auto thermal = string_value(value, "thermal_kind");
  yyjson_val* allow_backflow = yyjson_obj_get(value, "allow_backflow");
  yyjson_val* scalars = yyjson_obj_get(value, "scalars");
  if (!flow || !thermal || !parse_boundary_kind(*flow, out.flow_kind) ||
      !parse_boundary_kind(*thermal, out.thermal_kind) ||
      !parse_real3(yyjson_obj_get(value, "velocity"), out.velocity) ||
      !parse_real3(yyjson_obj_get(value, "direction"), out.direction) ||
      !parse_real3(yyjson_obj_get(value, "backflow_velocity"),
                   out.backflow_velocity) ||
      !finite_real(yyjson_obj_get(value, "mass_flow_rate"),
                   out.mass_flow_rate) ||
      !finite_real(yyjson_obj_get(value, "pressure"), out.pressure) ||
      !finite_real(yyjson_obj_get(value, "temperature"), out.temperature) ||
      !finite_real(yyjson_obj_get(value, "total_pressure"),
                   out.total_pressure) ||
      !finite_real(yyjson_obj_get(value, "total_temperature"),
                   out.total_temperature) ||
      !finite_real(yyjson_obj_get(value, "backflow_temperature"),
                   out.backflow_temperature) ||
      !finite_real(yyjson_obj_get(value, "heat_flux"), out.heat_flux) ||
      !finite_real(yyjson_obj_get(value, "relaxation"), out.relaxation) ||
      !finite_real(yyjson_obj_get(value, "mach_limit"), out.mach_limit) ||
      !yyjson_is_bool(allow_backflow) || !yyjson_is_arr(scalars) ||
      yyjson_arr_size(scalars) > kTransportedScalarLimit) {
    return false;
  }
  out.allow_backflow = yyjson_get_bool(allow_backflow);
  out.scalars.reserve(yyjson_arr_size(scalars));
  std::size_t index = 0U;
  std::size_t maximum = 0U;
  yyjson_val* scalar_value = nullptr;
  yyjson_arr_foreach(scalars, index, maximum, scalar_value) {
    if (!object_has_exact_keys(
            scalar_value,
            {"stable_name", "kind", "value", "backflow_kind",
             "backflow_value"})) {
      return false;
    }
    const auto name = string_value(scalar_value, "stable_name");
    const auto kind = string_value(scalar_value, "kind");
    const auto backflow_kind = string_value(scalar_value, "backflow_kind");
    ScalarBoundarySpec scalar;
    if (!name || !kind || !backflow_kind || !valid_name(*name) ||
        !parse_scalar_boundary_kind(*kind, scalar.kind) ||
        !finite_real(yyjson_obj_get(scalar_value, "value"), scalar.value) ||
        !parse_scalar_boundary_kind(*backflow_kind, scalar.backflow_kind) ||
        !finite_real(yyjson_obj_get(scalar_value, "backflow_value"),
                     scalar.backflow_value)) {
      return false;
    }
    scalar.stable_name.assign(name->data(), name->size());
    out.scalars.push_back(std::move(scalar));
  }
  return valid_boundary(out);
}

bool parse_solver_controls(yyjson_val* value, SolverSpec& out) noexcept {
  yyjson_val* pressure = yyjson_obj_get(value, "pressure_linear");
  yyjson_val* terminal = yyjson_obj_get(value, "terminal_tolerances");
  const bool has_algorithm = yyjson_obj_get(pressure, "algorithm") != nullptr;
  const bool pressure_keys =
      yyjson_is_obj(pressure) &&
      yyjson_obj_size(pressure) == 5U + (has_algorithm ? 1U : 0U) &&
      yyjson_obj_get(pressure, "absolute_tolerance") != nullptr &&
      yyjson_obj_get(pressure, "relative_tolerance") != nullptr &&
      yyjson_obj_get(pressure, "maximum_iterations") != nullptr &&
      yyjson_obj_get(pressure, "true_residual_interval") != nullptr &&
      yyjson_obj_get(pressure, "krylov_restart") != nullptr &&
      (!has_algorithm || yyjson_is_str(yyjson_obj_get(pressure, "algorithm")));
  if (!pressure_keys ||
      !object_has_exact_keys(terminal,
                             {"eos", "continuity", "closed_mass", "gauge"})) {
    return false;
  }
  if (auto* outer = yyjson_obj_get(value, "reference_outer_iterations")) {
    if (!yyjson_is_uint(outer) || yyjson_get_uint(outer) > 64U) return false;
    out.reference_outer_iterations = static_cast<std::uint32_t>(yyjson_get_uint(outer));
  }
  if (auto* stopping = yyjson_obj_get(value, "cold_stopping")) {
    out.cold_stopping.emplace();
    auto& spec = *out.cold_stopping;
    if (!object_has_exact_keys(stopping,
          {"reference_time", "momentum", "enthalpy", "species"}) ||
        !finite_real(yyjson_obj_get(stopping, "reference_time"), spec.reference_time) ||
        !finite_real(yyjson_obj_get(stopping, "momentum"), spec.momentum) ||
        !finite_real(yyjson_obj_get(stopping, "enthalpy"), spec.enthalpy) ||
        !finite_real(yyjson_obj_get(stopping, "species"), spec.species) || !spec.valid())
      return false;
  }
  const auto algorithm = string_value(pressure, "algorithm");
  if (has_algorithm &&
      (!algorithm.has_value() ||
       !parse_linear_algorithm(*algorithm, out.pressure.algorithm))) {
    return false;
  }
  out.pressure.mg_correction_scaling =
      out.pressure.algorithm != LinearAlgorithm::fgmres
          ? MgCorrectionScaling::unit_linear
          : MgCorrectionScaling::residual_minimizing;
  return finite_real(yyjson_obj_get(pressure, "absolute_tolerance"),
                     out.pressure.absolute_tolerance) &&
         finite_real(yyjson_obj_get(pressure, "relative_tolerance"),
                     out.pressure.relative_tolerance) &&
         parse_uint32(yyjson_obj_get(pressure, "maximum_iterations"),
                      out.pressure.maximum_iterations) &&
         parse_uint32(yyjson_obj_get(pressure, "true_residual_interval"),
                      out.pressure.true_residual_interval) &&
         parse_uint32(yyjson_obj_get(pressure, "krylov_restart"),
                      out.pressure.krylov_restart) &&
         finite_real(yyjson_obj_get(terminal, "eos"), out.terminal.eos) &&
         finite_real(yyjson_obj_get(terminal, "continuity"),
                     out.terminal.continuity) &&
         finite_real(yyjson_obj_get(terminal, "closed_mass"),
                     out.terminal.closed_mass) &&
         finite_real(yyjson_obj_get(terminal, "gauge"),
                     out.terminal.gauge) &&
         valid_solver(out);
}

bool parse_schemes_object(yyjson_val* value, SchemeSpec& out) noexcept {
  if (!object_has_exact_keys(
          value, {"momentum", "enthalpy", "species", "passive_scalar",
                  "diffusion", "limiter"})) {
    return false;
  }
  const auto momentum = string_value(value, "momentum");
  const auto enthalpy = string_value(value, "enthalpy");
  const auto species = string_value(value, "species");
  const auto passive = string_value(value, "passive_scalar");
  const auto diffusion = string_value(value, "diffusion");
  return momentum && enthalpy && species && passive && diffusion &&
         parse_convection(*momentum, out.momentum) &&
         parse_convection(*enthalpy, out.enthalpy) &&
         parse_convection(*species, out.species) &&
         parse_convection(*passive, out.passive_scalar) &&
         parse_diffusion(*diffusion, out.diffusion) &&
         finite_real(yyjson_obj_get(value, "limiter"), out.limiter) &&
         valid_schemes(out);
}

bool parse_time_object(yyjson_val* value, TimeControlSpec& out) noexcept {
  if (!yyjson_is_obj(value)) return false;
  constexpr std::array<std::string_view, 15U> required{
      "control", "scheme", "initial_dt", "minimum_dt", "maximum_dt",
      "convective_cfl", "viscous_cfl", "thermal_cfl", "species_cfl", "acoustic_cfl",
      "maximum_growth", "retry_factor", "maximum_retries", "minimum_bdf_ratio", "maximum_bdf_ratio"};
  // This noexcept parser must also work during allocation-failure recovery.
  // Once every required key is present the size excludes any duplicates or
  // unknown keys, including duplicates of the optional CFL settings.
  for (const auto name : required) {
    if (!yyjson_obj_getn(value, name.data(), name.size())) return false;
  }
  const auto expected = required.size() +
      (yyjson_obj_get(value, "convective_cfl_margin") ? 1U : 0U) +
      (yyjson_obj_get(value, "convective_cfl_definition") ? 1U : 0U);
  if (yyjson_obj_size(value) != expected) return false;
  out.convective_cfl_margin = 0.0;
  if (auto* band = yyjson_obj_get(value,"convective_cfl_margin"))
    if (!finite_real(band,out.convective_cfl_margin)) return false;
  out.convective_cfl_definition = ConvectiveCflDefinition::outgoing_sum;
  if (yyjson_obj_get(value,"convective_cfl_definition")) {
    const auto definition=string_value(value,"convective_cfl_definition");
    if (definition == "directional_max")
      out.convective_cfl_definition=ConvectiveCflDefinition::directional_max;
    else if (definition != "outgoing_sum") return false;
  }
  const auto control = string_value(value, "control");
  const auto scheme = string_value(value, "scheme");
  return control && scheme && parse_time_control(*control, out.control) &&
         parse_time_scheme(*scheme, out.scheme) &&
         finite_real(yyjson_obj_get(value, "initial_dt"), out.initial_dt) &&
         finite_real(yyjson_obj_get(value, "minimum_dt"), out.minimum_dt) &&
         finite_real(yyjson_obj_get(value, "maximum_dt"), out.maximum_dt) &&
         finite_real(yyjson_obj_get(value, "convective_cfl"),
                     out.convective_cfl) &&
         finite_real(yyjson_obj_get(value, "viscous_cfl"), out.viscous_cfl) &&
         finite_real(yyjson_obj_get(value, "thermal_cfl"), out.thermal_cfl) &&
         finite_real(yyjson_obj_get(value, "species_cfl"), out.species_cfl) &&
         finite_real(yyjson_obj_get(value, "acoustic_cfl"), out.acoustic_cfl) &&
         finite_real(yyjson_obj_get(value, "maximum_growth"),
                     out.maximum_growth) &&
         finite_real(yyjson_obj_get(value, "retry_factor"), out.retry_factor) &&
         parse_uint32(yyjson_obj_get(value, "maximum_retries"),
                      out.maximum_retries) &&
         finite_real(yyjson_obj_get(value, "minimum_bdf_ratio"),
                     out.minimum_bdf_ratio) &&
         finite_real(yyjson_obj_get(value, "maximum_bdf_ratio"),
                     out.maximum_bdf_ratio) &&
         valid_time(out);
}

bool parse_esf(yyjson_val* value, EsfSpec& out) {
  // A single thermochemical field selects PaSR before the validated model is
  // built. It never enters the even-field stochastic storage or RNG machinery.
  out.fields = 1;
  if (!value) return true;
  if (!yyjson_is_obj(value)) return false;
  std::size_t known_keys = 0;
  for (const char* key : {"fields", "seed", "initial_species_offsets", "tcr"})
    known_keys += yyjson_obj_get(value, key) != nullptr;
  if (yyjson_obj_size(value) != known_keys) return false;
  if (auto* fields = yyjson_obj_get(value, "fields"))
    if (!parse_uint32(fields, out.fields)) return false;
  auto* seed = yyjson_obj_get(value, "seed");
  auto* offsets = yyjson_obj_get(value, "initial_species_offsets");
  if ((seed && !yyjson_is_uint(seed)) ||
      (offsets && (!yyjson_is_arr(offsets) || yyjson_arr_size(offsets) > 1024))) return false;
  if (seed) out.seed = yyjson_get_uint(seed);
  for (std::size_t i = 0; offsets && i < yyjson_arr_size(offsets); ++i) {
    double v{};
    if (!finite_real(yyjson_arr_get(offsets, i), v)) return false;
    out.initial_species_offsets.push_back(v);
  }
  const auto valid_uncontrolled = [&] {
    return out.fields == 1 ? out.initial_species_offsets.empty()
                           : detail::valid_esf_spec(out);
  };
  auto* tcr = yyjson_obj_get(value, "tcr");
  if (!tcr) return valid_uncontrolled();
  const auto mode = string_value(tcr, "mode");
  if (!mode) return false;
  if (*mode == comb::kIem.control_key) {
    out.tcr.mode = comb::kIem.control;
    return object_has_exact_keys(tcr, {"mode"}) && valid_uncontrolled();
  }
  if (out.fields == 1) return false;
  if (*mode == "shadow") out.tcr.mode = TcrMode::shadow;
  else if (*mode == "experimental") out.tcr.mode = TcrMode::experimental;
  else if (*mode == "validated") out.tcr.mode = TcrMode::validated;
  else return false;
  if (yyjson_obj_get(tcr, "model")) {
    const auto model = string_value(tcr, "model"), fuel = string_value(tcr, "fuel");
    const auto* entry=model ? comb::tcr_by_name(*model) : nullptr;
    if (!entry || entry->history==comb::MixingHistory::root) return false;
    const bool dyn711=entry->history==comb::MixingHistory::window;
    if (!(dyn711 ? object_has_exact_keys(tcr, {"mode", "model", "fuel", "weak_rate_threshold", "mixture_fraction", "oxidizer_oxygen_mass_fraction"})
                  : object_has_exact_keys(tcr, {"mode", "model", "fuel", "weak_rate_threshold"}))) return false;
    if (!fuel ||
        !finite_real(yyjson_obj_get(tcr, "weak_rate_threshold"), out.tcr.weak_rate_threshold)) return false;
    out.tcr.model = entry->model;
    out.tcr.fuel = std::string(*fuel);
    if(dyn711) {
      const auto mixture=string_value(tcr,"mixture_fraction");
      if(!mixture || !finite_real(yyjson_obj_get(tcr,"oxidizer_oxygen_mass_fraction"),
          out.tcr.oxidizer_oxygen_mass_fraction))return false;
      out.tcr.mixture_fraction=std::string(*mixture);
    }
    return detail::valid_esf_spec(out);
  }
  if (!object_has_exact_keys(tcr, {"mode", "reactants", "progress_weights", "initialization_sign", "weak_rate_threshold"})) return false;
  auto* reactants = yyjson_obj_get(tcr, "reactants");
  auto* weights = yyjson_obj_get(tcr, "progress_weights");
  if (!yyjson_is_arr(reactants) || yyjson_arr_size(reactants) > 255 ||
      !yyjson_is_arr(weights) || yyjson_arr_size(weights) > 255) return false;
  for (std::size_t i = 0; i < yyjson_arr_size(reactants); ++i) {
    auto* name = yyjson_arr_get(reactants, i);
    if (!yyjson_is_str(name)) return false;
    out.tcr.reactants.emplace_back(yyjson_get_str(name), yyjson_get_len(name));
  }
  for (std::size_t i = 0; i < yyjson_arr_size(weights); ++i) {
    double v{};
    if (!finite_real(yyjson_arr_get(weights, i), v)) return false;
    out.tcr.progress_weights.push_back(v);
  }
  double sign{};
  if (!finite_real(yyjson_obj_get(tcr, "initialization_sign"), sign) ||
      sign < -1 || sign > 1 || std::trunc(sign) != sign ||
      !finite_real(yyjson_obj_get(tcr, "weak_rate_threshold"), out.tcr.weak_rate_threshold)) return false;
  out.tcr.initialization_sign = int(sign);
  return detail::valid_esf_spec(out);
}

bool parse_reversible(yyjson_val *value, bool blocks, SpraySpec &s) noexcept {
  auto *flag = yyjson_obj_get(value, "reversible");
  if (flag && (!blocks || !yyjson_is_bool(flag))) return false;
  s.reversible = flag && yyjson_get_bool(flag);
  return true;
}

bool parse_spray(yyjson_val *value, SpraySpec &s, bool blocks) {
  const bool named_breakup = yyjson_obj_get(value, "breakup") != nullptr;
  const char *breakup_key = named_breakup ? "breakup" : "tab_breakup";
  if (!only_keys(value,
          {"liquid_file", "liquid_fingerprint", "seed", "maximum_local_parcels",
           "maximum_local_segments", "maximum_substep_s", "minimum_substep_s",
           "relative_tolerance", breakup_key, "injectors", "evaporation", "reversible"}) ||
      !parse_reversible(value, blocks, s))
    return false;
  if (yyjson_obj_get(value, "evaporation")) {
    const auto name = string_value(value, "evaporation");
    if (!name) return false;
    if (*name == "thick_exchange") s.evaporation = spray::EvaporationModel::thick_exchange;
    else if (*name == "abramzon_sirignano")
      s.evaporation = spray::EvaporationModel::abramzon_sirignano;
    else return false;
  }
  const auto file = string_value(value, "liquid_file");
  auto *identity = yyjson_obj_get(value, "liquid_fingerprint");
  auto *seed = yyjson_obj_get(value, "seed");
  auto *tab = yyjson_obj_get(value, breakup_key);
  auto *injectors = yyjson_obj_get(value, "injectors");
  if (!file || !yyjson_is_uint(identity) || !yyjson_is_uint(seed) ||
      (named_breakup ? !yyjson_is_str(tab) : !yyjson_is_bool(tab)) ||
      !yyjson_is_arr(injectors) ||
      yyjson_arr_size(injectors) > 64 ||
      !parse_uint32(yyjson_obj_get(value, "maximum_local_parcels"),
                    s.maximum_local_parcels) ||
      !parse_uint32(yyjson_obj_get(value, "maximum_local_segments"),
                    s.maximum_local_segments) ||
      !finite_real(yyjson_obj_get(value, "maximum_substep_s"),
                   s.maximum_substep_s) ||
      !finite_real(yyjson_obj_get(value, "minimum_substep_s"),
                   s.minimum_substep_s) ||
      !finite_real(yyjson_obj_get(value, "relative_tolerance"),
                   s.relative_tolerance))
    return false;
  s.liquid_file = std::string(*file);
  s.liquid_fingerprint = yyjson_get_uint(identity);
  s.seed = yyjson_get_uint(seed);
  if (named_breakup) {
    const auto name = string_value(value, breakup_key);
    if (name == "none") s.breakup = SprayBreakupModel::none;
    else if (name == "tab") s.breakup = SprayBreakupModel::tab;
    else if (name == "stochastic_sgs") s.breakup = SprayBreakupModel::stochastic_sgs;
    else return false;
  } else {
    s.breakup = yyjson_get_bool(tab) ? SprayBreakupModel::tab : SprayBreakupModel::none;
  }
  return parse_injectors(injectors, s.injectors) && detail::valid_spray_spec(s, blocks);
}

static bool parse_ring(yyjson_val* ring, SprayRingSpec& r) {
  if (!finite_real(yyjson_obj_get(ring,"radius_m"), r.radius_m)) return false;
  auto* sites = yyjson_obj_get(ring,"sites");
  if (!sites) {
    return object_has_exact_keys(ring, {"radius_m","count","reference"}) &&
           parse_uint32(yyjson_obj_get(ring,"count"), r.count) &&
           parse_real3(yyjson_obj_get(ring,"reference"), r.reference);
  }
  if (!object_has_exact_keys(ring, {"radius_m","sites","position_tolerance_m"}) ||
      !finite_real(yyjson_obj_get(ring,"position_tolerance_m"), r.position_tolerance_m) ||
      !yyjson_is_arr(sites) || !yyjson_arr_size(sites)) return false;
  r.sites.resize(yyjson_arr_size(sites));
  for (std::size_t i = 0; i < r.sites.size(); ++i) {
    auto* v = yyjson_arr_get(sites,i);
    auto* id = yyjson_obj_get(v,"id");
    if (!object_has_exact_keys(v, {"id","position_m"}) || !yyjson_is_uint(id) ||
        !parse_real3(yyjson_obj_get(v,"position_m"), r.sites[i].position_m)) return false;
    r.sites[i].id = yyjson_get_uint(id);
  }
  std::sort(r.sites.begin(), r.sites.end(),
            [](const auto& a, const auto& b) { return a.id < b.id; });
  return true;
}

static bool parse_diameters(yyjson_val* item, SprayInjectionSpec& v) {
  auto* d=yyjson_obj_get(item,"number_distribution");
  auto* weight=yyjson_obj_get(item,"represented_mass_per_parcel_kg");
  auto* diameter=yyjson_obj_get(item,"droplet_diameter_m");
  if (!d) return finite_real(weight,v.represented_mass_per_parcel_kg) &&
                 finite_real(diameter,v.droplet_diameter_m);
  if (weight || diameter || !only_keys(d,{"multiplicity","cdf_m","site_law","repeats"}))
    return false;
  auto& number=v.number_distribution.emplace();
  auto* knots=yyjson_obj_get(d,"cdf_m");
  if (!finite_real(yyjson_obj_get(d,"multiplicity"),number.multiplicity) ||
      !yyjson_is_arr(knots) || yyjson_arr_size(knots)<2 ||
      yyjson_arr_size(knots)>detail::kMaxReferencedFileBytes/sizeof(SprayNumberSpec::Knot))
    return false;
  if (yyjson_obj_get(d,"site_law")) {
    auto rule=string_value(d,"site_law");
    if (rule!="uniform" && rule!="nearest") return false;
    number.nearest=rule=="nearest";
  }
  if (yyjson_obj_get(d,"repeats")) {
    auto rule=string_value(d,"repeats");
    if (rule!="independent" && rule!="last_at_site") return false;
    number.last_at_site=rule=="last_at_site";
  }
  number.knots.reserve(yyjson_arr_size(knots));
  std::size_t i,n;
  yyjson_val* row;
  yyjson_arr_foreach(knots,i,n,row) {
    auto& p=number.knots.emplace_back();
    if (!yyjson_is_arr(row) || yyjson_arr_size(row)!=2 ||
        !finite_real(yyjson_arr_get(row,0),p.diameter_m) ||
        !finite_real(yyjson_arr_get(row,1),p.cdf)) return false;
  }
  return true;
}

bool parse_injectors(yyjson_val* injectors, std::vector<SprayInjectionSpec>& out) {
  if (!yyjson_is_arr(injectors) || yyjson_arr_size(injectors)>64) return false;
  for (std::size_t i = 0; i < yyjson_arr_size(injectors); ++i) {
    auto *item = yyjson_arr_get(injectors, i);
    if (!only_keys(item,
                               {"id", "origin_m", "axis", "cone_half_angle_rad",
                                "speed_m_per_s", "mass_flow_rate_kg_per_s",
                                "represented_mass_per_parcel_kg",
                                "droplet_diameter_m", "temperature_k", "ring", "number_distribution"}))
      return false;
    auto *id = yyjson_obj_get(item, "id");
    SprayInjectionSpec v;
    if (!yyjson_is_uint(id) ||
        !parse_real3(yyjson_obj_get(item, "origin_m"), v.origin_m) ||
        !parse_real3(yyjson_obj_get(item, "axis"), v.axis) ||
        !finite_real(yyjson_obj_get(item, "cone_half_angle_rad"),
                     v.cone_half_angle_rad) ||
        !finite_real(yyjson_obj_get(item, "speed_m_per_s"), v.speed_m_per_s) ||
        !finite_real(yyjson_obj_get(item, "mass_flow_rate_kg_per_s"),
                     v.mass_flow_rate_kg_per_s) ||
        !parse_diameters(item, v) ||
        !finite_real(yyjson_obj_get(item, "temperature_k"), v.temperature_k))
      return false;
    v.id = yyjson_get_uint(id);
    if (auto* ring = yyjson_obj_get(item,"ring"))
      if (!parse_ring(ring, v.ring.emplace())) return false;
    out.push_back(std::move(v));
  }
  return true;
}

static bool parse_fuels(yyjson_val* values, std::vector<FuelStream>& out) {
  if (!yyjson_is_arr(values) || yyjson_arr_size(values) == 0U ||
      yyjson_arr_size(values) > kMaxFuelStreams) return false;
  for (std::size_t i = 0; i < yyjson_arr_size(values); ++i) {
    auto* item = yyjson_arr_get(values, i);
    auto* mix = yyjson_obj_get(item, "composition");
    auto* fuels = yyjson_obj_get(item, "combustibles");
    auto* patch = yyjson_obj_get(item, "patch");
    auto* face = yyjson_obj_get(item, "face");
    auto* reference = yyjson_obj_get(item, "bilger_reference");
    const auto basis = string_value(item, "basis");
    FuelStream stream;
    if (yyjson_obj_size(item) != 4U + (patch != nullptr) + (face != nullptr) +
                                 (reference != nullptr) ||
        !basis || (*basis != "mass" && *basis != "mole") ||
        !yyjson_is_obj(mix) || yyjson_obj_size(mix) > kGasSpeciesLimit ||
        !yyjson_is_arr(fuels) || yyjson_arr_size(fuels) == 0U ||
        yyjson_arr_size(fuels) > yyjson_obj_size(mix) ||
        !finite_real(yyjson_obj_get(item, "minimum_kmol_per_kg"),
                     stream.minimum_kmol_per_kg.emplace()) ||
        *stream.minimum_kmol_per_kg < 0. || (face && patch)) return false;
    stream.basis = *basis;
    if (face) {
      const auto name = string_value(item, "face");
      if (!name || name->empty()) return false;
      stream.face = *name;
    }
    if (patch) {
      std::uint32_t label{};
      if (!parse_uint32(patch, label) || !label || label > INT32_MAX) return false;
      stream.patch = static_cast<std::int32_t>(label);
    }
    if (reference) {
      if (!yyjson_is_bool(reference)) return false;
      stream.bilger_reference = yyjson_get_bool(reference);
    }
    std::size_t j{}, n{};
    yyjson_val *key{}, *value{};
    yyjson_obj_foreach(mix, j, n, key, value) {
      double amount{};
      if (!finite_real(value, amount) || amount < 0.) return false;
      stream.composition.emplace_back(
          std::string(yyjson_get_str(key), yyjson_get_len(key)), amount);
    }
    yyjson_arr_foreach(fuels, j, n, value) {
      if (!yyjson_is_str(value)) return false;
      stream.combustibles.emplace_back(yyjson_get_str(value), yyjson_get_len(value));
    }
    // Object and set order are not part of the run identity.
    std::sort(stream.composition.begin(), stream.composition.end());
    std::sort(stream.combustibles.begin(), stream.combustibles.end());
    out.push_back(std::move(stream));
  }
  return true;
}

bool parse_reaction(yyjson_val* value, ReactionSpec& out) {
  const auto model = string_value(value, "model");
  const auto representation = string_value(value, "representation");
  const auto sha = string_value(value, "mechanism_sha256");
  const auto phase = string_value(value, "phase");
  if ((!model && yyjson_obj_get(value, "model")) || !representation || !sha || !phase) return false;
  if (!model || *model == "auto") out.mode = ReactionMode::esf_tpdf;
  else if (*model == "finite_rate_mean") out.mode = ReactionMode::finite_rate_mean;
  else if (*model == "pasr_algebraic_v1") out.mode = ReactionMode::pasr_algebraic_v1;
  else if (*model == "esf_tpdf") out.mode = ReactionMode::esf_tpdf;
  else return false;
  out.mechanism_sha256.assign(sha->data(), sha->size());
  out.phase.assign(phase->data(), phase->size());
  const bool pasr = out.mode == ReactionMode::pasr_algebraic_v1;
  const bool esf = out.mode == ReactionMode::esf_tpdf;
  auto* ensemble = yyjson_obj_get(value, "ensemble");
  auto* mixing = yyjson_obj_get(value, "mixing");
  const std::size_t keys = 6U - std::size_t(!model) +
      std::size_t(pasr || (esf && mixing)) + std::size_t(esf && ensemble);
  if (*representation == "analytic_isomer") {
    out.representation = ReactionSpec::Representation::analytic_isomer;
    if (yyjson_obj_size(value) != keys ||
        !finite_real(yyjson_obj_get(value, "rate_s"), out.analytic_rate_s) ||
        !finite_real(yyjson_obj_get(value, "cp_j_per_kg_k"), out.analytic_cp_j_per_kg_k)) return false;
  } else if (*representation == "direct_cantera") {
    out.representation = ReactionSpec::Representation::direct_cantera;
    const auto file = string_value(value, "mechanism_file");
    auto* solver = yyjson_obj_get(value, "chemistry_solver");
    auto* streams = yyjson_obj_get(value, "fuels");
    auto* low=yyjson_obj_get(value,"temperature_min_k");
    auto* high=yyjson_obj_get(value,"temperature_max_k");
    out.min_explicit=low!=nullptr;
    out.max_explicit=high!=nullptr;
    if ((low && !finite_real(low,out.reaction_range.minimum_k)) ||
        (high && !finite_real(high,out.reaction_range.maximum_k)) ||
        !out.reaction_range.valid()) return false;
    out.generated_rates = yyjson_obj_get(value, "rates") != nullptr;
    out.unscreened = yyjson_obj_get(value, "screen") != nullptr;
    out.mass_tolerances = yyjson_obj_get(solver, "tolerance_basis") != nullptr;
    if (yyjson_obj_size(value) != keys + (streams != nullptr) + out.generated_rates +
                                    out.unscreened + out.min_explicit + out.max_explicit || !file ||
        (out.generated_rates && !equals(string_value(value, "rates"), "generated")) ||
        (out.unscreened && !equals(string_value(value, "screen"), "none")) ||
        (streams && !parse_fuels(streams, out.fuels)) ||
        (out.mass_tolerances
          ? (!object_has_exact_keys(solver, {"relative_tolerance", "absolute_tolerance", "maximum_internal_steps", "tolerance_basis"}) ||
             !equals(string_value(solver,"tolerance_basis"),"mass_fraction"))
          : !object_has_exact_keys(solver, {"relative_tolerance", "absolute_tolerance", "maximum_internal_steps"})) ||
        !finite_real(yyjson_obj_get(solver, "relative_tolerance"), out.relative_tolerance) ||
        !finite_real(yyjson_obj_get(solver, "absolute_tolerance"), out.absolute_tolerance) ||
        !parse_uint32(yyjson_obj_get(solver, "maximum_internal_steps"), out.maximum_internal_steps)) return false;
    out.mechanism_file = std::string(*file);
  } else return false;
  if (pasr || (esf && mixing)) {
    if (!object_has_exact_keys(mixing, {"c_z", "turbulent_schmidt"}) ||
        !finite_real(yyjson_obj_get(mixing, "c_z"), out.mixing_c_z) ||
        !finite_real(yyjson_obj_get(mixing, "turbulent_schmidt"), out.turbulent_schmidt)) return false;
  }
  if (esf) {
    out.esf.emplace();
    if (!parse_esf(ensemble, *out.esf)) return false;
    if (out.esf->fields == 1) {
      out.mode = ReactionMode::pasr_algebraic_v1;
      out.esf.reset();
    }
  }
  return detail::valid_reaction_spec(out);
}

bool finite_real(yyjson_val* value, double& out) noexcept {
  if (!yyjson_is_num(value)) {
    return false;
  }
  out = yyjson_get_num(value);
  if (!std::isfinite(out)) {
    return false;
  }
  if (out == 0.0) {
    out = 0.0;
  }
  return true;
}

bool parse_real3(yyjson_val* value, Real3& out) noexcept {
  if (!yyjson_is_arr(value) || yyjson_arr_size(value) != 3U) {
    return false;
  }
  return finite_real(yyjson_arr_get(value, 0U), out.x) &&
         finite_real(yyjson_arr_get(value, 1U), out.y) &&
         finite_real(yyjson_arr_get(value, 2U), out.z);
}

bool parse_positive_real3(yyjson_val* value, Real3& out) noexcept {
  return parse_real3(value, out) && out.x > 0.0 && out.y > 0.0 && out.z > 0.0;
}

bool parse_optional_positive_real3(yyjson_val* value, bool& present,
                                   Real3& out) noexcept {
  if (yyjson_is_null(value)) {
    present = false;
    out = {};
    return true;
  }
  present = true;
  return parse_positive_real3(value, out);
}

bool parse_optional_cells(yyjson_val* value, bool& present,
                          Int3& out) noexcept {
  if (yyjson_is_null(value)) {
    present = false;
    out = {};
    return true;
  }
  if (!yyjson_is_arr(value) || yyjson_arr_size(value) != 3U) {
    return false;
  }
  const auto parse_component = [](yyjson_val* component,
                                  std::int32_t& parsed) noexcept {
    if (!yyjson_is_uint(component)) {
      return false;
    }
    const std::uint64_t value = yyjson_get_uint(component);
    if (value == 0U ||
        value > static_cast<std::uint64_t>(std::numeric_limits<std::int32_t>::max())) {
      return false;
    }
    parsed = static_cast<std::int32_t>(value);
    return true;
  };
  present = true;
  return parse_component(yyjson_arr_get(value, 0U), out.x) &&
         parse_component(yyjson_arr_get(value, 1U), out.y) &&
         parse_component(yyjson_arr_get(value, 2U), out.z);
}

bool parse_swirl(yyjson_val* obj, InletSwirl& law) {
  if (!object_has_exact_keys(obj, {"type", "center_m", "radius_m", "tangential_to_normal"}) ||
      string_value(obj, "type") != std::optional<std::string_view>{"solid_body"})
    return false;
  auto* center = yyjson_obj_get(obj, "center_m");
  return yyjson_is_arr(center) && yyjson_arr_size(center) == 2 &&
         finite_real(yyjson_arr_get(center, 0), law.center_m[0]) &&
         finite_real(yyjson_arr_get(center, 1), law.center_m[1]) &&
         finite_real(yyjson_obj_get(obj, "radius_m"), law.radius_m) &&
         finite_real(yyjson_obj_get(obj, "tangential_to_normal"), law.tangential_to_normal) &&
         detail::valid_swirl(law);
}

bool parse_swirl(yyjson_val* obj, detail::AxisSwirl& law) {
  if (!object_has_exact_keys(obj, {"type", "axis", "center_m", "radius_m", "tangential_to_normal"}) ||
      string_value(obj, "type") != "solid_body" ||
      !parse_real3(yyjson_obj_get(obj, "center_m"), law.center_m) ||
      !parse_real3(yyjson_obj_get(obj, "axis"), law.axis) ||
      !finite_real(yyjson_obj_get(obj, "radius_m"), law.radius_m) || !(law.radius_m > 0.) ||
      !finite_real(yyjson_obj_get(obj, "tangential_to_normal"), law.tangential_to_normal) ||
      !std::isfinite(law.tangential_to_normal / law.radius_m)) return false;
  const auto a = law.axis;
  const double length = std::hypot(a.x, a.y, a.z);
  if (!(length > 0.) || !std::isfinite(length)) return false;
  law.axis = {a.x / length, a.y / length, a.z / length};
  return true;
}

bool parse_inlet_rows(yyjson_val* value, InletRows& rows) {
  if(!yyjson_is_arr(value) || !yyjson_arr_size(value) || yyjson_arr_size(value)>UINT32_MAX)
    return false;
  std::size_t index,count;
  yyjson_val* span;
  yyjson_arr_foreach(value,index,count,span) {
    if(!yyjson_is_arr(span) || yyjson_arr_size(span)!=3U) return false;
    auto& row=rows.emplace_back();
    for(unsigned i=0;i<3;++i) {
      auto* v=yyjson_arr_get(span,i);
      if(!yyjson_is_uint(v) || yyjson_get_uint(v)>INT32_MAX) return false;
      row[i]=static_cast<std::int32_t>(yyjson_get_uint(v));
    }
  }
  return true;
}

bool parse_patch_inlets(yyjson_val* value, PatchInletsSpec& out) {
  const bool links = object_has_exact_keys(value, {"faces_file", "patches"});
  if (links) {
    const auto name = string_value(value,"faces_file");
    if (!name || !valid_direct_name(*name, ".d", out.faces.emplace().path)) return false;
  }
  const bool windows = links || object_has_exact_keys(value, {"patches"});
  if (!windows && !object_has_exact_keys(value, {"labels_file", "patches"})) return false;
  const auto path = string_value(value, "labels_file");
  yyjson_val* patches = yyjson_obj_get(value, "patches");
  if ((!windows && (!path || !valid_direct_name(*path, ".d", out.labels_file))) ||
      !yyjson_is_arr(patches) || yyjson_arr_size(patches) == 0U ||
      yyjson_arr_size(patches) > 256U)
    return false;
  constexpr std::array<std::string_view, 6U> names{
      "x_min", "x_max", "y_min", "y_max", "z_min", "z_max"};
  for (std::size_t index = 0; index < yyjson_arr_size(patches); ++index) {
    yyjson_val* item = yyjson_arr_get(patches, index);
    auto* swirl = yyjson_obj_get(item, "swirl");
    const bool inside = links && yyjson_is_true(yyjson_obj_get(item,"immersed"));
    auto* rows = yyjson_obj_get(item,"rows");
    const char* key = rows ? "rows" : "window";
    if ((windows && !inside) ? !(swirl ? object_has_exact_keys(item, {"label", "face", key, "boundary", "swirl"})
                          : object_has_exact_keys(item, {"label", "face", key, "boundary"}))
                : !object_has_exact_keys(item, {"label", "face", "immersed", "boundary"}))
      return false;
    const auto face = string_value(item, "face");
    yyjson_val* immersed = yyjson_obj_get(item, "immersed");
    std::uint32_t label = 0;
    PatchInletSpec patch;
    if (!parse_uint32(yyjson_obj_get(item, "label"), label) || label == 0U ||
        label > INT32_MAX || !face || (!windows && !yyjson_is_bool(immersed)) ||
        !parse_boundary_face(yyjson_obj_get(item, "boundary"), patch.boundary))
      return false;
    const auto found = std::find(names.begin(), names.end(), *face);
    if (found == names.end()) return false;
    patch.label = static_cast<std::int32_t>(label);
    patch.face = static_cast<std::uint8_t>(found - names.begin());
    if (windows && !inside) {
      if (swirl && !parse_swirl(swirl, patch.swirl.emplace())) return false;
      if (rows) {
        if (!parse_inlet_rows(rows,patch.rows)) return false;
      } else {
        auto* region = yyjson_obj_get(item, "window");
        if (!yyjson_is_arr(region) || yyjson_arr_size(region) != patch.window.size()) return false;
        for (unsigned j = 0; j < patch.window.size(); ++j) {
          auto* v = yyjson_arr_get(region, j);
          if (!yyjson_is_uint(v) || yyjson_get_uint(v) > INT32_MAX) return false;
          patch.window[j] = static_cast<std::int32_t>(yyjson_get_uint(v));
        }
      }
    } else patch.immersed = yyjson_get_bool(immersed);
    out.patches.push_back(std::move(patch));
  }
  std::sort(out.patches.begin(), out.patches.end(),
      [](const PatchInletSpec& a, const PatchInletSpec& b) {
        return a.label < b.label;
      });
  return true;
}

}  // namespace hundun::case_input
