// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "data_case_ids.hpp"
#include "io_case_wire_detail.hpp"
#include "chem_control_detail.hpp"
#include "app_spray_detail.hpp"
#include "pdf_mix_registry_detail.hpp"
#include "thermo_input_detail.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace hundun::case_input {

constexpr bool reference_axes_wire(std::uint8_t version) noexcept {
  return version == kReferenceAxesWireVersion ||
         version == kReferenceAxesPressureAlgorithmWireVersion ||
         version == kReferenceAxesSimpleWireVersion ||
         version == kReferenceAxesSimplePressureAlgorithmWireVersion;
}

constexpr bool transport_law_wire_compatible(std::uint8_t version,
                                             TransportLaw law) noexcept {
  return law != TransportLaw::nasa_air || reference_axes_wire(version);
}

static_assert(!transport_law_wire_compatible(kLegacyWireVersion,
                                             TransportLaw::nasa_air));

static_assert(!transport_law_wire_compatible(
    kLegacyPressureAlgorithmWireVersion, TransportLaw::nasa_air));

static_assert(!transport_law_wire_compatible(kWireVersion,
                                             TransportLaw::nasa_air));

static_assert(!transport_law_wire_compatible(
    kPressureAlgorithmWireVersion, TransportLaw::nasa_air));

static_assert(!transport_law_wire_compatible(kSimpleWireVersion,
                                             TransportLaw::nasa_air));

static_assert(!transport_law_wire_compatible(
    kSimplePressureAlgorithmWireVersion, TransportLaw::nasa_air));

static_assert(transport_law_wire_compatible(kReferenceAxesWireVersion,
                                            TransportLaw::nasa_air));

static_assert(transport_law_wire_compatible(
    kReferenceAxesPressureAlgorithmWireVersion,
    TransportLaw::nasa_air));

static_assert(transport_law_wire_compatible(kReferenceAxesSimpleWireVersion,
                                            TransportLaw::nasa_air));

static_assert(transport_law_wire_compatible(
    kReferenceAxesSimplePressureAlgorithmWireVersion,
    TransportLaw::nasa_air));

constexpr bool simple_wire(std::uint8_t version) noexcept {
  return version == kSimpleWireVersion ||
         version == kSimplePressureAlgorithmWireVersion ||
         version == kReferenceAxesSimpleWireVersion ||
         version == kReferenceAxesSimplePressureAlgorithmWireVersion;
}

constexpr bool pressure_algorithm_wire(std::uint8_t version) noexcept {
  return version == kLegacyPressureAlgorithmWireVersion ||
         version == kPressureAlgorithmWireVersion ||
         version == kSimplePressureAlgorithmWireVersion ||
         version == kReferenceAxesPressureAlgorithmWireVersion ||
         version == kReferenceAxesSimplePressureAlgorithmWireVersion;
}

class WireReader {
 public:
  explicit WireReader(const std::vector<std::uint8_t>& bytes) noexcept
      : bytes_(bytes) {}

  bool byte(std::uint8_t& out) noexcept {
    if (position_ >= bytes_.size()) {
      return false;
    }
    out = bytes_[position_++];
    return true;
  }

  template<class T> bool choice(T& out) noexcept {
    static_assert(case_id::round_trips<T>(), "invalid case mapping");
    std::uint8_t code{};
    return byte(code) && case_id::decode(code, out);
  }

  bool u16(std::uint16_t& out) noexcept {
    std::uint8_t low = 0U;
    std::uint8_t high = 0U;
    if (!byte(low) || !byte(high)) {
      return false;
    }
    out = static_cast<std::uint16_t>(low) |
          static_cast<std::uint16_t>(static_cast<std::uint16_t>(high) << 8U);
    return true;
  }

  bool u32(std::uint32_t& out) noexcept {
    out = 0U;
    for (unsigned int shift = 0U; shift < 32U; shift += 8U) {
      std::uint8_t part = 0U;
      if (!byte(part)) {
        return false;
      }
      out |= static_cast<std::uint32_t>(part) << shift;
    }
    return true;
  }

  bool u64(std::uint64_t& out) noexcept {
    out = 0U;
    for (unsigned int shift = 0U; shift < 64U; shift += 8U) {
      std::uint8_t part = 0U;
      if (!byte(part)) {
        return false;
      }
      out |= static_cast<std::uint64_t>(part) << shift;
    }
    return true;
  }

  bool i32(std::int32_t& out) noexcept {
    std::uint32_t bits = 0U;
    if (!u32(bits) ||
        bits > static_cast<std::uint32_t>(
                   std::numeric_limits<std::int32_t>::max())) {
      return false;
    }
    out = static_cast<std::int32_t>(bits);
    return true;
  }

  bool real(double& out) noexcept {
    std::uint64_t bits = 0U;
    if (!u64(bits)) {
      return false;
    }
    std::memcpy(&out, &bits, sizeof(out));
    if (!std::isfinite(out)) {
      return false;
    }
    if (out == 0.0) {
      out = 0.0;
    }
    return true;
  }

  bool real3(Real3& out) noexcept {
    return real(out.x) && real(out.y) && real(out.z);
  }

  bool text(std::string& out) {
    std::uint16_t size = 0U;
    if (!u16(size) || size > detail::kMaxRelativePathBytes ||
        position_ + size > bytes_.size()) {
      return false;
    }
    out.assign(reinterpret_cast<const char*>(bytes_.data() + position_), size);
    position_ += size;
    return true;
  }

  std::size_t remaining() const noexcept { return bytes_.size() - position_; }
  bool finished() const noexcept { return position_ == bytes_.size(); }

 private:
  const std::vector<std::uint8_t>& bytes_;
  std::size_t position_{};
};

static bool read_fuels(WireReader& reader, ReactionSpec& reaction) {
  std::uint8_t generated{}, unscreened{};
  std::uint16_t count{};
  if (!reader.byte(generated) || generated > 3U ||
      !reader.byte(unscreened) || unscreened > 1U ||
      !reader.u16(count) || count > kMaxFuelStreams ||
      (count == 0U && !unscreened)) return false;
  reaction.generated_rates = (generated & 1U)!=0;
  reaction.mass_tolerances = (generated & 2U)!=0;
  reaction.unscreened = unscreened != 0U;
  reaction.fuels.resize(count);
  for (auto& stream : reaction.fuels) {
    std::uint8_t reference{};
    std::uint16_t n{};
    if (!reader.text(stream.basis) || !reader.text(stream.face) ||
        !reader.i32(stream.patch) || !reader.byte(reference) || reference > 1U ||
        !reader.real(stream.minimum_kmol_per_kg.emplace()) ||
        !reader.u16(n) || n == 0U || n > kGasSpeciesLimit) return false;
    stream.bilger_reference = reference != 0U;
    stream.composition.resize(n);
    for (auto& [name, amount] : stream.composition)
      if (!reader.text(name) || !reader.real(amount)) return false;
    if (!reader.u16(n) || n == 0U || n > stream.composition.size()) return false;
    stream.combustibles.resize(n);
    for (auto& name : stream.combustibles)
      if (!reader.text(name)) return false;
  }
  return true;
}

bool read_transported_scalars(
    WireReader& reader,
    std::vector<TransportedScalarSpec>& scalars) {
  std::uint16_t count = 0U;
  if (!reader.u16(count) || count > kTransportedScalarLimit) {
    return false;
  }
  scalars.reserve(count);
  for (std::uint16_t index = 0U; index < count; ++index) {
    TransportedScalarSpec scalar;
    if (!reader.text(scalar.stable_name) || !reader.choice(scalar.role) ||
        !reader.real(scalar.molecular_schmidt) ||
        !reader.real(scalar.turbulent_schmidt)) {
      return false;
    }
    scalars.push_back(std::move(scalar));
  }
  return valid_transported_scalars(scalars);
}

bool read_boundary(WireReader& reader, BoundaryFaceSpec& face) {
  std::uint8_t allow_backflow = 0U;
  std::uint16_t scalar_count = 0U;
  if (!reader.choice(face.flow_kind) ||
      !reader.choice(face.thermal_kind) ||
      !reader.real3(face.velocity) || !reader.real3(face.direction) ||
      !reader.real3(face.backflow_velocity) ||
      !reader.real(face.mass_flow_rate) || !reader.real(face.pressure) ||
      !reader.real(face.temperature) || !reader.real(face.total_pressure) ||
      !reader.real(face.total_temperature) ||
      !reader.real(face.backflow_temperature) || !reader.real(face.heat_flux) ||
      !reader.real(face.relaxation) || !reader.real(face.mach_limit) ||
      !reader.byte(allow_backflow) || allow_backflow > 1U ||
      !reader.u16(scalar_count) || scalar_count > kTransportedScalarLimit) {
    return false;
  }
  face.allow_backflow = allow_backflow != 0U;
  face.scalars.reserve(scalar_count);
  for (std::uint16_t index = 0U; index < scalar_count; ++index) {
    ScalarBoundarySpec scalar;
    if (!reader.text(scalar.stable_name) || !reader.choice(scalar.kind) ||
        !reader.real(scalar.value) || !reader.choice(scalar.backflow_kind) ||
        !reader.real(scalar.backflow_value)) {
      return false;
    }
    face.scalars.push_back(std::move(scalar));
  }
  return valid_boundary(face);
}

bool read_patch_inlets(WireReader& reader, PatchInletsSpec& value, bool profiled) {
  bool found = false;
  std::string path;
  std::uint16_t count = 0U;
  if (!reader.text(path) || (!path.empty() && !valid_direct_name(path, ".d", value.labels_file)) ||
      !reader.u64(value.labels_fingerprint) ||
      !reader.u16(count) || count == 0U || count > 256U)
    return false;
  for (std::uint16_t index = 0U; index < count; ++index) {
    PatchInletSpec patch;
    std::uint8_t kind = 0U;
    if (!reader.i32(patch.label) || !reader.byte(patch.face) ||
        !reader.byte(kind) || kind > 2U ||
        !read_boundary(reader, patch.boundary))
      return false;
    if (kind == 2U) {
      std::uint32_t size{};
      if (!value.windows() || !reader.u32(size) || !size || size > reader.remaining()/12U)
        return false;
      patch.rows.resize(size);
      for (auto& row : patch.rows) for (auto& edge : row) if (!reader.i32(edge)) return false;
    } else if (value.windows())
      for (auto& n : patch.window) if (!reader.i32(n)) return false;
    if (profiled) {
      std::uint8_t present{};
      if (!reader.byte(present) || present > 1U) return false;
      if (present) {
        auto& law = patch.swirl.emplace();
        for (double& x : law.center_m) if (!reader.real(x)) return false;
        if (!reader.real(law.radius_m) || !reader.real(law.tangential_to_normal)) return false;
        found = true;
      }
    }
    patch.immersed = kind == 1U;
    value.patches.push_back(std::move(patch));
  }
  return found == profiled;
}

bool read_cold_stopping(WireReader& reader, ValidatedModel& model) noexcept {
  if (model.time.scheme != TimeScheme::cn_be) return true;
  std::uint8_t present{};
  if (!reader.byte(present) || present > 1U) return false;
  if (present == 0U) return true;
  std::uint64_t tag{};
  ColdStoppingSpec stopping;
  if (!reader.u64(tag) || tag != UINT64_C(0x434e424553544f31) ||
      !reader.real(stopping.reference_time) || !reader.real(stopping.momentum) ||
      !reader.real(stopping.enthalpy) || !reader.real(stopping.species) ||
      !stopping.valid()) return false;
  model.solver.cold_stopping = stopping;
  return true;
}

bool read_cfl_band(WireReader& reader, TimeControlSpec& time) noexcept {
  std::uint64_t tag{};
  return reader.u64(tag) && tag == UINT64_C(0x43464c42414e4431) &&
      reader.real(time.convective_cfl_margin) &&
      time.convective_cfl_margin > 0.0 && valid_time(time);
}

bool read_solver(WireReader &reader, SolverSpec &value,
                 bool extended) noexcept {
  return reader.real(value.pressure.absolute_tolerance) &&
         reader.real(value.pressure.relative_tolerance) &&
         reader.u32(value.pressure.maximum_iterations) &&
         reader.u32(value.pressure.true_residual_interval) &&
         (!extended ||
          (reader.choice(value.pressure.algorithm) &&
           reader.choice(value.pressure.mg_correction_scaling))) &&
         reader.u32(value.pressure.krylov_restart) &&
         reader.real(value.terminal.eos) &&
         reader.real(value.terminal.continuity) &&
         reader.real(value.terminal.closed_mass) &&
         reader.real(value.terminal.gauge) && valid_solver(value);
}

bool read_schemes(WireReader& reader, SchemeSpec& value) noexcept {
  return reader.choice(value.momentum) && reader.choice(value.enthalpy) &&
         reader.choice(value.species) && reader.choice(value.passive_scalar) &&
         reader.choice(value.diffusion) && reader.real(value.limiter) &&
         valid_schemes(value);
}

bool read_thermophysics(WireReader& reader, std::uint8_t wire_version, bool source,
                        ThermophysicalSpec& value) {
  std::string path;
  std::uint16_t species_count = 0U;
  if (!reader.text(path) ||
      !valid_direct_name(path, ".d", value.data_file) ||
      !reader.real(value.minimum_temperature) ||
      !reader.real(value.maximum_temperature) ||
      !reader.real(value.temperature_relative_tolerance) ||
      !reader.u32(value.maximum_temperature_iterations) ||
      !reader.real(value.closed_mass_relative_tolerance) ||
      !reader.u32(value.maximum_closed_mass_iterations) ||
      !reader.real(value.maximum_closed_mass_relative_step) ||
      !reader.u16(species_count) || species_count == 0U ||
      species_count > kGasSpeciesLimit) {
    return false;
  }
  value.species.reserve(species_count);
  for (std::uint16_t index = 0U; index < species_count; ++index) {
    SpeciesThermophysicalSpec species;
    if (!reader.text(species.stable_name) ||
        !reader.real(species.molecular_weight) ||
        !reader.real(species.temperature_switch)) {
      return false;
    }
    for (double& coefficient : species.nasa7_low) {
      if (!reader.real(coefficient)) {
        return false;
      }
    }
    for (double& coefficient : species.nasa7_high) {
      if (!reader.real(coefficient)) {
        return false;
      }
    }
    if (source) {
      auto& cp=species.source_cp_over_r.emplace();
      if (!reader.real(cp[0]) || !reader.real(cp[1])) return false;
    }
    if (!reader.choice(species.transport_law) ||
        !transport_law_wire_compatible(wire_version, species.transport_law) ||
        !reader.real(species.viscosity_reference) ||
        !reader.real(species.transport_reference_temperature) ||
        !reader.real(species.sutherland_temperature) ||
        !reader.real(species.prandtl) ||
        !reader.real(species.conductivity)) {
      return false;
    }
    if (species.transport_law == TransportLaw::perry &&
        (!reader.real(species.critical_temperature) || !reader.real(species.critical_pressure)))
      return false;
    value.species.push_back(std::move(species));
  }
  return detail::valid_thermophysical_spec(value);
}

bool read_time(WireReader& reader, TimeControlSpec& value) noexcept {
  // The base wire predates the optional tagged CFL band extension.
  value.convective_cfl_margin = 0.0;
  if (!reader.choice(value.control) ||
      !reader.choice(value.scheme) ||
      !reader.real(value.initial_dt) || !reader.real(value.minimum_dt) ||
      !reader.real(value.maximum_dt) || !reader.real(value.convective_cfl) ||
      !reader.real(value.viscous_cfl) || !reader.real(value.thermal_cfl) ||
      !reader.real(value.species_cfl) || !reader.real(value.acoustic_cfl) ||
      !reader.real(value.maximum_growth) || !reader.real(value.retry_factor) ||
      !reader.u32(value.maximum_retries) ||
      !reader.real(value.minimum_bdf_ratio) ||
      !reader.real(value.maximum_bdf_ratio)) {
    return false;
  }
  return valid_time(value);
}

Status deserialize_model(const std::vector<std::uint8_t>& bytes,
                         ValidatedModel& out) {
  try {
    WireReader reader(bytes);
    std::uint8_t version = 0U;
    ValidatedModel model;
    std::uint8_t pressure_reference = 0U;
    std::uint8_t has_exact_cells = 0U;
    std::uint8_t has_base_spacing = 0U;
    std::uint16_t focus_count = 0U;
    std::uint16_t data_count = 0U;
    std::uint8_t geometry_tag = 0U;
    auto fluid_side = ImmersedFluidSide::outside;
    auto reconstruction_policy = IbmReconstructionPolicy::strict_quadratic;
    if (!reader.byte(version)) return invalid_case(detail_wire);
    const bool has_activation=version==kActivationWireVersion;
    if (has_activation) {
      auto& r=model.reaction;
      std::uint8_t mask{};
      if (!reader.byte(mask) || !mask || mask>3 ||
          !reader.real(r.reaction_range.minimum_k) ||
          !reader.real(r.reaction_range.maximum_k) || !reader.byte(version))
        return invalid_case(detail_wire);
      r.min_explicit=mask&1;
      r.max_explicit=mask&2;
    }
    if (version == kHeatWireVersion &&
        (!reader.real(model.turbulent_prandtl.emplace()) || !reader.byte(version)))
      return invalid_case(detail_wire);
    if (version==kPhaseWireVersion) {
      auto& gas=model.gas_material.emplace();
      std::string file;
      if(!reader.text(file) || !reader.text(gas.sha256) || !reader.text(gas.phase) ||
         !reader.text(gas.closure) || !reader.byte(version)) return invalid_case(detail_wire);
      gas.file=std::move(file);
      if(!detail::valid_gas_material(gas)) return invalid_case(detail_wire);
    }
    model.thermophysics.mixture_diffusion=version==kDiffusionWireVersion;
    model.thermophysics.mixture_transport=version==kMixtureWireVersion ||
                                         model.thermophysics.mixture_diffusion;
    const bool source=version==kMaterialWireVersion || model.thermophysics.mixture_transport;
    if (source && !reader.byte(version)) return invalid_case(detail_wire);
    if (version == kFuelWireVersion &&
        (!read_fuels(reader, model.reaction) || !reader.byte(version)))
      return invalid_case(detail_wire);
    std::uint32_t reference_outer_iterations{};
    if (version == kReferenceOuterWireVersion &&
        (!reader.u32(reference_outer_iterations) || reference_outer_iterations == 0U ||
         reference_outer_iterations > 64U || !reader.byte(version)))
      return invalid_case(detail_wire);
    auto& cfl_definition = model.time.convective_cfl_definition;
    cfl_definition = ConvectiveCflDefinition::outgoing_sum;
    if (version == kCflDefinitionWireVersion &&
        (!reader.choice(cfl_definition) ||
         cfl_definition != ConvectiveCflDefinition::directional_max ||
         !reader.byte(version))) return invalid_case(detail_wire);
    const bool evaporation_wire = version == kSprayEvaporationWireVersion;
    auto evaporation = spray::EvaporationModel::abramzon_sirignano;
    if (evaporation_wire &&
        (!reader.choice(evaporation) ||
         evaporation != spray::EvaporationModel::thick_exchange ||
         !reader.byte(version))) return invalid_case(detail_wire);
    const bool smagorinsky_wire = version == kSmagorinskyWireVersion;
    double smagorinsky_coefficient = 0.17;
    if (smagorinsky_wire &&
        (!reader.real(smagorinsky_coefficient) || !std::isfinite(smagorinsky_coefficient) ||
         smagorinsky_coefficient < 0.0 || !reader.byte(version)))
      return invalid_case(detail_wire);
    const bool cfl_band_wire = version == kCflBandWireVersion;
    if (cfl_band_wire && !reader.byte(version)) return invalid_case(detail_wire);
    const bool patch_wire = version == kPatchInletsWireVersion;
    if (patch_wire && !reader.byte(version)) return invalid_case(detail_wire);
    const bool has_reaction = (version & kReactionWireFlag) != 0U;
    if (has_activation && !has_reaction) return invalid_case(detail_wire);
    const bool has_spray = (version & kSprayWireFlag) != 0U;
    if (evaporation_wire && !has_spray) return invalid_case(detail_wire);
    version &= ~(kReactionWireFlag | kSprayWireFlag);
    if ((version != kLegacyWireVersion &&
         version != kLegacyPressureAlgorithmWireVersion &&
         version != kWireVersion &&
         version != kPressureAlgorithmWireVersion &&
         version != kSimpleWireVersion &&
         version != kSimplePressureAlgorithmWireVersion &&
         version != kReferenceAxesWireVersion &&
         version != kReferenceAxesPressureAlgorithmWireVersion &&
         version != kReferenceAxesSimpleWireVersion &&
         version != kReferenceAxesSimplePressureAlgorithmWireVersion) ||
        !reader.choice(model.mesh.kind) ||
        (reference_axes_wire(version) != (model.mesh.kind == GeometryKind::runtime_axes_v1)) ||
        !reader.choice(model.turbulence) ||
        !reader.byte(pressure_reference) ||
        !case_id::decode(pressure_reference & ~0x10, model.pressure_reference)) {
      return invalid_case(detail_wire);
    }

    model.solver.coupling = simple_wire(version) ? CouplingKind::simple
                                                  : CouplingKind::piso;
    if (smagorinsky_wire != (model.turbulence == TurbulenceKind::smagorinsky))
      return invalid_case(detail_wire);
    model.smagorinsky_coefficient = smagorinsky_coefficient;
    if ((pressure_reference & 0x10) &&
        (!reader.real(model.thermophysics.fixed_pressure_pa) ||
         !std::isfinite(model.thermophysics.fixed_pressure_pa) ||
         model.thermophysics.fixed_pressure_pa <= 0)) return invalid_case(detail_wire);
    if (!reader.real3(model.mesh.lower) || !reader.real3(model.mesh.upper) ||
        !ordered_domain(model.mesh.lower, model.mesh.upper) ||
        !reader.byte(has_exact_cells) || has_exact_cells > 1U) {
      return invalid_case(detail_wire);
    }
    model.mesh.has_exact_cells = has_exact_cells != 0U;
    if (model.mesh.has_exact_cells &&
        (!reader.i32(model.mesh.exact_cells.x) ||
         !reader.i32(model.mesh.exact_cells.y) ||
         !reader.i32(model.mesh.exact_cells.z) ||
         model.mesh.exact_cells.x <= 0 || model.mesh.exact_cells.y <= 0 ||
         model.mesh.exact_cells.z <= 0)) {
      return invalid_case(detail_wire);
    }
    if (!reader.byte(has_base_spacing) || has_base_spacing > 1U) {
      return invalid_case(detail_wire);
    }
    model.mesh.has_base_spacing = has_base_spacing != 0U;
    if (model.mesh.has_base_spacing &&
        (!reader.real3(model.mesh.base_spacing) ||
         model.mesh.base_spacing.x <= 0.0 || model.mesh.base_spacing.y <= 0.0 ||
         model.mesh.base_spacing.z <= 0.0)) {
      return invalid_case(detail_wire);
    }
    if (!reader.real3(model.mesh.minimum_spacing) ||
        model.mesh.minimum_spacing.x <= 0.0 ||
        model.mesh.minimum_spacing.y <= 0.0 ||
        model.mesh.minimum_spacing.z <= 0.0 ||
        !reader.real(model.mesh.max_growth_ratio) ||
        model.mesh.max_growth_ratio < 1.0 || !reader.u16(focus_count) ||
        focus_count > detail::kMaxFocusRegions) {
      return invalid_case(detail_wire);
    }
    model.mesh.focus_regions.reserve(focus_count);
    for (std::uint16_t index = 0U; index < focus_count; ++index) {
      FocusRegionSpec focus;
      if (!reader.real3(focus.lower) || !reader.real3(focus.upper) ||
          !reader.real3(focus.target_spacing) ||
          !ordered_domain(focus.lower, focus.upper) ||
          !componentwise_at_least(focus.lower, model.mesh.lower) ||
          !componentwise_at_most(focus.upper, model.mesh.upper) ||
          focus.target_spacing.x <= 0.0 || focus.target_spacing.y <= 0.0 ||
          focus.target_spacing.z <= 0.0 ||
          !componentwise_at_least(focus.target_spacing,
                                  model.mesh.minimum_spacing) ||
          (model.mesh.has_base_spacing &&
           !componentwise_at_most(focus.target_spacing,
                                  model.mesh.base_spacing))) {
        return invalid_case(detail_wire);
      }
      model.mesh.focus_regions.push_back(focus);
    }
    if (!std::is_sorted(model.mesh.focus_regions.begin(),
                        model.mesh.focus_regions.end(), focus_less) ||
        std::adjacent_find(model.mesh.focus_regions.begin(),
                           model.mesh.focus_regions.end(), same_focus) !=
            model.mesh.focus_regions.end() ||
        !reader.u64(model.mesh.limits.max_global_cells) ||
        !reader.u64(model.mesh.limits.max_memory_bytes_per_rank) ||
        model.mesh.limits.max_global_cells == 0U ||
        model.mesh.limits.max_memory_bytes_per_rank == 0U) {
      return invalid_case(detail_wire);
    }
    if (reference_axes_wire(version)) {
      std::string path;
      fs::path parsed;
      if (!reader.text(path) || !valid_direct_name(path, ".dat", parsed)) {
        return invalid_case(detail_wire);
      }
      model.mesh.axes_file = std::move(parsed);
      const std::array<std::int32_t, 3U> cells{
          model.mesh.exact_cells.x, model.mesh.exact_cells.y,
          model.mesh.exact_cells.z};
      for (std::size_t axis = 0U;
           axis < model.mesh.runtime_faces.size(); ++axis) {
        std::uint64_t count = 0U;
        if (cells[axis] <= 0 || !reader.u64(count) ||
            count != static_cast<std::uint64_t>(cells[axis]) + 1U ||
            count > detail::kMaxWireBytes / sizeof(double)) {
          return invalid_case(detail_wire);
        }
        auto& faces = model.mesh.runtime_faces[axis];
        faces.resize(static_cast<std::size_t>(count));
        for (double& coordinate : faces) {
          if (!reader.real(coordinate)) {
            return invalid_case(detail_wire);
          }
        }
      }
    }
    for (BoundaryFaceSpec& face : model.boundaries) {
      if (!read_boundary(reader, face)) {
        return invalid_case(detail_wire);
      }
    }
    if (!read_transported_scalars(reader, model.transported_scalars) ||
        !read_solver(reader, model.solver,
                     pressure_algorithm_wire(version)) ||
        !read_schemes(reader, model.schemes) ||
        !read_time(reader, model.time) ||
        !read_thermophysics(reader, version, source, model.thermophysics) ||
        !reader.u16(data_count) || data_count > detail::kMaxReferencedFiles ||
        !reader.byte(geometry_tag) || geometry_tag > 3U || !reader.choice(fluid_side) ||
        (geometry_tag == 3U && model.time.scheme != TimeScheme::cn_be) ||
        (geometry_tag >= 2U && (!patch_wire || fluid_side != ImmersedFluidSide::outside)) ||
        (version != kLegacyWireVersion && version != kLegacyPressureAlgorithmWireVersion &&
         !reader.choice(reconstruction_policy)) ||
        (geometry_tag == 0U && fluid_side != ImmersedFluidSide::outside) ||
        (geometry_tag == 0U && reconstruction_policy != IbmReconstructionPolicy::strict_quadratic) ||
        static_cast<std::size_t>(data_count) +
                (geometry_tag == 1U ? 1U : 0U) +
                (reference_axes_wire(version) ? 2U : 1U) >
            detail::kMaxReferencedFiles) {
      return invalid_case(detail_wire);
    }
    if (!valid_canonical_mesh(model.mesh)) {
      return invalid_case(detail_wire);
    }
    model.data_files.reserve(data_count);
    for (std::uint16_t index = 0U; index < data_count; ++index) {
      std::string path;
      if (!reader.text(path)) {
        return invalid_case(detail_wire);
      }
      fs::path parsed;
      if (!valid_direct_name(path, ".d", parsed)) {
        return invalid_case(detail_wire);
      }
      model.data_files.push_back(std::move(parsed));
    }
    if (geometry_tag >= 2U) {
      model.immersed_boundary = ImmersedBoundarySpec{{}, fluid_side, reconstruction_policy};
      model.immersed_boundary->mirror_wall_pressure = geometry_tag == 3U;
    } else if (geometry_tag == 1U) {
      std::string path;
      fs::path parsed;
      if (!reader.text(path) || !valid_direct_name(path, ".stl", parsed)) {
        return invalid_case(detail_wire);
      }
      model.immersed_boundary = ImmersedBoundarySpec{
          std::move(parsed), fluid_side, reconstruction_policy};
    }
    if (has_reaction) {
      auto& r = model.reaction;
      std::string mechanism_file;
      if (!reader.choice(r.mode) || !reader.choice(r.representation) ||
          !reader.text(r.mechanism_sha256) || !reader.text(r.phase) || !reader.text(mechanism_file) ||
          !reader.real(r.analytic_rate_s) || !reader.real(r.analytic_cp_j_per_kg_k) ||
          !reader.real(r.relative_tolerance) || !reader.real(r.absolute_tolerance) ||
          !reader.u32(r.maximum_internal_steps) || !reader.real(r.mixing_c_z) ||
          !reader.real(r.turbulent_schmidt)) return invalid_case(detail_wire);
      r.mechanism_file = std::move(mechanism_file);
      if (r.mode == ReactionMode::esf_tpdf) {
        r.esf.emplace(); auto& e = *r.esf;
        std::uint32_t count{}, sign{}; std::uint8_t tcr_mode{};
        if (!reader.u32(e.fields) || !reader.u64(e.seed) || !reader.u32(count) || count > 1024) return invalid_case(detail_wire);
        e.initial_species_offsets.resize(count);
        for (double& v : e.initial_species_offsets) if (!reader.real(v)) return invalid_case(detail_wire);
        if (!reader.byte(tcr_mode) || !reader.u32(count) || count > 255) return invalid_case(detail_wire);
        const auto* entry=comb::tcr_by_tag(tcr_mode & 0x30);
        if (!entry) return invalid_case(detail_wire);
        e.tcr.model=entry->model;
        if (!case_id::decode(tcr_mode & ~0x30, e.tcr.mode)) return invalid_case(detail_wire);
        e.tcr.reactants.resize(count);
        for (auto& name : e.tcr.reactants) if (!reader.text(name)) return invalid_case(detail_wire);
        if (!reader.u32(count) || count > 255) return invalid_case(detail_wire);
        e.tcr.progress_weights.resize(count);
        for (double& v : e.tcr.progress_weights) if (!reader.real(v)) return invalid_case(detail_wire);
        if (!reader.u32(sign) || sign > 2 || !reader.real(e.tcr.weak_rate_threshold)) return invalid_case(detail_wire);
        e.tcr.initialization_sign = int(sign) - 1;
        if (dynamic_tcr_model(e.tcr.model) && !reader.text(e.tcr.fuel))
          return invalid_case(detail_wire);
        if (e.tcr.model == TcrModel::dyn711_v1 &&
            (!reader.text(e.tcr.mixture_fraction) || !reader.real(e.tcr.oxidizer_oxygen_mass_fraction)))
          return invalid_case(detail_wire);
      }
      if (r.mode == ReactionMode::none || !detail::valid_reaction_spec(r) ||
          std::size_t(data_count) + (geometry_tag == 1U ? 1U : 0U) + (reference_axes_wire(version) ? 2U : 1U) +
          (r.representation == ReactionSpec::Representation::direct_cantera ? 1U : 0U) > detail::kMaxReferencedFiles)
        return invalid_case(detail_wire);
    }
    if (has_spray) {
      model.spray.emplace();
      if (!detail::read_spray(reader, *model.spray))
        return invalid_case(detail_wire);
      model.spray->evaporation = evaporation;
    }
    if (patch_wire) {
      std::uint8_t marker_geometry = 0U;
      std::uint8_t has_inlets = 0U;
      if (!reader.byte(marker_geometry) || marker_geometry > 2U ||
          (geometry_tag >= 2U && !marker_geometry))
        return invalid_case(detail_wire);
      if (marker_geometry != 0U) {
        std::string path;
        fs::path parsed;
        if (!model.immersed_boundary || !model.mesh.has_exact_cells ||
            !reader.text(path) || !valid_direct_name(path, ".d", parsed) ||
            !reader.u64(model.immersed_boundary->marker_fingerprint) ||
            model.immersed_boundary->marker_fingerprint == 0U)
          return invalid_case(detail_wire);
        model.immersed_boundary->marker_file = std::move(parsed);
        if (marker_geometry == 2U) {
          auto& w = model.immersed_boundary->wall_zones.emplace();
          if (!model.immersed_boundary->mirror_wall_pressure || !detail::resolved_gas_heat(model) ||
              !reader.text(path) || !valid_direct_name(path, ".d", w.path) ||
              !reader.u64(w.bytes) || !w.bytes || w.bytes > detail::kMaxReferencedFileBytes ||
              !reader.u64(w.fingerprint) || !w.fingerprint) return invalid_case(detail_wire);
        }
        if (!detail::marker_spray_supported(model)) return invalid_case(detail_wire);
      }
      if (!reader.byte(has_inlets)) return invalid_case(detail_wire);
      const bool faces=(has_inlets & kInletFaces)!=0;
      const unsigned kind=has_inlets & ~unsigned(kInletFaces);
      if ((kind!=0U && kind!=1U && kind!=kProfiledInlets) ||
          (!marker_geometry && (faces || !kind)) || (faces && !kind))
        return invalid_case(detail_wire);
      if (kind) {
        auto& spec=model.patch_inlets.emplace();
        if (!read_patch_inlets(reader, spec, kind == kProfiledInlets)) return invalid_case(detail_wire);
        if (faces) {
          auto& t=spec.faces.emplace();
          std::string name;
          if (!reader.text(name) || !valid_direct_name(name,".d",t.path) || !reader.u64(t.bytes) ||
              !t.bytes || t.bytes>detail::kMaxReferencedFileBytes || !reader.u64(t.fingerprint) ||
              !t.fingerprint) return invalid_case(detail_wire);
        }
        if (!valid_patch_inlets(model)) return invalid_case(detail_wire);
      }
      if (static_cast<std::size_t>(data_count) + marker_geometry + (has_inlets ? 1U : 0U) +
          (geometry_tag == 1U ? 1U : 0U) + (reference_axes_wire(version) ? 2U : 1U) >
          detail::kMaxReferencedFiles)
        return invalid_case(detail_wire);
    }
    if ((source && !model.has_mechanism_file()) ||
        (model.gas_material && (!source || has_reaction)))
      return invalid_case(detail_wire);
    if (!reader.u64(model.fingerprint) || model.fingerprint == 0U ||
        (model.time.scheme == TimeScheme::cn_be &&
         (!reader.u64(model.legacy_time_fingerprint) ||
          model.legacy_time_fingerprint == 0U ||
          model.legacy_time_fingerprint == model.fingerprint)) ||
        !read_cold_stopping(reader, model) ||
        (cfl_band_wire && !read_cfl_band(reader, model.time)) ||
        !valid_fuels(model) || !unique_reference_paths(model) ||
        model.data_files.size() + (model.spray ? 1U : 0U) +
                (model.patch_inlets && !model.patch_inlets->windows() ? 1U : 0U) +
                (model.immersed_boundary && model.immersed_boundary->marker_file ? 1U : 0U) +
                (model.immersed_boundary && model.immersed_boundary->wall_zones ? 1U : 0U) +
                (model.has_mechanism_file() ? 1U : 0U) +
                (geometry_tag == 1U ? 1U : 0U) +
                (reference_axes_wire(version) ? 2U : 1U) >
            detail::kMaxReferencedFiles ||
        !reader.finished()) {
      return invalid_case(detail_wire);
    }
    if (!detail::valid_gas_prandtl(model)) return invalid_case(detail_wire);
    model.solver.reference_outer_iterations = reference_outer_iterations;
    if (reference_outer_iterations != 0U && model.time.scheme != TimeScheme::cn_be)
      return invalid_case(detail_wire);
    model.solver.coupling = effective_coupling(model.time.scheme, model.solver.coupling);
    out = std::move(model);
    return {};
  } catch (...) {
    return {StatusCode::allocation_failure, detail_wire};
  }
}

}  // namespace hundun::case_input
