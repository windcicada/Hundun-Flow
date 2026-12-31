// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "data_case_ids.hpp"
#include "io_case_wire_detail.hpp"
#include "chem_control_detail.hpp"
#include "app_spray_detail.hpp"
#include "pdf_mix_registry_detail.hpp"
#include "thermo_input_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <string_view>
#include <utility>
#include <vector>

namespace hundun::case_input {

class WireWriter {
 public:
  void byte(std::uint8_t value) { bytes_.push_back(value); }

  template<class T> void choice(T value, std::uint8_t flags = 0U) {
    static_assert(case_id::round_trips<T>(), "invalid case mapping");
    const auto code = case_id::encode(value);
    if (code == case_id::unknown) valid_ = false;
    byte(code | flags);
  }

  void u16(std::uint16_t value) {
    byte(static_cast<std::uint8_t>(value & 0xffU));
    byte(static_cast<std::uint8_t>((value >> 8U) & 0xffU));
  }

  void u32(std::uint32_t value) {
    for (unsigned int shift = 0U; shift < 32U; shift += 8U) {
      byte(static_cast<std::uint8_t>((value >> shift) & 0xffU));
    }
  }

  void u64(std::uint64_t value) {
    for (unsigned int shift = 0U; shift < 64U; shift += 8U) {
      byte(static_cast<std::uint8_t>((value >> shift) & 0xffU));
    }
  }

  void i32(std::int32_t value) {
    u32(static_cast<std::uint32_t>(value));
  }

  void real(double value) {
    if (value == 0.0) {
      value = 0.0;
    }
    std::uint64_t bits = 0U;
    std::memcpy(&bits, &value, sizeof(bits));
    u64(bits);
  }

  void real3(const Real3& value) {
    real(value.x);
    real(value.y);
    real(value.z);
  }

  bool text(std::string_view value) {
    if (value.size() > std::numeric_limits<std::uint16_t>::max()) {
      return false;
    }
    u16(static_cast<std::uint16_t>(value.size()));
    bytes_.insert(bytes_.end(), value.begin(), value.end());
    return bytes_.size() <= detail::kMaxWireBytes;
  }

  std::vector<std::uint8_t> take() && {
    if (!valid_) return {};
    return std::move(bytes_);
  }

 private:
  bool valid_{true};
  std::vector<std::uint8_t> bytes_;
};

static bool write_fuels(WireWriter& writer, const ReactionSpec& reaction) {
  writer.byte((reaction.generated_rates ? 1U : 0U) | (reaction.mass_tolerances ? 2U : 0U));
  writer.byte(reaction.unscreened ? 1U : 0U);
  writer.u16(static_cast<std::uint16_t>(reaction.fuels.size()));
  for (const auto& stream : reaction.fuels) {
    if (!writer.text(stream.basis) || !writer.text(stream.face)) return false;
    writer.i32(stream.patch);
    writer.byte(stream.bilger_reference ? 1U : 0U);
    writer.real(*stream.minimum_kmol_per_kg);
    writer.u16(static_cast<std::uint16_t>(stream.composition.size()));
    for (const auto& [name, amount] : stream.composition) {
      if (!writer.text(name)) return false;
      writer.real(amount);
    }
    writer.u16(static_cast<std::uint16_t>(stream.combustibles.size()));
    for (const auto& name : stream.combustibles)
      if (!writer.text(name)) return false;
  }
  return true;
}

void write_boundary(WireWriter& writer, const BoundaryFaceSpec& face) {
  writer.choice(face.flow_kind);
  writer.choice(face.thermal_kind);
  writer.real3(face.velocity);
  writer.real3(face.direction);
  writer.real3(face.backflow_velocity);
  writer.real(face.mass_flow_rate);
  writer.real(face.pressure);
  writer.real(face.temperature);
  writer.real(face.total_pressure);
  writer.real(face.total_temperature);
  writer.real(face.backflow_temperature);
  writer.real(face.heat_flux);
  writer.real(face.relaxation);
  writer.real(face.mach_limit);
  writer.byte(face.allow_backflow ? 1U : 0U);
  writer.u16(static_cast<std::uint16_t>(face.scalars.size()));
  for (const ScalarBoundarySpec& scalar : face.scalars) {
    static_cast<void>(writer.text(scalar.stable_name));
    writer.choice(scalar.kind);
    writer.real(scalar.value);
    writer.choice(scalar.backflow_kind);
    writer.real(scalar.backflow_value);
  }
}

void write_transported_scalars(
    WireWriter& writer,
    const std::vector<TransportedScalarSpec>& scalars) {
  writer.u16(static_cast<std::uint16_t>(scalars.size()));
  for (const TransportedScalarSpec& scalar : scalars) {
    static_cast<void>(writer.text(scalar.stable_name));
    writer.choice(scalar.role);
    writer.real(scalar.molecular_schmidt);
    writer.real(scalar.turbulent_schmidt);
  }
}

void write_patch_inlets(WireWriter& writer, const PatchInletsSpec& value, bool profiled) {
  writer.text(value.labels_file.generic_string());
  writer.u64(value.labels_fingerprint);
  writer.u16(static_cast<std::uint16_t>(value.patches.size()));
  for (const PatchInletSpec& patch : value.patches) {
    writer.i32(patch.label);
    writer.byte(patch.face);
    writer.byte(patch.immersed ? 1U : patch.rows.empty() ? 0U : 2U);
    write_boundary(writer, patch.boundary);
    if (!patch.rows.empty()) {
      writer.u32(static_cast<std::uint32_t>(patch.rows.size()));
      for (const auto& row : patch.rows) for(auto edge : row) writer.i32(edge);
    } else if (value.windows()) for (auto n : patch.window) writer.i32(n);
    if (profiled) {
      writer.byte(patch.swirl ? 1U : 0U);
      if (patch.swirl) {
        for (double x : patch.swirl->center_m) writer.real(x);
        writer.real(patch.swirl->radius_m);
        writer.real(patch.swirl->tangential_to_normal);
      }
    }
  }
}

void write_solver(WireWriter &writer, const SolverSpec &value, bool extended) {
  writer.real(value.pressure.absolute_tolerance);
  writer.real(value.pressure.relative_tolerance);
  writer.u32(value.pressure.maximum_iterations);
  writer.u32(value.pressure.true_residual_interval);
  if (extended) {
    writer.choice(value.pressure.algorithm);
    writer.choice(value.pressure.mg_correction_scaling);
  }
  writer.u32(value.pressure.krylov_restart);
  writer.real(value.terminal.eos);
  writer.real(value.terminal.continuity);
  writer.real(value.terminal.closed_mass);
  writer.real(value.terminal.gauge);
}

void write_schemes(WireWriter& writer, const SchemeSpec& value) {
  writer.choice(value.momentum);
  writer.choice(value.enthalpy);
  writer.choice(value.species);
  writer.choice(value.passive_scalar);
  writer.choice(value.diffusion);
  writer.real(value.limiter);
}

void write_time(WireWriter& writer, const TimeControlSpec& value) {
  writer.choice(value.control);
  writer.choice(value.scheme);
  writer.real(value.initial_dt);
  writer.real(value.minimum_dt);
  writer.real(value.maximum_dt);
  writer.real(value.convective_cfl);
  writer.real(value.viscous_cfl);
  writer.real(value.thermal_cfl);
  writer.real(value.species_cfl);
  writer.real(value.acoustic_cfl);
  writer.real(value.maximum_growth);
  writer.real(value.retry_factor);
  writer.u32(value.maximum_retries);
  writer.real(value.minimum_bdf_ratio);
  writer.real(value.maximum_bdf_ratio);
}

void write_thermophysics(WireWriter& writer,
                         const ThermophysicalSpec& value) {
  static_cast<void>(writer.text(value.data_file.generic_string()));
  writer.real(value.minimum_temperature);
  writer.real(value.maximum_temperature);
  writer.real(value.temperature_relative_tolerance);
  writer.u32(value.maximum_temperature_iterations);
  writer.real(value.closed_mass_relative_tolerance);
  writer.u32(value.maximum_closed_mass_iterations);
  writer.real(value.maximum_closed_mass_relative_step);
  writer.u16(static_cast<std::uint16_t>(value.species.size()));
  for (const SpeciesThermophysicalSpec& species : value.species) {
    static_cast<void>(writer.text(species.stable_name));
    writer.real(species.molecular_weight);
    writer.real(species.temperature_switch);
    for (const double coefficient : species.nasa7_low) {
      writer.real(coefficient);
    }
    for (const double coefficient : species.nasa7_high) {
      writer.real(coefficient);
    }
    if (species.source_cp_over_r) {
      writer.real((*species.source_cp_over_r)[0]);
      writer.real((*species.source_cp_over_r)[1]);
    }
    writer.choice(species.transport_law);
    writer.real(species.viscosity_reference);
    writer.real(species.transport_reference_temperature);
    writer.real(species.sutherland_temperature);
    writer.real(species.prandtl);
    writer.real(species.conductivity);
    if (species.transport_law == TransportLaw::perry) {
      writer.real(species.critical_temperature);
      writer.real(species.critical_pressure);
    }
  }
}

Status serialize_model(const ValidatedModel& model,
                       std::vector<std::uint8_t>& out) {
  try {
    const bool marker_geometry = model.immersed_boundary &&
        model.immersed_boundary->marker_file.has_value();
    const bool has_stl = model.immersed_boundary && !model.immersed_boundary->stl_file.empty();
    const bool mirror = model.immersed_boundary && model.immersed_boundary->mirror_wall_pressure;
    const bool heated = model.immersed_boundary && model.immersed_boundary->wall_zones;
    if (heated) {
      fs::path path;
      const auto& w = *model.immersed_boundary->wall_zones;
      if (!mirror || !detail::resolved_gas_heat(model) || !w.bytes ||
          w.bytes > detail::kMaxReferencedFileBytes || !w.fingerprint ||
          !valid_direct_name(w.path.generic_string(), ".d", path)) return invalid_case(detail_wire);
    }
    if (mirror && (has_stl || !marker_geometry || model.time.scheme != TimeScheme::cn_be))
      return invalid_case(detail_wire);
    if (model.immersed_boundary && !has_stl &&
        (!marker_geometry ||
         model.immersed_boundary->fluid_side != ImmersedFluidSide::outside))
      return invalid_case(detail_wire);
    if (!detail::marker_spray_supported(model)) return invalid_case(detail_wire);
    if (marker_geometry) {
      fs::path marker_path;
      if (!model.mesh.has_exact_cells ||
          model.immersed_boundary->marker_fingerprint == 0U ||
          !valid_direct_name(model.immersed_boundary->marker_file->generic_string(),
                             ".d", marker_path))
        return invalid_case(detail_wire);
    } else if (model.immersed_boundary &&
               model.immersed_boundary->marker_fingerprint != 0U) {
      return invalid_case(detail_wire);
    }
    if ((model.thermophysics.fixed_pressure_pa > 0 &&
         model.pressure_reference != PressureReferenceKind::boundary_absolute) ||
        !detail::valid_reaction_spec(model.reaction) || !valid_fuels(model) ||
        (model.spray && !detail::valid_spray_spec(*model.spray)) ||
        !valid_canonical_mesh(model.mesh) ||
        !case_id::known(model.pressure_reference) ||
        !valid_solver(model.solver) || !valid_schemes(model.schemes) ||
        !valid_time(model.time) ||
        (model.solver.coupling == CouplingKind::outer_corrected &&
         model.time.scheme != TimeScheme::cn_be) ||
        ((model.solver.cold_stopping || model.solver.reference_outer_iterations != 0U) &&
         model.time.scheme != TimeScheme::cn_be) ||
        (model.time.scheme == TimeScheme::cn_be
             ? model.legacy_time_fingerprint == 0U ||
                   model.legacy_time_fingerprint == model.fingerprint
             : model.legacy_time_fingerprint != 0U) ||
        !valid_patch_inlets(model) ||
        !valid_transported_scalars(model.transported_scalars) ||
        model.mesh.focus_regions.size() > detail::kMaxFocusRegions ||
        model.mesh.focus_regions.size() >
            std::numeric_limits<std::uint16_t>::max() ||
        model.data_files.size() > detail::kMaxReferencedFiles ||
        model.data_files.size() + (model.spray ? 1U : 0U) +
                (model.has_mechanism_file() ? 1U : 0U) +
                (marker_geometry ? 1U : 0U) + (heated ? 1U : 0U) +
                (model.patch_inlets && !model.patch_inlets->windows() ? 1U : 0U) +
                (has_stl ? 1U : 0U) +
                (model.mesh.kind == GeometryKind::runtime_axes_v1 ? 2U
                                                                        : 1U) >
            detail::kMaxReferencedFiles ||
        model.data_files.size() > std::numeric_limits<std::uint16_t>::max() ||
        (model.immersed_boundary.has_value() &&
         !case_id::known(model.immersed_boundary->reconstruction_policy)) ||
        !unique_reference_paths(model)) {
      return invalid_case(detail_wire);
    }
    fs::path thermophysical_path;
    if (!valid_direct_name(model.thermophysics.data_file.generic_string(),
                           ".d", thermophysical_path) ||
        !detail::valid_thermophysical_spec(model.thermophysics) ||
        detail::thermophysical_spec_fingerprint(model.thermophysics) == 0U ||
        !thermophysics_compatible_with_reference_axes(
            model.thermophysics,
            model.mesh.kind == GeometryKind::runtime_axes_v1)) {
      return invalid_case(detail_wire);
    }
    if (model.mesh.kind == GeometryKind::runtime_axes_v1) {
      fs::path axes_path;
      if (!valid_direct_name(model.mesh.axes_file.generic_string(), ".dat",
                             axes_path)) {
        return invalid_case(detail_wire);
      }
    }
    for (const BoundaryFaceSpec& face : model.boundaries) {
      if (!valid_boundary(face)) {
        return invalid_case(detail_wire);
      }
    }
    const bool extended_solver =
        model.solver.pressure.algorithm != LinearAlgorithm::fgmres ||
        model.solver.pressure.mg_correction_scaling !=
            MgCorrectionScaling::residual_minimizing;
    if (!detail::valid_gas_prandtl(model)) return invalid_case(detail_wire);
    WireWriter writer;
    const auto& activation=model.reaction;
    if (activation.min_explicit || activation.max_explicit) {
      writer.byte(kActivationWireVersion);
      writer.byte(activation.min_explicit | (activation.max_explicit << 1));
      writer.real(activation.reaction_range.minimum_k);
      writer.real(activation.reaction_range.maximum_k);
    }
    if (model.turbulent_prandtl) {
      writer.byte(kHeatWireVersion);
      writer.real(*model.turbulent_prandtl);
    }
    const bool source=model.thermophysics.species.front().source_cp_over_r.has_value();
    for (const auto& item:model.thermophysics.species)
      if (source!=item.source_cp_over_r.has_value()) return invalid_case(detail_wire);
    if ((!source && model.thermophysics.mixture_transport) ||
        (model.thermophysics.mixture_diffusion && !model.thermophysics.mixture_transport))
      return invalid_case(detail_wire);
    if (model.gas_material) {
      const auto& gas=*model.gas_material;
      if (!source || model.reaction.mode!=ReactionMode::none || !detail::valid_gas_material(gas))
        return invalid_case(detail_wire);
      writer.byte(kPhaseWireVersion);
      if (!writer.text(gas.file.generic_string()) || !writer.text(gas.sha256) ||
          !writer.text(gas.phase) || !writer.text(gas.closure)) return invalid_case(detail_wire);
    }
    if (source) {
      if (!model.has_mechanism_file()) return invalid_case(detail_wire);
      writer.byte(model.thermophysics.mixture_diffusion ? kDiffusionWireVersion :
                  model.thermophysics.mixture_transport ? kMixtureWireVersion : kMaterialWireVersion);
    }
    if (!model.reaction.fuels.empty() || model.reaction.generated_rates ||
        model.reaction.unscreened) {
      writer.byte(kFuelWireVersion);
      if (!write_fuels(writer, model.reaction)) return invalid_case(detail_wire);
    }
    if (model.solver.reference_outer_iterations != 0U) {
      writer.byte(kReferenceOuterWireVersion);
      writer.u32(model.solver.reference_outer_iterations);
    }
    if (model.time.convective_cfl_definition != ConvectiveCflDefinition::outgoing_sum) {
      writer.byte(kCflDefinitionWireVersion);
      writer.choice(model.time.convective_cfl_definition);
    }
    if (model.spray && model.spray->evaporation != spray::EvaporationModel::abramzon_sirignano) {
      writer.byte(kSprayEvaporationWireVersion);
      writer.choice(model.spray->evaporation);
    }
    if (model.turbulence == TurbulenceKind::smagorinsky) {
      if (!std::isfinite(model.smagorinsky_coefficient) || model.smagorinsky_coefficient < 0.0)
        return invalid_case(detail_wire);
      writer.byte(kSmagorinskyWireVersion);
      writer.real(model.smagorinsky_coefficient);
    }
    if (model.time.convective_cfl_margin > 0.0) writer.byte(kCflBandWireVersion);
    const bool simple = model.solver.coupling == CouplingKind::simple;
    const bool reference_axes =
        model.mesh.kind == GeometryKind::runtime_axes_v1;
    const bool extensions = model.patch_inlets || marker_geometry;
    if (extensions) writer.byte(kPatchInletsWireVersion);
    writer.byte(
        (model.spray ? kSprayWireFlag : 0U) |
        (model.reaction.mode != ReactionMode::none ? kReactionWireFlag : 0U) |
        (reference_axes
             ? (simple
                    ? (extended_solver
                           ? kReferenceAxesSimplePressureAlgorithmWireVersion
                           : kReferenceAxesSimpleWireVersion)
                    : (extended_solver ? kReferenceAxesPressureAlgorithmWireVersion
                                       : kReferenceAxesWireVersion))
             : (simple ? (extended_solver ? kSimplePressureAlgorithmWireVersion
                                          : kSimpleWireVersion)
                       : (extended_solver ? kPressureAlgorithmWireVersion
                                          : kWireVersion))));
    writer.choice(model.mesh.kind);
    writer.choice(model.turbulence);
    writer.choice(model.pressure_reference,
                  model.thermophysics.fixed_pressure_pa > 0 ? 0x10 : 0);
    if (model.thermophysics.fixed_pressure_pa > 0) writer.real(model.thermophysics.fixed_pressure_pa);
    writer.real3(model.mesh.lower);
    writer.real3(model.mesh.upper);
    writer.byte(model.mesh.has_exact_cells ? 1U : 0U);
    if (model.mesh.has_exact_cells) {
      writer.i32(model.mesh.exact_cells.x);
      writer.i32(model.mesh.exact_cells.y);
      writer.i32(model.mesh.exact_cells.z);
    }
    writer.byte(model.mesh.has_base_spacing ? 1U : 0U);
    if (model.mesh.has_base_spacing) {
      writer.real3(model.mesh.base_spacing);
    }
    writer.real3(model.mesh.minimum_spacing);
    writer.real(model.mesh.max_growth_ratio);
    writer.u16(static_cast<std::uint16_t>(model.mesh.focus_regions.size()));
    for (const FocusRegionSpec& focus : model.mesh.focus_regions) {
      writer.real3(focus.lower);
      writer.real3(focus.upper);
      writer.real3(focus.target_spacing);
    }
    writer.u64(model.mesh.limits.max_global_cells);
    writer.u64(model.mesh.limits.max_memory_bytes_per_rank);
    if (reference_axes) {
      if (!writer.text(model.mesh.axes_file.generic_string())) {
        return invalid_case(detail_wire);
      }
      for (const auto& axis : model.mesh.runtime_faces) {
        writer.u64(static_cast<std::uint64_t>(axis.size()));
        for (const double coordinate : axis) {
          writer.real(coordinate);
        }
      }
    }
    for (const BoundaryFaceSpec& face : model.boundaries) {
      write_boundary(writer, face);
    }
    write_transported_scalars(writer, model.transported_scalars);
    write_solver(writer, model.solver, extended_solver);
    write_schemes(writer, model.schemes);
    write_time(writer, model.time);
    write_thermophysics(writer, model.thermophysics);
    writer.u16(static_cast<std::uint16_t>(model.data_files.size()));
    // Existing no-wall (0) and STL with optional markers (1) are unchanged.
    // 2 retains the historical marker pressure differences. 3 reflects
    // pressure at the Cartesian face and has a distinct restart identity.
    writer.byte(has_stl ? 1U : mirror ? 3U : marker_geometry ? 2U : 0U);
    writer.choice(model.immersed_boundary ? model.immersed_boundary->fluid_side
                                         : ImmersedFluidSide::outside);
    writer.choice(model.immersed_boundary ? model.immersed_boundary->reconstruction_policy
                                         : IbmReconstructionPolicy::strict_quadratic);
    for (const fs::path& path : model.data_files) {
      if (!writer.text(path.generic_string())) {
        return invalid_case(detail_wire);
      }
    }
    if (has_stl && !writer.text(model.immersed_boundary->stl_file.generic_string())) {
      return invalid_case(detail_wire);
    }
    if (model.reaction.mode != ReactionMode::none) {
      const auto& r = model.reaction;
      writer.choice(r.mode);
      writer.choice(r.representation);
      if (!writer.text(r.mechanism_sha256) || !writer.text(r.phase) ||
          !writer.text(r.mechanism_file.generic_string())) return invalid_case(detail_wire);
      writer.real(r.analytic_rate_s); writer.real(r.analytic_cp_j_per_kg_k);
      writer.real(r.relative_tolerance); writer.real(r.absolute_tolerance);
      writer.u32(r.maximum_internal_steps);
      writer.real(r.mixing_c_z); writer.real(r.turbulent_schmidt);
      if (r.esf) {
        const auto& e = *r.esf;
        writer.u32(e.fields); writer.u64(e.seed);
        writer.u32(static_cast<std::uint32_t>(e.initial_species_offsets.size()));
        for (double v : e.initial_species_offsets) writer.real(v);
        const auto* entry = comb::tcr_entry(e.tcr.model);
        if (!entry) return invalid_case(detail_wire);
        writer.choice(e.tcr.mode, entry->tag);
        writer.u32(static_cast<std::uint32_t>(e.tcr.reactants.size()));
        for (const auto& name : e.tcr.reactants)
          if (!writer.text(name)) return invalid_case(detail_wire);
        writer.u32(static_cast<std::uint32_t>(e.tcr.progress_weights.size()));
        for (double v : e.tcr.progress_weights) writer.real(v);
        writer.u32(static_cast<std::uint32_t>(e.tcr.initialization_sign + 1));
        writer.real(e.tcr.weak_rate_threshold);
        if (dynamic_tcr_model(e.tcr.model) && !writer.text(e.tcr.fuel))
          return invalid_case(detail_wire);
        if (e.tcr.model == TcrModel::dyn711_v1) {
          if(!writer.text(e.tcr.mixture_fraction))return invalid_case(detail_wire);
          writer.real(e.tcr.oxidizer_oxygen_mass_fraction);
        }
      }
    }
    if (model.spray && !detail::write_spray(writer, *model.spray))
      return invalid_case(detail_wire);
    if (extensions) {
      writer.byte(heated ? 2U : marker_geometry ? 1U : 0U);
      if (marker_geometry) {
        writer.text(model.immersed_boundary->marker_file->generic_string());
        writer.u64(model.immersed_boundary->marker_fingerprint);
        if (heated) {
          const auto& w = *model.immersed_boundary->wall_zones;
          if (!writer.text(w.path.generic_string())) return invalid_case(detail_wire);
          writer.u64(w.bytes);
          writer.u64(w.fingerprint);
        }
      }
      if (model.patch_inlets) {
        const auto& inlets = *model.patch_inlets;
        const bool profiled = std::any_of(inlets.patches.begin(), inlets.patches.end(),
            [](const PatchInletSpec& p) { return p.swirl.has_value(); });
        writer.byte((profiled ? kProfiledInlets : 1U) | (inlets.faces ? kInletFaces : 0U));
        write_patch_inlets(writer, inlets, profiled);
        if (inlets.faces) {
          const auto& t=*inlets.faces;
          if (!writer.text(t.path.generic_string())) return invalid_case(detail_wire);
          writer.u64(t.bytes);
          writer.u64(t.fingerprint);
        }
      } else writer.byte(0U);
    }
    writer.u64(model.fingerprint);
    if (model.time.scheme == TimeScheme::cn_be)
      writer.u64(model.legacy_time_fingerprint);
    if (model.time.scheme == TimeScheme::cn_be)
      writer.byte(model.solver.cold_stopping ? 1U : 0U);
    if (model.solver.cold_stopping) {
      const auto& stopping = *model.solver.cold_stopping;
      writer.u64(UINT64_C(0x434e424553544f31));
      writer.real(stopping.reference_time);
      writer.real(stopping.momentum);
      writer.real(stopping.enthalpy);
      writer.real(stopping.species);
    }
    if (model.time.convective_cfl_margin > 0.0) {
      writer.u64(UINT64_C(0x43464c42414e4431));
      writer.real(model.time.convective_cfl_margin);
    }
    std::vector<std::uint8_t> candidate = std::move(writer).take();
    if (candidate.empty() || candidate.size() > detail::kMaxWireBytes) {
      return invalid_case(detail_wire);
    }
    out = std::move(candidate);
    return {};
  } catch (...) {
    return {StatusCode::allocation_failure, detail_wire};
  }
}

}  // namespace hundun::case_input
