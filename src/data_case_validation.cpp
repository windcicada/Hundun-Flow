// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "data_case_ids.hpp"
#include "data_case_name_detail.hpp"
#include "bc_swirl_detail.hpp"
#include "bc_inlet_rows_detail.hpp"
#include "io_case_detail.hpp"
#include "data_feed_detail.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <set>
#include <string>
#include <string_view>
#include <unordered_set>
#include <type_traits>
#include <utility>
#include <vector>

namespace hundun::case_input {

bool thermophysics_compatible_with_reference_axes(
    const ThermophysicalSpec& thermophysics, bool reference_axes) noexcept {
  return reference_axes ||
         std::none_of(
             thermophysics.species.begin(), thermophysics.species.end(),
             [](const SpeciesThermophysicalSpec& species) {
               return species.transport_law == TransportLaw::nasa_air;
             });
}

// Early input dialects used a vendor namespace before the format name.
bool format_name(std::string_view value, std::string_view name) noexcept {
  if (value==name) return true;
  if (value.size()<=name.size()+1) return false;
  const auto prefix=value.size()-name.size()-1;
  return value[prefix]=='_' && value.substr(prefix+1)==name &&
      std::all_of(value.begin(),value.begin()+prefix,[](unsigned char c) {
        return (c>='a' && c<='z') || (c>='A' && c<='Z');
      });
}

bool ordered_domain(const Real3& lower, const Real3& upper) noexcept {
  return lower.x < upper.x && lower.y < upper.y && lower.z < upper.z &&
         std::isfinite(upper.x - lower.x) &&
         std::isfinite(upper.y - lower.y) &&
         std::isfinite(upper.z - lower.z);
}

bool componentwise_at_least(const Real3& value,
                            const Real3& minimum) noexcept {
  return value.x >= minimum.x && value.y >= minimum.y &&
         value.z >= minimum.z;
}

bool componentwise_at_most(const Real3& value,
                           const Real3& maximum) noexcept {
  return value.x <= maximum.x && value.y <= maximum.y &&
         value.z <= maximum.z;
}

bool same_real3(const Real3& left, const Real3& right) noexcept {
  return left.x == right.x && left.y == right.y && left.z == right.z;
}

bool focus_less(const FocusRegionSpec& left,
                const FocusRegionSpec& right) noexcept {
  const std::array<double, 9U> lhs{left.lower.x, left.lower.y, left.lower.z,
                                  left.upper.x, left.upper.y, left.upper.z,
                                  left.target_spacing.x,
                                  left.target_spacing.y,
                                  left.target_spacing.z};
  const std::array<double, 9U> rhs{right.lower.x, right.lower.y, right.lower.z,
                                  right.upper.x, right.upper.y, right.upper.z,
                                  right.target_spacing.x,
                                  right.target_spacing.y,
                                  right.target_spacing.z};
  return std::lexicographical_compare(lhs.begin(), lhs.end(), rhs.begin(),
                                      rhs.end());
}

bool same_focus(const FocusRegionSpec& left,
                const FocusRegionSpec& right) noexcept {
  return same_real3(left.lower, right.lower) &&
         same_real3(left.upper, right.upper) &&
         same_real3(left.target_spacing, right.target_spacing);
}

bool exact_cell_count_within_limit(const CartesianMeshSpec& mesh) noexcept {
  if (!mesh.has_exact_cells) {
    return true;
  }
  if (mesh.exact_cells.x <= 0 || mesh.exact_cells.y <= 0 ||
      mesh.exact_cells.z <= 0) {
    return false;
  }
  const auto x = static_cast<std::uint64_t>(mesh.exact_cells.x);
  const auto y = static_cast<std::uint64_t>(mesh.exact_cells.y);
  const auto z = static_cast<std::uint64_t>(mesh.exact_cells.z);
  if (x == 0U || y == 0U || z == 0U ||
      x > std::numeric_limits<std::uint64_t>::max() / y) {
    return false;
  }
  const std::uint64_t xy = x * y;
  return xy <= std::numeric_limits<std::uint64_t>::max() / z &&
         xy * z <= mesh.limits.max_global_cells;
}

bool valid_canonical_mesh(const CartesianMeshSpec& mesh) noexcept {
  if (!ordered_domain(mesh.lower, mesh.upper) ||
      mesh.minimum_spacing.x <= 0.0 || mesh.minimum_spacing.y <= 0.0 ||
      mesh.minimum_spacing.z <= 0.0 ||
      !std::isfinite(mesh.max_growth_ratio) ||
      mesh.max_growth_ratio < 1.0 || mesh.limits.max_global_cells == 0U ||
      mesh.limits.max_memory_bytes_per_rank == 0U ||
      !exact_cell_count_within_limit(mesh) ||
      mesh.focus_regions.size() > detail::kMaxFocusRegions) {
    return false;
  }
  if (mesh.kind == GeometryKind::uniform) {
    if (!mesh.axes_file.empty() ||
        std::any_of(mesh.runtime_faces.begin(),
                    mesh.runtime_faces.end(),
                    [](const auto& axis) { return !axis.empty(); }) ||
        !mesh.has_exact_cells || mesh.has_base_spacing ||
        !mesh.focus_regions.empty() || mesh.max_growth_ratio != 1.0) {
      return false;
    }
    const Real3 widths{
        (mesh.upper.x - mesh.lower.x) /
            static_cast<double>(mesh.exact_cells.x),
        (mesh.upper.y - mesh.lower.y) /
            static_cast<double>(mesh.exact_cells.y),
        (mesh.upper.z - mesh.lower.z) /
            static_cast<double>(mesh.exact_cells.z)};
    return std::isfinite(widths.x) && std::isfinite(widths.y) &&
           std::isfinite(widths.z) &&
           componentwise_at_most(mesh.minimum_spacing, widths);
  }
  if ((mesh.kind != GeometryKind::tensor_stretched &&
       mesh.kind != GeometryKind::runtime_axes_v1) ||
      !mesh.has_base_spacing ||
      !componentwise_at_least(mesh.base_spacing, mesh.minimum_spacing)) {
    return false;
  }
  for (const FocusRegionSpec& focus : mesh.focus_regions) {
    if (!ordered_domain(focus.lower, focus.upper) ||
        !componentwise_at_least(focus.lower, mesh.lower) ||
        !componentwise_at_most(focus.upper, mesh.upper) ||
        focus.target_spacing.x <= 0.0 || focus.target_spacing.y <= 0.0 ||
        focus.target_spacing.z <= 0.0 ||
        !componentwise_at_least(focus.target_spacing,
                                mesh.minimum_spacing) ||
        !componentwise_at_most(focus.target_spacing, mesh.base_spacing)) {
      return false;
    }
  }
  if (!std::is_sorted(mesh.focus_regions.begin(), mesh.focus_regions.end(),
                      focus_less) ||
      std::adjacent_find(mesh.focus_regions.begin(),
                         mesh.focus_regions.end(), same_focus) !=
          mesh.focus_regions.end()) {
    return false;
  }
  if (mesh.kind == GeometryKind::tensor_stretched) {
    return mesh.axes_file.empty() &&
           std::all_of(mesh.runtime_faces.begin(),
                       mesh.runtime_faces.end(),
                       [](const auto& axis) { return axis.empty(); });
  }
  if (mesh.axes_file.empty() || !mesh.has_exact_cells) {
    return false;
  }
  const std::array<std::int32_t, 3U> cells{
      mesh.exact_cells.x, mesh.exact_cells.y, mesh.exact_cells.z};
  const std::array<double, 3U> lower{mesh.lower.x, mesh.lower.y, mesh.lower.z};
  const std::array<double, 3U> upper{mesh.upper.x, mesh.upper.y, mesh.upper.z};
  std::uint64_t face_count = 0U;
  for (std::size_t axis = 0U; axis < mesh.runtime_faces.size(); ++axis) {
    const auto& faces = mesh.runtime_faces[axis];
    if (cells[axis] <= 0 ||
        faces.size() != static_cast<std::size_t>(cells[axis]) + 1U ||
        faces.front() != lower[axis] || faces.back() != upper[axis] ||
        faces.size() > std::numeric_limits<std::uint64_t>::max() - face_count) {
      return false;
    }
    face_count += static_cast<std::uint64_t>(faces.size());
    double previous = 0.0;
    for (std::size_t index = 0U; index < faces.size(); ++index) {
      const double coordinate = faces[index];
      if (!std::isfinite(coordinate) ||
          coordinate != static_cast<double>(static_cast<float>(coordinate)) ||
          (index != 0U && !(previous < coordinate))) {
        return false;
      }
      previous = coordinate;
    }
  }
  return face_count <= mesh.limits.max_memory_bytes_per_rank / sizeof(double);
}

bool valid_name(std::string_view value) noexcept {
  return hundun::detail::scalar_name(value, kMaxStableNameBytes);
}

bool valid_boundary(const BoundaryFaceSpec& face) {
  const auto finite3 = [](Real3 value) noexcept {
    return std::isfinite(value.x) && std::isfinite(value.y) &&
           std::isfinite(value.z);
  };
  if (!case_id::known(face.flow_kind) ||
      !case_id::known(face.thermal_kind) ||
      face.thermal_kind == BoundaryKind::zero_gradient_mass_outlet ||
      !finite3(face.velocity) || !finite3(face.direction) ||
      !finite3(face.backflow_velocity) ||
      !std::isfinite(face.mass_flow_rate) || !std::isfinite(face.pressure) ||
      !std::isfinite(face.temperature) ||
      !std::isfinite(face.total_pressure) ||
      !std::isfinite(face.total_temperature) ||
      !std::isfinite(face.backflow_temperature) ||
      !std::isfinite(face.heat_flux) || !std::isfinite(face.relaxation) ||
      !std::isfinite(face.mach_limit) || face.relaxation < 0.0 ||
      face.mach_limit <= 0.0 || face.mach_limit >= 1.0 ||
      face.scalars.size() > kTransportedScalarLimit) {
    return false;
  }
  std::unordered_set<std::string_view> names;
  names.reserve(face.scalars.size());
  for (const ScalarBoundarySpec& scalar : face.scalars) {
    if (!valid_name(scalar.stable_name) || !std::isfinite(scalar.value) ||
        !std::isfinite(scalar.backflow_value) ||
        !case_id::known(scalar.kind) ||
        !case_id::known(scalar.backflow_kind) ||
        !names.insert(scalar.stable_name).second) {
      return false;
    }
  }
  return true;
}

bool valid_transported_scalars(
    const std::vector<TransportedScalarSpec>& scalars) {
  if (scalars.size() > kTransportedScalarLimit) {
    return false;
  }
  std::unordered_set<std::string_view> names;
  names.reserve(scalars.size());
  for (const TransportedScalarSpec& scalar : scalars) {
    if (!valid_name(scalar.stable_name) || scalar.stable_name == "U" ||
        scalar.stable_name == "pi" || scalar.stable_name == "h" ||
        !case_id::known(scalar.role) ||
        !std::isfinite(scalar.molecular_schmidt) ||
        !(scalar.molecular_schmidt > 0.0) ||
        !std::isfinite(scalar.turbulent_schmidt) ||
        !(scalar.turbulent_schmidt > 0.0) ||
        !names.insert(scalar.stable_name).second) {
      return false;
    }
  }
  return true;
}

bool valid_schemes(const SchemeSpec& schemes) noexcept {
  return case_id::known(schemes.momentum) &&
         case_id::known(schemes.enthalpy) &&
         case_id::known(schemes.species) &&
         case_id::known(schemes.passive_scalar) &&
         case_id::known(schemes.diffusion) &&
         std::isfinite(schemes.limiter) && schemes.limiter >= 0.0 &&
         schemes.limiter <= 1.0;
}

bool valid_solver(const SolverSpec& solver) noexcept {
  const PressureLinearSolverSpec& pressure = solver.pressure;
  const SolverToleranceSpec& terminal = solver.terminal;
  const bool finite = std::isfinite(pressure.absolute_tolerance) &&
                      std::isfinite(pressure.relative_tolerance) &&
                      std::isfinite(terminal.eos) &&
                      std::isfinite(terminal.continuity) &&
                      std::isfinite(terminal.closed_mass) &&
                      std::isfinite(terminal.gauge);
  const bool valid_algorithm = case_id::known(pressure.algorithm);
  const bool valid_scaling = case_id::known(pressure.mg_correction_scaling);
  const bool valid_pair =
      (pressure.algorithm == LinearAlgorithm::fgmres &&
       pressure.mg_correction_scaling ==
           MgCorrectionScaling::residual_minimizing) ||
      ((pressure.algorithm == LinearAlgorithm::bicgstab || pressure.algorithm == LinearAlgorithm::pcg) &&
       pressure.mg_correction_scaling == MgCorrectionScaling::unit_linear);
  const bool valid_restart =
      pressure.algorithm == LinearAlgorithm::fgmres
          ? pressure.krylov_restart >= 2U && pressure.krylov_restart <= 64U
          : pressure.krylov_restart == 0U;
  const bool valid_coupling = case_id::known(solver.coupling);
  return solver.reference_outer_iterations <= 64U &&
         (!solver.cold_stopping || solver.cold_stopping->valid()) &&
         finite && valid_coupling && valid_algorithm && valid_scaling &&
         valid_pair && valid_restart && pressure.absolute_tolerance > 0.0 &&
         pressure.absolute_tolerance < 1.0 &&
         pressure.relative_tolerance > 0.0 &&
         pressure.relative_tolerance < 1.0 &&
         pressure.maximum_iterations > 0U &&
         pressure.maximum_iterations <= 1000000U &&
         pressure.true_residual_interval > 0U &&
         pressure.true_residual_interval <= pressure.maximum_iterations &&
         terminal.eos > 0.0 && terminal.eos < 1.0 &&
         terminal.continuity > 0.0 && terminal.continuity < 1.0 &&
         terminal.closed_mass > 0.0 && terminal.closed_mass < 1.0 &&
         terminal.gauge > 0.0 && terminal.gauge < 1.0 &&
         pressure.relative_tolerance <=
             std::min(terminal.continuity, terminal.gauge);
}

bool valid_time(const TimeControlSpec& time) noexcept {
  const bool finite_values =
      std::isfinite(time.initial_dt) && std::isfinite(time.minimum_dt) &&
      std::isfinite(time.maximum_dt) &&
      std::isfinite(time.convective_cfl) &&
      std::isfinite(time.convective_cfl_margin) &&
      std::isfinite(time.convective_cfl_limit()) &&
      std::isfinite(time.viscous_cfl) && std::isfinite(time.thermal_cfl) &&
      std::isfinite(time.species_cfl) && std::isfinite(time.acoustic_cfl) &&
      std::isfinite(time.maximum_growth) &&
      std::isfinite(time.retry_factor) &&
      std::isfinite(time.minimum_bdf_ratio) &&
      std::isfinite(time.maximum_bdf_ratio);
  return valid_cfl_definition(time.convective_cfl_definition) && finite_values && time.initial_dt > 0.0 && time.minimum_dt > 0.0 &&
         time.maximum_dt >= time.minimum_dt &&
         time.initial_dt >= time.minimum_dt &&
         time.initial_dt <= time.maximum_dt && time.convective_cfl > 0.0 &&
         time.convective_cfl_margin >= 0.0 &&
         time.convective_cfl_margin < time.convective_cfl &&
         time.viscous_cfl > 0.0 && time.thermal_cfl > 0.0 &&
         time.species_cfl > 0.0 && time.acoustic_cfl > 0.0 &&
         time.maximum_growth >= 1.0 && time.retry_factor > 0.0 &&
         time.retry_factor < 1.0 && time.maximum_retries > 0U &&
         time.minimum_bdf_ratio > 0.0 &&
         time.maximum_bdf_ratio >= time.minimum_bdf_ratio &&
         case_id::known(time.control) &&
         case_id::known(time.scheme);
}

bool valid_direct_name(std::string_view text, std::string_view extension,
                       fs::path& out) {
  if (text.empty() || text.size() > detail::kMaxRelativePathBytes ||
      text.find('\\') != std::string_view::npos ||
      text.find('\0') != std::string_view::npos) {
    return false;
  }
  fs::path candidate{std::string(text)};
  if (candidate.is_absolute() || candidate.has_root_path() ||
      !candidate.parent_path().empty() || candidate.filename() != candidate ||
      candidate == "." || candidate == ".." ||
      candidate.extension().generic_string() != extension) {
    return false;
  }
  out = std::move(candidate);
  return true;
}

// Root compilation fills missing species values. Wire validation must instead
// require a complete, already resolved boundary on every receiving rank.
template<class Face>
static bool set_fuel(Face& face, const std::vector<TransportedScalarSpec>& scalars,
                     const std::vector<std::string>& names,
                     const std::vector<double>& mass) {
  switch (face.flow_kind) {
    case BoundaryKind::velocity_inlet:
    case BoundaryKind::mass_flow_inlet:
    case BoundaryKind::static_state_inlet:
    case BoundaryKind::total_state_inlet:
    case BoundaryKind::nscbc_inlet: break;
    default: return false;
  }
  std::size_t count{};
  for (const auto& scalar : scalars) {
    if (scalar.role != TransportedScalarRole::species) continue;
    ++count;
    const auto& name = scalar.stable_name;
    const auto pos = std::find(names.begin(), names.end(), name);
    if (pos == names.end()) return false;
    const double y = mass[static_cast<std::size_t>(pos - names.begin())];
    auto found = std::find_if(face.scalars.begin(), face.scalars.end(),
        [&](const auto& s) { return s.stable_name == name; });
    if (found == face.scalars.end()) {
      if constexpr (std::is_const_v<Face>) return false;
      else face.scalars.push_back({name, ScalarBoundaryKind::dirichlet, y});
    } else {
      if (found->kind != ScalarBoundaryKind::dirichlet ||
          std::abs(found->value - y) > 1.e-12 * y) return false;
      if constexpr (!std::is_const_v<Face>) found->value = y;
    }
  }
  if (count + 1U != names.size() || !valid_boundary(face)) return false;
  if constexpr (!std::is_const_v<Face>) {
    // Identical explicit and inferred inlet rows share one wire order,
    // including when passive scalars were the only supplied rows.
    auto next = face.scalars.begin();
    for (const auto& scalar : scalars) {
      const auto row = std::find_if(next, face.scalars.end(),
          [&](const auto& s) { return s.stable_name == scalar.stable_name; });
      if (row != face.scalars.end()) {
        if (row != next) std::iter_swap(next, row);
        ++next;
      }
    }
  }
  return true;
}

template<class Model>
static bool resolve_fuels(Model& model) {
  const auto& reaction = model.reaction;
  if (reaction.mass_tolerances && (reaction.fuels.empty() ||
      reaction.mode!=ReactionMode::esf_tpdf || model.time.scheme!=TimeScheme::cn_be)) return false;
  if (reaction.fuels.empty() && !reaction.generated_rates && !reaction.unscreened)
    return true;
  if (reaction.representation != ReactionSpec::Representation::direct_cantera ||
      reaction.mode == ReactionMode::none || reaction.fuels.size() > kMaxFuelStreams)
    return false;
  if (reaction.unscreened)
    return reaction.fuels.empty() && reaction.esf &&
           !dynamic_tcr_model(reaction.esf->tcr.model);
  if (reaction.fuels.empty()) return false;

  std::vector<std::string> names;
  std::vector<double> weights, mass;
  for (const auto& s : model.thermophysics.species) {
    names.push_back(s.stable_name);
    weights.push_back(s.molecular_weight);
  }
  constexpr std::array<std::string_view, 6U> faces{
      "x_min", "x_max", "y_min", "y_max", "z_min", "z_max"};
  std::set<std::string_view> bound_faces;
  std::set<std::int32_t> bound_patches;
  bool has_reference = false;
  for (const auto& stream : reaction.fuels) {
    if ((stream.bilger_reference && has_reference) ||
        !stream.minimum_kmol_per_kg || !std::isfinite(*stream.minimum_kmol_per_kg) ||
        *stream.minimum_kmol_per_kg < 0. || stream.patch < 0 ||
        !detail::feed_mass(stream, names, weights, mass)) return false;
    has_reference |= stream.bilger_reference;
    if (!stream.face.empty()) {
      const auto it = std::find(faces.begin(), faces.end(), stream.face);
      if (stream.patch || it == faces.end() || !bound_faces.insert(stream.face).second)
        return false;
      const auto face = static_cast<std::size_t>(it - faces.begin());
      // Dense mass-flow labels suppress the unlabelled part of a face.
      // A velocity window preserves the parent stream on its complement.
      if (model.patch_inlets && !model.patch_inlets->windows() &&
          std::any_of(model.patch_inlets->patches.begin(), model.patch_inlets->patches.end(),
              [face](const auto& p) { return !p.immersed && p.face == face; })) return false;
      if (!set_fuel(model.boundaries[face], model.transported_scalars, names, mass)) return false;
    } else if (stream.patch) {
      if (!model.patch_inlets || !bound_patches.insert(stream.patch).second)
        return false;
      auto& patches = model.patch_inlets->patches;
      const auto it = std::find_if(patches.begin(), patches.end(),
          [&](const PatchInletSpec& p) { return p.label == stream.patch; });
      if (it == patches.end() ||
          !set_fuel(it->boundary, model.transported_scalars, names, mass)) return false;
    }
  }
  return true;
}

bool bind_fuels(ValidatedModel& model) { return resolve_fuels(model); }

bool valid_fuels(const ValidatedModel& model) { return resolve_fuels(model); }

bool valid_patch_inlets(const ValidatedModel& model) {
  if (!model.patch_inlets) return true;
  const PatchInletsSpec& inlets = *model.patch_inlets;
  fs::path path;
  if (!model.mesh.has_exact_cells ||
      (!inlets.windows() && (!valid_direct_name(inlets.labels_file.generic_string(), ".d", path) ||
                             inlets.labels_fingerprint == 0U)) ||
      (inlets.windows() && inlets.labels_fingerprint != 0U) ||
      inlets.patches.empty() || inlets.patches.size() > 256U)
    return false;
  const bool faces=std::any_of(inlets.patches.begin(),inlets.patches.end(),
      [](const auto& p){return p.immersed;}) && inlets.windows();
  if (faces!=inlets.faces.has_value() ||
      (faces && (model.spray || !model.immersed_boundary || !model.immersed_boundary->marker_file ||
        !model.immersed_boundary->mirror_wall_pressure || !inlets.faces->fingerprint ||
        !inlets.faces->bytes || !valid_direct_name(inlets.faces->path.generic_string(),".d",path))))
    return false;
  std::set<std::int32_t> labels;
  for (const PatchInletSpec& patch : inlets.patches) {
    const BoundaryFaceSpec& inlet = patch.boundary;
    if (patch.swirl && (!inlets.windows() || inlet.flow_kind != BoundaryKind::mass_flow_inlet ||
                        !detail::axial_inlet(patch.face, inlet.direction) ||
                        !detail::valid_swirl(*patch.swirl))) return false;
    if (patch.label <= 0 || !labels.insert(patch.label).second ||
        patch.face >= 6U || !valid_boundary(inlet) ||
        !(inlet.temperature > 0.0) || inlet.allow_backflow ||
        (patch.immersed && !model.immersed_boundary) ||
        (!patch.immersed && model.boundaries[patch.face].flow_kind != inlet.flow_kind &&
         (model.spray || !inlets.wall_inlet(model.boundaries[patch.face], patch))) ||
        inlet.scalars.size() != model.transported_scalars.size())
      return false;
    if (inlets.windows() && !patch.immersed) {
      const bool rate = inlet.flow_kind == BoundaryKind::mass_flow_inlet;
      if (!(inlet.pressure > 0.0) ||
          (rate ? !(inlet.mass_flow_rate > 0.0)
                : inlet.flow_kind != BoundaryKind::velocity_inlet || inlet.mass_flow_rate != 0.0))
        return false;
      const auto n = model.mesh.exact_cells;
      const auto& b = patch.window;
      if (!patch.rows.empty()) {
        if (b != std::array<std::int32_t,4>{} ||
            !detail::valid_inlet_rows(patch.rows,n,patch.face)) return false;
      } else if (b[0] < 0 || b[1] < 0 || b[2] <= b[0] || b[3] <= b[1] ||
          b[2] > (patch.face < 2 ? n.y : n.x) || b[3] > (patch.face < 4 ? n.z : n.y))
        return false;
      for (const auto& other : inlets.patches) {
        if (&other == &patch) break;
        const auto& r = other.window;
        if (other.immersed || other.face != patch.face) continue;
        if (!patch.rows.empty() || !other.rows.empty()) {
          if (!detail::disjoint_inlet_rows(patch.rows,other.rows)) return false;
        } else if (b[0] < r[2] && r[0] < b[2] && b[1] < r[3] && r[1] < b[3]) return false;
      }
    } else if (!patch.rows.empty() || inlet.flow_kind != BoundaryKind::mass_flow_inlet ||
               (faces && (patch.swirl || !(inlet.pressure>0.))) ||
               !(inlet.mass_flow_rate > 0.0) || patch.window != std::array<std::int32_t,4>{})
      return false;
    const Real3 target = inlet.flow_kind == BoundaryKind::velocity_inlet ? inlet.velocity : inlet.direction;
    const double normal_component = patch.face < 2U ? target.x :
        (patch.face < 4U ? target.y : target.z);
    if (!((patch.face % 2U == 0U ? normal_component : -normal_component) > 0.0))
      return false;
    double species_sum = 0.0;
    for (const auto& catalog : model.transported_scalars) {
      const auto found = std::find_if(inlet.scalars.begin(), inlet.scalars.end(),
          [&](const ScalarBoundarySpec& scalar) {
            return scalar.stable_name == catalog.stable_name;
          });
      if (found == inlet.scalars.end() ||
          found->kind != ScalarBoundaryKind::dirichlet)
        return false;
      if (catalog.role == TransportedScalarRole::species) {
        if (found->value < 0.0 || found->value > 1.0) return false;
        species_sum += found->value;
      }
    }
    if (species_sum > 1.0) return false;
  }
  return true;
}

bool unique_reference_paths(const ValidatedModel& model) {
  try {
    std::set<std::string> paths;
    const auto insert = [&](const fs::path& path) {
      const std::string name = path.generic_string();
      return !name.empty() && paths.insert(name).second;
    };
    if (!insert(model.thermophysics.data_file)) {
      return false;
    }
    if (model.mesh.kind == GeometryKind::runtime_axes_v1 &&
        !insert(model.mesh.axes_file)) {
      return false;
    }
    if (model.patch_inlets && model.patch_inlets->faces && !insert(model.patch_inlets->faces->path))
      return false;
    if (model.patch_inlets && !model.patch_inlets->windows() && !insert(model.patch_inlets->labels_file))
      return false;
    if (model.immersed_boundary && model.immersed_boundary->marker_file &&
        !insert(*model.immersed_boundary->marker_file))
      return false;
    if (model.immersed_boundary && model.immersed_boundary->wall_zones &&
        !insert(model.immersed_boundary->wall_zones->path))
      return false;
    for (const fs::path& path : model.data_files) {
      if (!insert(path)) {
        return false;
      }
    }
    return (!model.spray || insert(model.spray->liquid_file)) &&
           (!model.gas_material || insert(model.gas_material->file)) &&
           (model.reaction.representation !=
                ReactionSpec::Representation::direct_cantera ||
            insert(model.reaction.mechanism_file)) &&
           (!model.immersed_boundary.has_value() ||
            (model.immersed_boundary->stl_file.empty() &&
             model.immersed_boundary->marker_file.has_value()) ||
            insert(model.immersed_boundary->stl_file));
  } catch (...) {
    return false;
  }
}

}  // namespace hundun::case_input
