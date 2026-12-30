// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "data_case_ids.hpp"
#include "data_feed_detail.hpp"
#include "io_case_files_detail.hpp"
#include "io_case_json_detail.hpp"
#include "app_spray_detail.hpp"
#include "mesh_stl_scan_detail.hpp"
#include "mesh_mask_detail.hpp"
#include "bc_solid_detail.hpp"
#include "thermo_input_detail.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fcntl.h>
#include <new>
#include <optional>
#include <set>
#include <string>
#include <string_view>
#include <sys/stat.h>
#include <sys/types.h>
#include <utility>
#include <vector>

namespace hundun::case_input {

constexpr std::string_view kSemanticContract =
    "HUNDUN-FLOW-v0.4-case-wire-v11|input-schema=1|units=SI|"
    "flow=single_phase_low_mach_compressible|"
    "pressure_reference=boundary_absolute|closed_mass|reacting=false|"
    "coupling=PISO|pressure_correctors=2|pressure-linear=typed|"
    "terminal-tolerances=typed|"
    "transported-scalars=typed-catalog-with-schmidt-closures|"
    "thermophysics=typed-direct-root-data|boundaries=typed-six-face|"
    "ibm-reconstruction-policy=strict_quadratic|adaptive_order|"
    "schemes=typed|time=typed";

constexpr std::string_view kSimpleSemanticContract =
    "HUNDUN-FLOW-v0.4-case-wire-v13|input-schema=1|units=SI|"
    "flow=single_phase_low_mach_compressible|"
    "pressure_reference=boundary_absolute|closed_mass|reacting=false|"
    "coupling=SIMPLE|outer_iterations=2|pressure-linear=typed|"
    "terminal-tolerances=typed|"
    "transported-scalars=typed-catalog-with-schmidt-closures|"
    "thermophysics=typed-direct-root-data|boundaries=typed-six-face|"
    "ibm-reconstruction-policy=strict_quadratic|adaptive_order|"
    "schemes=typed|time=typed";

class Document {
 public:
  explicit Document(yyjson_doc* document) noexcept : document_(document) {}
  ~Document() { yyjson_doc_free(document_); }
  Document(const Document&) = delete;
  Document& operator=(const Document&) = delete;

  yyjson_doc* get() const noexcept { return document_; }

 private:
  yyjson_doc* document_{};
};

Status compile_on_root(const fs::path& case_root, int rank,
                       ValidatedModel& model,
                       std::vector<std::uint8_t>& payload,
                       PlanFingerprint* transport_base,
                       const std::array<BoundaryFaceSpec, 6U>* fingerprint_boundaries,
                       const SolverSpec* fingerprint_solver,
                       const ReactionSpec* fingerprint_reaction) {
  try {
    std::error_code error;
    const fs::path canonical_root = fs::canonical(case_root, error);
    if (error) {
      return invalid_case(detail_case_root);
    }
    UniqueFd root_descriptor(::open(canonical_root.c_str(),
                                    O_RDONLY | O_CLOEXEC | O_DIRECTORY |
                                        O_NOFOLLOW | O_NONBLOCK | O_NOCTTY));
    struct stat root_metadata {};
    if (!root_descriptor ||
        ::fstat(root_descriptor.get(), &root_metadata) != 0 ||
        !S_ISDIR(root_metadata.st_mode)) {
      return invalid_case(detail_case_root);
    }

    UniqueFd json_descriptor;
    struct stat json_metadata {};
    const Status json_open =
        open_regular_at(root_descriptor.get(), fs::path{"case.json"}, rank,
                        detail_case_json, detail_case_json, json_descriptor,
                        json_metadata);
    if (!json_open) {
      return json_open;
    }
    std::string json;
    const Status json_read =
        read_bounded_text(json_descriptor, json_metadata,
                          detail::kMaxJsonBytes, detail_case_json,
                          detail_json_too_large, json);
    if (!json_read) {
      return json_read;
    }

    yyjson_read_err read_error{};
    Document document(yyjson_read_opts(json.data(), json.size(), 0U, nullptr,
                                       &read_error));
    if (document.get() == nullptr) {
      if (read_error.code == YYJSON_READ_ERROR_MEMORY_ALLOCATION) {
        return {StatusCode::allocation_failure, detail_json_syntax};
      }
      return invalid_case(detail_json_syntax);
    }
    yyjson_val* root = yyjson_doc_get_root(document.get());
    if (has_duplicate_keys(root, 0U)) {
      return invalid_case(detail_json_duplicate_key);
    }
    if (!root_has_case_keys(root)) {
      return invalid_case(detail_json_schema);
    }

    yyjson_val* schema_version = yyjson_obj_get(root, "schema_version");
    if (!yyjson_is_uint(schema_version) ||
        yyjson_get_uint(schema_version) != 1U ||
        !equals(string_value(root, "units"), "SI")) {
      return invalid_case(detail_json_value);
    }

    yyjson_val* mesh = yyjson_obj_get(root, "mesh");
    yyjson_val* flow = yyjson_obj_get(root, "flow");
    yyjson_val* solver = yyjson_obj_get(root, "solver");
    yyjson_val* boundaries = yyjson_obj_get(root, "boundaries");
    yyjson_val* schemes = yyjson_obj_get(root, "schemes");
    yyjson_val* turbulence = yyjson_obj_get(root, "turbulence");
    yyjson_val* time = yyjson_obj_get(root, "time");
    yyjson_val* transported_scalars =
        yyjson_obj_get(root, "transported_scalars");
    yyjson_val* thermophysics = yyjson_obj_get(root, "thermophysics");
    const auto geometry_text = string_value(mesh, "kind");
    const bool reference_axes_schema =
        (geometry_text && format_name(*geometry_text,"runtime_axes_v1"));
    const bool mesh_schema =
        reference_axes_schema
            ? object_has_exact_keys(
                  mesh,
                  {"kind", "axes_file", "domain", "exact_cells",
                   "base_spacing", "minimum_spacing", "max_growth_ratio",
                   "focus_regions", "limits", "data_files",
                   "immersed_boundary"})
            : object_has_exact_keys(
                  mesh,
                  {"kind", "domain", "exact_cells", "base_spacing",
                   "minimum_spacing", "max_growth_ratio", "focus_regions",
                   "limits", "data_files", "immersed_boundary"});
    if (!mesh_schema ||
        !(object_has_exact_keys(flow,{"model", "pressure_reference", "reacting"}) ||
          object_has_exact_keys(flow,{"model", "pressure_reference", "reacting", "thermodynamic_pressure_pa"})) ||
        !(object_has_exact_keys(solver,
                                {"coupling", "pressure_correctors"}) ||
          object_has_exact_keys(
              solver,
              {"coupling", "pressure_correctors", "pressure_linear",
               "terminal_tolerances"}) ||
          object_has_exact_keys(solver,
              {"coupling", "pressure_correctors", "pressure_linear",
               "terminal_tolerances", "cold_stopping"}) ||
          object_has_exact_keys(solver,
              {"coupling", "pressure_correctors", "pressure_linear",
               "terminal_tolerances", "reference_outer_iterations"}) ||
          object_has_exact_keys(solver,
              {"coupling", "pressure_correctors", "pressure_linear",
               "terminal_tolerances", "cold_stopping", "reference_outer_iterations"})) ||
        !object_has_exact_keys(boundaries,
                               {"x_min", "x_max", "y_min", "y_max",
                                "z_min", "z_max"}) ||
        !object_has_exact_keys(thermophysics, {"data_file"}) ||
        !yyjson_is_arr(transported_scalars) ||
        yyjson_arr_size(transported_scalars) > kTransportedScalarLimit ||
        (turbulence != nullptr &&
         !object_has_exact_keys(turbulence, {"model"}) &&
         !object_has_exact_keys(turbulence, {"model", "coefficient"}) &&
         !object_has_exact_keys(turbulence, {"model", "turbulent_prandtl"}) &&
         !object_has_exact_keys(turbulence, {"model", "coefficient", "turbulent_prandtl"}))) {
      return invalid_case(detail_json_schema);
    }

    yyjson_val* domain = yyjson_obj_get(mesh, "domain");
    yyjson_val* limits = yyjson_obj_get(mesh, "limits");
    yyjson_val* focus_regions = yyjson_obj_get(mesh, "focus_regions");
    if (!object_has_exact_keys(domain, {"lower", "upper"}) ||
        !object_has_exact_keys(
            limits, {"max_global_cells", "max_memory_bytes_per_rank"}) ||
        !yyjson_is_arr(focus_regions) ||
        yyjson_arr_size(focus_regions) > detail::kMaxFocusRegions) {
      return invalid_case(detail_json_schema);
    }

    const auto turbulence_text =
        turbulence == nullptr
            ? std::optional<std::string_view>{"vreman_wall_function"}
            : string_value(turbulence, "model");
    const auto pressure_reference_text =
        string_value(flow, "pressure_reference");
    const auto coupling_text = string_value(solver, "coupling");
    if (!geometry_text || !turbulence_text || !pressure_reference_text ||
        !coupling_text ||
        !parse_geometry(*geometry_text, model.mesh.kind) ||
        !parse_turbulence(*turbulence_text, model.turbulence) ||
        !parse_pressure_reference(*pressure_reference_text,
                                  model.pressure_reference) ||
        !equals(string_value(flow, "model"),
                "single_phase_low_mach_compressible")) {
      return invalid_case(detail_json_value);
    }
    double fixed_pressure_pa{};
    if (yyjson_obj_get(flow,"thermodynamic_pressure_pa") &&
        (!finite_real(yyjson_obj_get(flow,"thermodynamic_pressure_pa"),fixed_pressure_pa) ||
         fixed_pressure_pa <= 0 || model.pressure_reference != PressureReferenceKind::boundary_absolute))
      return invalid_case(detail_json_value);
    if (turbulence && yyjson_obj_get(turbulence, "turbulent_prandtl") &&
        !finite_real(yyjson_obj_get(turbulence, "turbulent_prandtl"),
                     model.turbulent_prandtl.emplace()))
      return invalid_case(detail_json_value);
    if (!turbulence_options(turbulence, model.turbulence,
                            model.smagorinsky_coefficient, true))
      return invalid_case(detail_json_value);
    if (*coupling_text == "PISO" || *coupling_text == "CN_BE") {
      model.solver.coupling = CouplingKind::piso;
    } else if (*coupling_text == "SIMPLE") {
      model.solver.coupling = CouplingKind::simple;
    } else if (*coupling_text == "outer_corrected") {
      model.solver.coupling = CouplingKind::outer_corrected;
    } else {
      return invalid_case(detail_json_value);
    }
    constexpr std::array<std::string_view, 6U> face_names{
        "x_min", "x_max", "y_min", "y_max", "z_min", "z_max"};
    for (std::size_t face = 0U; face < face_names.size(); ++face) {
      if (!parse_boundary_face(
              yyjson_obj_getn(boundaries, face_names[face].data(),
                              face_names[face].size()),
              model.boundaries[face])) {
        return invalid_case(detail_json_value);
      }
    }
    if ((yyjson_obj_get(solver, "pressure_linear") != nullptr &&
         !parse_solver_controls(solver, model.solver)) ||
        !parse_schemes_object(schemes, model.schemes) ||
        !parse_time_object(time, model.time) ||
        ((*coupling_text == "CN_BE" || *coupling_text == "outer_corrected") &&
         model.time.scheme != TimeScheme::cn_be)) {
      return invalid_case(detail_json_value);
    }
    model.solver.coupling = effective_coupling(model.time.scheme, model.solver.coupling);

    model.transported_scalars.reserve(
        yyjson_arr_size(transported_scalars));
    std::size_t scalar_index = 0U;
    std::size_t scalar_maximum = 0U;
    yyjson_val* scalar_value = nullptr;
    yyjson_arr_foreach(transported_scalars, scalar_index, scalar_maximum,
                       scalar_value) {
      if (!object_has_exact_keys(
              scalar_value,
              {"stable_name", "role", "molecular_schmidt",
               "turbulent_schmidt"})) {
        return invalid_case(detail_json_schema);
      }
      const auto stable_name = string_value(scalar_value, "stable_name");
      const auto role = string_value(scalar_value, "role");
      TransportedScalarSpec scalar;
      if (!stable_name || !role || !valid_name(*stable_name) ||
          !parse_transported_scalar_role(*role, scalar.role) ||
          !finite_real(yyjson_obj_get(scalar_value, "molecular_schmidt"),
                       scalar.molecular_schmidt) ||
          !finite_real(yyjson_obj_get(scalar_value, "turbulent_schmidt"),
                       scalar.turbulent_schmidt)) {
        return invalid_case(detail_json_value);
      }
      scalar.stable_name.assign(stable_name->data(), stable_name->size());
      model.transported_scalars.push_back(std::move(scalar));
    }
    if (!valid_transported_scalars(model.transported_scalars)) {
      return invalid_case(detail_json_value);
    }

    if (!parse_real3(yyjson_obj_get(domain, "lower"), model.mesh.lower) ||
        !parse_real3(yyjson_obj_get(domain, "upper"), model.mesh.upper) ||
        !ordered_domain(model.mesh.lower, model.mesh.upper) ||
        !parse_optional_cells(yyjson_obj_get(mesh, "exact_cells"),
                              model.mesh.has_exact_cells,
                              model.mesh.exact_cells) ||
        !parse_optional_positive_real3(yyjson_obj_get(mesh, "base_spacing"),
                                       model.mesh.has_base_spacing,
                                       model.mesh.base_spacing) ||
        !parse_positive_real3(yyjson_obj_get(mesh, "minimum_spacing"),
                              model.mesh.minimum_spacing) ||
        !finite_real(yyjson_obj_get(mesh, "max_growth_ratio"),
                     model.mesh.max_growth_ratio) ||
        model.mesh.max_growth_ratio < 1.0) {
      return invalid_case(detail_json_value);
    }
    if (reference_axes_schema) {
      model.mesh.lower = {
          reference_binary32_value(model.mesh.lower.x),
          reference_binary32_value(model.mesh.lower.y),
          reference_binary32_value(model.mesh.lower.z)};
      model.mesh.upper = {
          reference_binary32_value(model.mesh.upper.x),
          reference_binary32_value(model.mesh.upper.y),
          reference_binary32_value(model.mesh.upper.z)};
    }

    yyjson_val* max_global_cells = yyjson_obj_get(limits, "max_global_cells");
    yyjson_val* max_memory_bytes =
        yyjson_obj_get(limits, "max_memory_bytes_per_rank");
    if (!yyjson_is_uint(max_global_cells) ||
        !yyjson_is_uint(max_memory_bytes) ||
        yyjson_get_uint(max_global_cells) == 0U ||
        yyjson_get_uint(max_memory_bytes) == 0U) {
      return invalid_case(detail_json_value);
    }
    model.mesh.limits.max_global_cells = yyjson_get_uint(max_global_cells);
    model.mesh.limits.max_memory_bytes_per_rank =
        yyjson_get_uint(max_memory_bytes);

    model.mesh.focus_regions.reserve(yyjson_arr_size(focus_regions));
    std::size_t focus_index = 0U;
    std::size_t focus_maximum = 0U;
    yyjson_val* focus_value = nullptr;
    yyjson_arr_foreach(focus_regions, focus_index, focus_maximum, focus_value) {
      if (!object_has_exact_keys(
              focus_value, {"lower", "upper", "target_spacing"})) {
        return invalid_case(detail_json_schema);
      }
      FocusRegionSpec focus;
      if (!parse_real3(yyjson_obj_get(focus_value, "lower"), focus.lower) ||
          !parse_real3(yyjson_obj_get(focus_value, "upper"), focus.upper) ||
          !ordered_domain(focus.lower, focus.upper) ||
          !parse_positive_real3(yyjson_obj_get(focus_value, "target_spacing"),
                                focus.target_spacing) ||
          !componentwise_at_least(focus.target_spacing,
                                  model.mesh.minimum_spacing)) {
        return invalid_case(detail_json_value);
      }
      const Real3 clipped_lower{
          std::max(focus.lower.x, model.mesh.lower.x),
          std::max(focus.lower.y, model.mesh.lower.y),
          std::max(focus.lower.z, model.mesh.lower.z)};
      const Real3 clipped_upper{
          std::min(focus.upper.x, model.mesh.upper.x),
          std::min(focus.upper.y, model.mesh.upper.y),
          std::min(focus.upper.z, model.mesh.upper.z)};
      if (!ordered_domain(clipped_lower, clipped_upper)) {
        return invalid_case(detail_json_value);
      }
      focus.lower = clipped_lower;
      focus.upper = clipped_upper;
      model.mesh.focus_regions.push_back(focus);
    }
    std::sort(model.mesh.focus_regions.begin(), model.mesh.focus_regions.end(),
              focus_less);
    model.mesh.focus_regions.erase(
        std::unique(model.mesh.focus_regions.begin(),
                    model.mesh.focus_regions.end(), same_focus),
        model.mesh.focus_regions.end());
    const GeometryKind parsed_geometry = model.mesh.kind;
    if (parsed_geometry == GeometryKind::runtime_axes_v1) {
      model.mesh.kind = GeometryKind::tensor_stretched;
    }
    const bool valid_mesh_controls = valid_canonical_mesh(model.mesh);
    model.mesh.kind = parsed_geometry;
    if (!valid_mesh_controls) {
      return invalid_case(detail_json_value);
    }

    yyjson_val* reacting = yyjson_obj_get(flow, "reacting");
    yyjson_val* pressure_correctors =
        yyjson_obj_get(solver, "pressure_correctors");
    auto* reaction = yyjson_obj_get(root, "reaction");
    if (!yyjson_is_bool(reacting) ||
        (yyjson_get_bool(reacting) != (reaction != nullptr)) ||
        (reaction != nullptr && !parse_reaction(reaction, model.reaction)) ||
        !yyjson_is_uint(pressure_correctors) ||
        yyjson_get_uint(pressure_correctors) != 2U) {
      return invalid_case(detail_json_value);
    }

    if (auto *spray = yyjson_obj_get(root, "spray")) {
      model.spray.emplace();
      if (!parse_spray(spray, *model.spray))
        return invalid_case(detail_json_value);
    }
    yyjson_val* data_files = yyjson_obj_get(mesh, "data_files");
    yyjson_val* immersed_boundary =
        yyjson_obj_get(mesh, "immersed_boundary");
    yyjson_val* stl_file = nullptr;
    std::optional<std::string_view> marker_file, wall_file;
    bool mirror_wall_pressure = false;
    ImmersedFluidSide immersed_fluid_side{ImmersedFluidSide::outside};
    IbmReconstructionPolicy immersed_reconstruction_policy{
        IbmReconstructionPolicy::strict_quadratic};
    if (!yyjson_is_null(immersed_boundary)) {
      const bool legacy_strict = object_has_exact_keys(
          immersed_boundary, {"stl_file", "fluid_side"});
      const bool explicit_policy = object_has_exact_keys(
          immersed_boundary,
          {"stl_file", "fluid_side", "reconstruction_policy"});
      if (object_has_exact_keys(immersed_boundary, {"fluid_side", "reconstruction_policy",
            "geometry_mode", "marker_file", "wall_pressure", "wall_zones"})) {
        wall_file = string_value(immersed_boundary, "wall_zones");
        if (!wall_file) return invalid_case(detail_json_value);
      }
      mirror_wall_pressure = wall_file || object_has_exact_keys(immersed_boundary,
          {"fluid_side", "reconstruction_policy", "geometry_mode", "marker_file", "wall_pressure"});
      if (mirror_wall_pressure &&
          (string_value(immersed_boundary, "wall_pressure") != "face_neumann" ||
           model.time.scheme != TimeScheme::cn_be))
        return invalid_case(detail_json_value);
      const bool marker_only = mirror_wall_pressure || object_has_exact_keys(
          immersed_boundary, {"fluid_side", "reconstruction_policy", "geometry_mode", "marker_file"});
      const bool imported_geometry = marker_only || object_has_exact_keys(
          immersed_boundary, {"stl_file", "fluid_side", "reconstruction_policy",
                              "geometry_mode", "marker_file"});
      if (!legacy_strict && !explicit_policy && !imported_geometry) {
        return invalid_case(detail_json_schema);
      }
      if (imported_geometry) {
        const auto mode = string_value(immersed_boundary, "geometry_mode");
        marker_file = string_value(immersed_boundary, "marker_file");
        if (!mode || *mode != "imported_cartesian_marker" || !marker_file ||
            !model.mesh.has_exact_cells)
          return invalid_case(detail_json_value);
      }
      stl_file = yyjson_obj_get(immersed_boundary, "stl_file");
      const auto fluid_side = string_value(immersed_boundary, "fluid_side");
      const auto reconstruction_policy =
          string_value(immersed_boundary, "reconstruction_policy");
      if ((!marker_only && !yyjson_is_str(stl_file)) || !fluid_side.has_value() ||
          !parse_immersed_fluid_side(*fluid_side, immersed_fluid_side) ||
          (marker_only && immersed_fluid_side != ImmersedFluidSide::outside) ||
          ((explicit_policy || imported_geometry) &&
           (!reconstruction_policy.has_value() ||
            !parse_ibm_reconstruction_policy(
                *reconstruction_policy,
                immersed_reconstruction_policy)))) {
        return invalid_case(detail_json_value);
      }
    }
    const auto thermophysical_file =
        string_value(thermophysics, "data_file");
    const auto axes_file = reference_axes_schema
                               ? string_value(mesh, "axes_file")
                               : std::optional<std::string_view>{};
    if (!yyjson_is_arr(data_files) ||
        !thermophysical_file.has_value() ||
        (reference_axes_schema && !axes_file.has_value()) ||
        (!yyjson_is_null(immersed_boundary) && !marker_file && !yyjson_is_str(stl_file))) {
      return invalid_case(detail_reference_count);
    }
    const std::size_t data_file_count = yyjson_arr_size(data_files);
    const std::size_t total_reference_count =
        data_file_count + (marker_file ? 1U : 0U) + (wall_file ? 1U : 0U) +
        (yyjson_obj_get(yyjson_obj_get(root, "patch_inlets"), "labels_file") ? 1U : 0U) +
        (yyjson_obj_get(yyjson_obj_get(root, "patch_inlets"), "faces_file") ? 1U : 0U) +
        (model.spray ? 1U : 0U) +
        (model.reaction.representation ==
                 ReactionSpec::Representation::direct_cantera
             ? 1U
             : 0U) +
        (yyjson_is_str(stl_file) ? 1U : 0U) + (reference_axes_schema ? 2U : 1U);
    if (data_file_count > detail::kMaxReferencedFiles ||
        total_reference_count > detail::kMaxReferencedFiles) {
      return invalid_case(detail_reference_count);
    }

    std::set<std::pair<dev_t, ino_t>> referenced_targets;
    std::string axes_source;
    if (reference_axes_schema) {
      fs::path relative;
      UniqueFd descriptor;
      struct stat metadata {};
      const Status opened = open_direct_file(
          root_descriptor.get(), *axes_file, ".dat", rank, relative,
          descriptor, metadata);
      if (!opened) {
        return opened;
      }
      if (!referenced_targets
               .insert(std::make_pair(metadata.st_dev, metadata.st_ino))
               .second) {
        return invalid_case(detail_reference_path);
      }
      const Status read = read_bounded_text(
          descriptor, metadata, detail::kMaxReferencedFileBytes,
          detail_reference_missing, detail_reference_too_large, axes_source);
      if (!read) {
        return read;
      }
      const Status parsed = parse_reference_runtime_axes(
          axes_source, model.mesh, model.mesh.runtime_faces);
      if (!parsed) {
        return parsed;
      }
      model.mesh.axes_file = std::move(relative);
      model.mesh.lower = {model.mesh.runtime_faces[0U].front(),
                          model.mesh.runtime_faces[1U].front(),
                          model.mesh.runtime_faces[2U].front()};
      model.mesh.upper = {model.mesh.runtime_faces[0U].back(),
                          model.mesh.runtime_faces[1U].back(),
                          model.mesh.runtime_faces[2U].back()};
      if (!valid_canonical_mesh(model.mesh)) {
        return invalid_case(detail_json_value);
      }
    }

    // Resolve both face and patch feeds before computing any boundary
    // identities. Keep the original hash order for existing checkpoints.
    std::string thermo_data;
    {
      fs::path relative;
      UniqueFd descriptor;
      struct stat metadata {};
      const Status opened = open_direct_file(
          root_descriptor.get(), *thermophysical_file, ".d", rank, relative,
          descriptor, metadata);
      if (!opened) return opened;
      if (!referenced_targets.insert(std::make_pair(metadata.st_dev, metadata.st_ino)).second)
        return invalid_case(detail_reference_path);
      const Status read = read_bounded_text(
          descriptor, metadata, detail::kMaxThermophysicalFileBytes,
          detail_reference_missing, detail_reference_too_large, thermo_data);
      if (!read) return read;
      auto& spec = model.thermophysics;
      const auto material=read_case_material(root_descriptor.get(),canonical_root,rank,thermo_data,model);
      if (!material) return material;
      if (!detail::valid_gas_prandtl(model)) return invalid_case(detail_json_value);
      if (model.gas_material && total_reference_count>=detail::kMaxReferencedFiles)
        return invalid_case(detail_reference_count);
      spec.data_file = std::move(relative);
      spec.fixed_pressure_pa = fixed_pressure_pa;
      if (!detail::valid_thermophysical_spec(spec) ||
          !thermophysics_compatible_with_reference_axes(spec, reference_axes_schema))
        return invalid_case(detail_json_value);
    }
    if (yyjson_val* input = yyjson_obj_get(root, "patch_inlets")) {
      if (!parse_patch_inlets(input, model.patch_inlets.emplace()) ||
          !model.mesh.has_exact_cells) return invalid_case(detail_json_value);
    }
    if (!bind_fuels(model)) return invalid_case(detail_json_value);

    Hash64 hash;
    // The explicit name preserves the already-executed CN/BE algorithm and
    // its native restart identity. SIMPLE retains its distinct wire contract.
    hash.text(model.solver.coupling == CouplingKind::simple
                  ? kSimpleSemanticContract : kSemanticContract);
    hash_mesh(hash, model.mesh);
    if (reference_axes_schema) {
      hash.text("reference-runtime-axes-source-v1");
      hash.integer(static_cast<std::uint64_t>(axes_source.size()));
      hash.bytes(axes_source.data(), axes_source.size());
    }
    hash.integer(case_id::encode(model.turbulence));
    if (model.turbulence == TurbulenceKind::smagorinsky)
      hash.real(model.smagorinsky_coefficient);
    if (model.turbulent_prandtl) {
      hash.text("gas-turbulent-prandtl");
      hash.real(*model.turbulent_prandtl);
    }
    hash.integer(case_id::encode(model.pressure_reference));
    hash_transported_scalars(hash, model.transported_scalars);
    for (const BoundaryFaceSpec& face :
         fingerprint_boundaries ? *fingerprint_boundaries : model.boundaries) {
      hash_boundary(hash, face);
    }
    hash_solver(hash, fingerprint_solver ? *fingerprint_solver : model.solver);
    hash_schemes(hash, model.schemes);
    Hash64 legacy_time_hash = hash;
    const bool cold_method = model.time.scheme == TimeScheme::cn_be;
    if (cold_method) {
      TimeControlSpec legacy_time = model.time;
      legacy_time.scheme = TimeScheme::variable_bdf2;
      hash_time(legacy_time_hash, legacy_time);
    }
    hash_time(hash, model.time);
    // The REFERENCE stopping contract changes this plan, while the explicit
    // BDF migration lane continues to bind exactly the original physical case.
    if (model.solver.cold_stopping) {
      const auto& stopping = *model.solver.cold_stopping;
      hash.text("reference-stopping-v1");
      hash.real(stopping.reference_time);
      hash.real(stopping.momentum);
      hash.real(stopping.enthalpy);
      hash.real(stopping.species);
    }
    if (model.solver.reference_outer_iterations != 0U) {
      hash.text("reference-outer-iterations-v1");
      hash.integer(model.solver.reference_outer_iterations);
    }
    if (cold_method) hash.mirror_remaining(legacy_time_hash);
    hash.integer(static_cast<std::uint16_t>(data_file_count));

    Hash64 physical_hash = hash.detached();
    model.data_files.reserve(data_file_count);
    {
      const auto& thermophysics = model.thermophysics;
      hash.text("thermophysics");
      hash.text(thermophysics.data_file.generic_string());
      hash.integer(static_cast<std::uint64_t>(thermo_data.size()));
      hash.bytes(thermo_data.data(), thermo_data.size());
      const PlanFingerprint thermophysical_fingerprint =
          detail::thermophysical_spec_fingerprint(thermophysics);
      if (thermophysical_fingerprint == 0U) {
        return invalid_case(detail_json_value);
      }
      hash.text("typed-thermophysics");
      hash.integer(thermophysical_fingerprint);
      if (transport_base != nullptr) {
        ThermophysicalSpec physical = thermophysics;
        for (auto &species : physical.species) {
          species.transport_law = TransportLaw::constant;
          species.viscosity_reference = species.conductivity = 1.0;
          species.transport_reference_temperature = species.sutherland_temperature =
              species.prandtl = species.critical_temperature = species.critical_pressure = 0.0;
        }
        const auto identity = detail::thermophysical_spec_fingerprint(physical);
        if (identity == 0U) return invalid_case(detail_json_value);
        physical_hash.text("thermodynamics-without-transport-v1");
        physical_hash.text(thermophysics.data_file.generic_string());
        physical_hash.integer(identity);
        // Existing plan and BDF migration hashes keep their exact byte lanes.
        // Only this separate witness omits the molecular transport parameters.
        if (cold_method) legacy_time_hash.mirror_remaining(physical_hash);
        else hash.mirror_remaining(physical_hash);
      }
    }
    std::size_t index = 0U;
    std::size_t maximum = 0U;
    yyjson_val* file_value = nullptr;
    yyjson_arr_foreach(data_files, index, maximum, file_value) {
      if (!yyjson_is_str(file_value)) {
        return invalid_case(detail_reference_path);
      }
      const std::string_view name{yyjson_get_str(file_value),
                                  yyjson_get_len(file_value)};
      fs::path relative;
      UniqueFd descriptor;
      struct stat metadata {};
      const Status opened = open_direct_file(
          root_descriptor.get(), name, ".d", rank, relative, descriptor,
          metadata);
      if (!opened) {
        return opened;
      }
      if (!referenced_targets
               .insert(std::make_pair(metadata.st_dev, metadata.st_ino))
               .second) {
        return invalid_case(detail_reference_path);
      }
      hash.text("data");
      hash.text(relative.generic_string());
      const Status hashed = hash_bounded_file(
          descriptor, metadata, detail::kMaxReferencedFileBytes, hash);
      if (!hashed) {
        return hashed;
      }
      model.data_files.push_back(std::move(relative));
    }

    if (yyjson_is_str(stl_file)) {
      const std::string_view name{yyjson_get_str(stl_file),
                                  yyjson_get_len(stl_file)};
      fs::path relative;
      UniqueFd descriptor;
      struct stat metadata {};
      const Status opened = open_direct_file(
          root_descriptor.get(), name, ".stl", rank, relative, descriptor,
          metadata);
      if (!opened) {
        return opened;
      }
      if (!referenced_targets
               .insert(std::make_pair(metadata.st_dev, metadata.st_ino))
               .second) {
        return invalid_case(detail_reference_path);
      }
      hash.text("stl");
      hash.text(relative.generic_string());
      // Fingerprinting and the later STL parse must accept the same bounded
      // input set.  Large ASCII STL files can exceed the generic data-file
      // limit while remaining well inside the mesh parser's explicit budget.
      const Status hashed = hash_bounded_file(
          descriptor, metadata, detail::kMaxStlBytes, hash);
      if (!hashed) {
        return hashed;
      }
      model.immersed_boundary =
          ImmersedBoundarySpec{std::move(relative), immersed_fluid_side,
                               immersed_reconstruction_policy};
      hash.integer(case_id::encode(immersed_fluid_side));
      hash.integer(case_id::encode(immersed_reconstruction_policy));
    } else if (marker_file) {
      // The marker defines the actual wall faces. There is no triangle
      // surface for parcel impacts or separate STL reference to validate.
      model.immersed_boundary = ImmersedBoundarySpec{
          {}, immersed_fluid_side, immersed_reconstruction_policy};
      model.immersed_boundary->mirror_wall_pressure = mirror_wall_pressure;
      hash.text("cartesian-marker-only");
      if (mirror_wall_pressure) hash.text("face-neumann");
      hash.integer(case_id::encode(immersed_reconstruction_policy));
    } else {
      hash.text("no-immersed-boundary");
    }

    auto hash_mechanism = [&](const fs::path& path) -> Status {
      fs::path relative;
      UniqueFd descriptor;
      struct stat metadata {};
      const auto opened = open_direct_file(root_descriptor.get(), path.generic_string(),
          ".yaml", rank, relative, descriptor, metadata);
      if (!opened) return opened;
      if (!referenced_targets.insert(std::make_pair(metadata.st_dev, metadata.st_ino)).second)
        return invalid_case(detail_reference_path);
      hash.text(relative.generic_string());
      return hash_bounded_file(
          descriptor, metadata, detail::kMaxReferencedFileBytes, hash);
    };
    if (model.reaction.mode != ReactionMode::none) {
      const auto& r = fingerprint_reaction ? *fingerprint_reaction : model.reaction;
      hash.text("reaction-case-v1");
      hash.integer(case_id::encode(r.mode));
      hash.integer(case_id::encode(r.representation));
      hash.text(r.mechanism_sha256); hash.text(r.phase);
      hash.real(r.analytic_rate_s); hash.real(r.analytic_cp_j_per_kg_k);
      hash.real(r.relative_tolerance); hash.real(r.absolute_tolerance);
      if (r.mass_tolerances) hash.text("ESF-mass-fraction-tolerances");
      hash.integer(r.maximum_internal_steps); hash.real(r.mixing_c_z);
      hash.real(r.turbulent_schmidt);
      if (!hundun::detail::feed_identity(r,
            [&](const auto& x){hash.text(x);},
            [&](auto x){hash.integer(x);},
            [&](double x){hash.real(x);})) return invalid_case(detail_json_value);
      if (r.esf) {
        const auto& e = *r.esf;
        hash.integer(e.fields); hash.integer(e.seed);
        hash.integer(e.initial_species_offsets.size());
        for (double v : e.initial_species_offsets) hash.real(v);
        hash.integer(case_id::encode(e.tcr.mode));
        if (dynamic_tcr_model(e.tcr.model)) {
          hash.text(e.tcr.model==TcrModel::dyn711_v1 ? "dyn711_v1" : "cdphyso_dynamic_v1");
          hash.text(e.tcr.fuel);
          if(e.tcr.model==TcrModel::dyn711_v1) {
            hash.text(e.tcr.mixture_fraction);hash.real(e.tcr.oxidizer_oxygen_mass_fraction);
          }
        }
        hash.integer(e.tcr.reactants.size());
        for (const auto& name : e.tcr.reactants) hash.text(name);
        hash.integer(e.tcr.progress_weights.size());
        for (double v : e.tcr.progress_weights) hash.real(v);
        hash.integer(e.tcr.initialization_sign + 1); hash.real(e.tcr.weak_rate_threshold);
      }
      if (r.representation == ReactionSpec::Representation::direct_cantera) {
        const auto checked=hash_mechanism(r.mechanism_file);
        if (!checked) return checked;
      }
    } else if (model.gas_material) {
      hash.text("transport-gas-phase");
      const auto checked=hash_mechanism(model.gas_material->file);
      if (!checked) return checked;
    }
    if (model.spray) {
      const auto &spray = *model.spray;
      fs::path relative;
      UniqueFd descriptor;
      struct stat metadata {};
      const auto opened = open_direct_file(
          root_descriptor.get(), spray.liquid_file.generic_string(), ".asset",
          rank, relative, descriptor, metadata);
      if (!opened)
        return opened;
      if (!referenced_targets
               .insert(std::make_pair(metadata.st_dev, metadata.st_ino))
               .second)
        return invalid_case(detail_reference_path);
      std::string content;
      const auto read = read_bounded_text(descriptor, metadata, 65536,
                                          detail_reference_missing,
                                          detail_reference_too_large, content);
      if (!read)
        return read;
      Hash64 liquid;
      liquid.bytes(content.data(), content.size());
      if (liquid.finish() != spray.liquid_fingerprint)
        return invalid_case(detail_json_value);
      detail::hash_spray(hash, spray);
      hash.text(content);
    }
    if (marker_file) {
      fs::path relative;
      UniqueFd descriptor;
      struct stat metadata {};
      const Status opened = open_direct_file(root_descriptor.get(), *marker_file,
          ".d", rank, relative, descriptor, metadata);
      if (!opened) return opened;
      if (!referenced_targets.insert({metadata.st_dev, metadata.st_ino}).second)
        return invalid_case(detail_reference_path);
      const auto cells = detail::marker_size(model.mesh.exact_cells);
      if (!cells || metadata.st_size < 0 ||
          static_cast<std::uint64_t>(metadata.st_size) != cells)
        return invalid_case(detail_json_value);
      std::string marker;
      const Status read = read_bounded_text(descriptor, metadata,
          detail::kMaxReferencedFileBytes, detail_reference_missing,
          detail_reference_too_large, marker);
      if (!read) return read;
      if (!detail::valid_marker(model.mesh.exact_cells, marker))
        return invalid_case(detail_json_value);
      Hash64 marker_hash;
      marker_hash.bytes(marker.data(), marker.size());
      model.immersed_boundary->marker_file = std::move(relative);
      model.immersed_boundary->marker_fingerprint = marker_hash.finish();
      if (!detail::marker_spray_supported(model)) return invalid_case(detail_json_value);
      hash.text("imported-cartesian-marker-v1");
      hash.text(model.immersed_boundary->marker_file->generic_string());
      hash.integer(model.immersed_boundary->marker_fingerprint);
      const auto face_table=[&](std::string_view path,WallTableFile& f,
                                std::string& table) -> Status {
        UniqueFd fd;
        struct stat st {};
        const auto access=open_direct_file(root_descriptor.get(),path,".d",rank,f.path,fd,st);
        if (!access) return access;
        if (!referenced_targets.insert({st.st_dev,st.st_ino}).second)
          return invalid_case(detail_reference_path);
        const auto loaded=read_bounded_text(fd,st,detail::kMaxReferencedFileBytes,
            detail_reference_missing,detail_reference_too_large,table);
        if (!loaded) return loaded;
        Hash64 contents;
        contents.bytes(table.data(),table.size());
        f.fingerprint=contents.finish();
        f.bytes=table.size();
        hash.text(f.path.generic_string());
        hash.integer(f.fingerprint);
        return {};
      };
      detail::WallMap validated;
      if (wall_file) {
        hash.text("internal-wall-zones");
        std::string table;
        const auto loaded=face_table(*wall_file,model.immersed_boundary->wall_zones.emplace(),table);
        if (!loaded) return loaded;
        if (!detail::resolved_gas_heat(model) ||
            !validated.read(table,marker,model.mesh,model.thermophysics.minimum_temperature,
                            model.thermophysics.maximum_temperature,{},model.mesh.exact_cells))
          return invalid_case(detail_json_value);
      }
      if (model.patch_inlets && model.patch_inlets->faces) {
        auto& inlets=*model.patch_inlets;
        hash.text("internal-metered-faces");
        std::string table;
        const auto path=inlets.faces->path.generic_string();
        const auto loaded=face_table(path,*inlets.faces,table);
        if (!loaded) return loaded;
        std::vector<unsigned> sides;
        for (auto& p:inlets.patches) sides.push_back(p.immersed?p.face:6U);
        std::vector<detail::WallFace> links;
        if (!detail::inlet_links(table,model.mesh,sides,links,marker,&validated))
          return invalid_case(detail_json_value);
      }
    }

    if (model.patch_inlets && model.patch_inlets->windows()) {
      if (!valid_patch_inlets(model)) return invalid_case(detail_json_value);
      hash.text("velocity-inlet-windows-v1");
      for (const auto& inlet : model.patch_inlets->patches) {
        hash.integer(inlet.label);
        hash.integer(inlet.face);
        if (inlet.immersed) hash.text("internal-gas-supply");
        if (!inlet.rows.empty()) {
          hash.text("inlet-rows");
          hash.integer(static_cast<std::uint32_t>(inlet.rows.size()));
          for (const auto& row : inlet.rows) for (auto edge : row) hash.integer(edge);
        } else for (auto edge : inlet.window) hash.integer(edge);
        hash_boundary(hash, inlet.boundary);
        if (inlet.swirl) {
          hash.text("solid-body-direction");
          for (double x : inlet.swirl->center_m) hash.real(x);
          hash.real(inlet.swirl->radius_m);
          hash.real(inlet.swirl->tangential_to_normal);
        }
      }
    } else if (model.patch_inlets) {
      PatchInletsSpec& inlets = *model.patch_inlets;
      UniqueFd descriptor;
      struct stat metadata {};
      fs::path relative;
      const Status opened = open_direct_file(root_descriptor.get(),
          inlets.labels_file.generic_string(), ".d", rank, relative,
          descriptor, metadata);
      if (!opened) return opened;
      if (!referenced_targets.insert({metadata.st_dev, metadata.st_ino}).second)
        return invalid_case(detail_reference_path);
      const std::uint64_t cells = static_cast<std::uint64_t>(model.mesh.exact_cells.x) *
          model.mesh.exact_cells.y * model.mesh.exact_cells.z;
      if (cells > detail::kMaxReferencedFileBytes / 4U || metadata.st_size < 0 ||
          static_cast<std::uint64_t>(metadata.st_size) != cells * 4U)
        return invalid_case(detail_json_value);
      std::string labels;
      const Status read = read_bounded_text(descriptor, metadata,
          detail::kMaxReferencedFileBytes, detail_reference_missing,
          detail_reference_too_large, labels);
      if (!read) return read;
      if (labels.size() != cells * 4U) return invalid_case(detail_json_value);
      Hash64 labels_hash;
      labels_hash.bytes(labels.data(), labels.size());
      inlets.labels_fingerprint = labels_hash.finish();
      if (!valid_patch_inlets(model)) return invalid_case(detail_json_value);
      std::vector<std::uint64_t> positive(inlets.patches.size(), 0U);
      std::vector<std::uint64_t> negative(inlets.patches.size(), 0U);
      for (std::size_t offset = 0U; offset < labels.size(); offset += 4U) {
        std::uint32_t raw = 0U;
        for (unsigned byte = 0U; byte < 4U; ++byte)
          raw |= static_cast<std::uint32_t>(
              static_cast<unsigned char>(labels[offset + byte])) << (8U * byte);
        const std::int64_t label = raw <= INT32_MAX ? raw :
            static_cast<std::int64_t>(raw) - INT64_C(4294967296);
        if (label == 0) continue;
        const std::int64_t magnitude = label < 0 ? -label : label;
        const auto found = std::lower_bound(inlets.patches.begin(), inlets.patches.end(),
            magnitude, [](const PatchInletSpec& patch, std::int64_t value) {
              return patch.label < value;
            });
        if (found == inlets.patches.end() || found->label != magnitude ||
            (label < 0 && !found->immersed))
          return invalid_case(detail_json_value);
        const auto index = static_cast<std::size_t>(found - inlets.patches.begin());
        ++(label > 0 ? positive[index] : negative[index]);
      }
      for (std::size_t index = 0U; index < positive.size(); ++index)
        if (positive[index] == 0U ||
            (inlets.patches[index].immersed && positive[index] != negative[index]))
          return invalid_case(detail_json_value);
      hash.text("patch-inlets-v1");
      hash.text(inlets.labels_file.generic_string());
      hash.integer(inlets.labels_fingerprint);
      for (const PatchInletSpec& patch : inlets.patches) {
        hash.integer(patch.label);
        hash.integer(patch.face);
        hash.integer(static_cast<std::uint8_t>(patch.immersed ? 1U : 0U));
        hash_boundary(hash, patch.boundary);
      }
    }

    model.fingerprint = hash.finish();
    model.legacy_time_fingerprint = cold_method ? legacy_time_hash.finish() : 0U;
    const auto serialized = serialize_model(model, payload);
    if (serialized && transport_base != nullptr) *transport_base = physical_hash.finish();
    return serialized;
  } catch (const std::bad_alloc&) {
    return {StatusCode::allocation_failure, detail_none};
  } catch (...) {
    return invalid_case(detail_case_root);
  }
}

}  // namespace hundun::case_input
