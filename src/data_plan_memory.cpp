// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "data_plan_parts.hpp"

namespace hundun {

using plan_detail::find_descriptor;
using plan_detail::kFnvOffset;
using plan_detail::kProductBinding;
using plan_detail::kProductCommunication;
using plan_detail::make_pressure_energy_compiled_cell_views;
using plan_detail::make_pressure_face_views;
using plan_detail::make_pressure_mg_activity;
using plan_detail::product_collective_status;
using plan_detail::product_local_stage;
using plan_detail::reserve_stage_halo;

namespace plan_detail {

const FieldDescriptor* find_descriptor(const FieldSchema& schema,
                                       FieldId field) noexcept {
  for (const FieldDescriptor& descriptor : schema) {
    if (descriptor.id == field) return &descriptor;
  }
  return nullptr;
}

Status reserve_stage_halo(MPI_Comm communicator, const MeshPatch& patch,
                          HaloTopology topology,
                          const FieldSchema& schema,
                          const ExecutionPlanGraph& graph, StageId stage_id,
                          HaloEngine& out) noexcept {
  const ExecutionStage* stage = graph.stage(stage_id);
  const Span<const FieldAccessSpec> ghosts = graph.ghosts(stage_id);
  const Span<const std::uint8_t> widths = graph.ghost_widths(stage_id);
  std::vector<HaloFieldSpec> fields;
  Status status = product_local_stage(communicator, [&]() -> Status {
    if (stage == nullptr || ghosts.size == 0U || ghosts.size != widths.size) {
      return {StatusCode::invalid_plan, kProductCommunication};
    }
    fields.reserve(ghosts.size);
    for (std::size_t index = 0U; index < ghosts.size; ++index) {
      const FieldDescriptor* descriptor =
          find_descriptor(schema, ghosts.data[index].field);
      if (descriptor == nullptr || widths.data[index] == 0U ||
          widths.data[index] > descriptor->ghost_width) {
        return {StatusCode::invalid_plan, kProductCommunication};
      }
      fields.push_back({descriptor->id, widths.data[index],
                        descriptor->components});
    }
    return {};
  });
  if (!status) return status;
  status = out.reserve(communicator, patch, {fields.data(), fields.size()},
                       topology);
  if (!status) return status;
  const HaloPlanStats stats = out.plan_stats();
  if (stats.maximum_messages_per_exchange >
          stage->resources.merged_halo_messages ||
      stats.maximum_bytes_per_exchange > stage->resources.merged_halo_bytes) {
    status = {StatusCode::invalid_plan,
              static_cast<std::uint32_t>(kProductCommunication + stage_id)};
  }
  return product_collective_status(communicator, status);
}

Status make_pressure_face_views(std::vector<double>& storage, Int3 cells,
                                FaceFieldView& x, FaceFieldView& y,
                                FaceFieldView& z) noexcept {
  std::size_t expected = 0U;
  if (!detail::product_face_doubles(cells, expected) ||
      storage.size() != expected || storage.data() == nullptr)
    return {StatusCode::invalid_plan, kProductBinding};
  const Int3 x_extent{cells.x + 1, cells.y, cells.z};
  const Int3 y_extent{cells.x, cells.y + 1, cells.z};
  const Int3 z_extent{cells.x, cells.y, cells.z + 1};
  const std::size_t x_values = static_cast<std::size_t>(x_extent.x) *
                               x_extent.y * x_extent.z;
  const std::size_t y_values = static_cast<std::size_t>(y_extent.x) *
                               y_extent.y * y_extent.z;
  const StorageIdentity identity =
      static_cast<StorageIdentity>(reinterpret_cast<std::uintptr_t>(
          storage.data()));
  const RevisionDomainIdentity domain = identity ^ UINT64_C(0xa04face0);
  if (identity == 0U || domain == 0U) return {StatusCode::invalid_plan,
                                             kProductBinding};
  x = {storage.data(), x_extent, static_cast<std::size_t>(x_extent.x),
       static_cast<std::size_t>(x_extent.x) * x_extent.y, CartesianAxis::x,
       identity, domain};
  y = {storage.data() + x_values, y_extent,
       static_cast<std::size_t>(y_extent.x),
       static_cast<std::size_t>(y_extent.x) * y_extent.y, CartesianAxis::y,
       identity, domain};
  z = {storage.data() + x_values + y_values, z_extent,
       static_cast<std::size_t>(z_extent.x),
       static_cast<std::size_t>(z_extent.x) * z_extent.y, CartesianAxis::z,
       identity, domain};
  return {};
}

Status make_pressure_energy_compiled_cell_views(
    std::vector<double>& storage, Int3 cells, FieldId semantic_field,
    RevisionToken revision, FieldView& local_diagonal,
    FieldView& response_stage) noexcept {
  std::size_t cell_values = 0U;
  std::size_t expected = 0U;
  if (!detail::product_cell_count(cells, cell_values) ||
      !detail::product_checked_multiply(cell_values, 2U, expected) ||
      storage.size() != expected || storage.data() == nullptr ||
      semantic_field == 0U || revision == 0U) {
    return {StatusCode::invalid_plan, kProductBinding};
  }
  const StorageIdentity identity =
      static_cast<StorageIdentity>(reinterpret_cast<std::uintptr_t>(
          storage.data()));
  const RevisionDomainIdentity domain = identity ^ UINT64_C(0xa04e4c0d);
  if (identity == 0U || domain == 0U) {
    return {StatusCode::invalid_plan, kProductBinding};
  }
  const auto make = [&](double* base) noexcept {
    FieldView view;
    view.base = base;
    view.interior = cells;
    view.ghosts = {};
    view.components = 1U;
    view.stride_y = static_cast<std::size_t>(cells.x);
    view.stride_z = view.stride_y * static_cast<std::size_t>(cells.y);
    view.component_stride = cell_values;
    view.replica = 0U;
    view.field = semantic_field;
    view.revision = revision;
    view.storage_identity = identity;
    view.revision_domain = domain;
    return view;
  };
  local_diagonal = make(storage.data());
  response_stage = make(storage.data() + cell_values);
  return {};
}

Status make_pressure_mg_activity(
    const EBTopology& topology, Int3 cells,
    std::vector<std::uint8_t>& cell_activity,
    std::vector<std::uint8_t>& x_activity,
    std::vector<std::uint8_t>& y_activity,
    std::vector<std::uint8_t>& z_activity,
    PlanFingerprint& local_fingerprint,
    PlanFingerprint& collective_fingerprint) {
  std::size_t cell_values = 0U;
  if (!detail::product_cell_count(cells, cell_values))
    return {StatusCode::invalid_plan, kProductBinding};
  const Int3 xe{cells.x + 1, cells.y, cells.z};
  const Int3 ye{cells.x, cells.y + 1, cells.z};
  const Int3 ze{cells.x, cells.y, cells.z + 1};
  std::size_t x_values = 0U;
  std::size_t y_values = 0U;
  std::size_t z_values = 0U;
  if (!detail::product_cell_count(xe, x_values) ||
      !detail::product_cell_count(ye, y_values) ||
      !detail::product_cell_count(ze, z_values) ||
      topology.region().data == nullptr ||
      topology.region().size != cell_values) {
    return {StatusCode::invalid_plan, kProductBinding};
  }
  cell_activity.assign(topology.region().data,
                       topology.region().data + topology.region().size);
  x_activity.assign(x_values, 1U);
  y_activity.assign(y_values, 1U);
  z_activity.assign(z_values, 1U);
  const auto offset = [](Int3 shape, Int3 value) noexcept {
    return static_cast<std::size_t>(value.x) +
           static_cast<std::size_t>(shape.x) *
               (static_cast<std::size_t>(value.y) +
                static_cast<std::size_t>(shape.y) *
                    static_cast<std::size_t>(value.z));
  };
  for (std::int32_t k = 0; k < cells.z; ++k) {
    for (std::int32_t j = 0; j < cells.y; ++j) {
      for (std::int32_t i = 0; i < cells.x; ++i) {
        if (cell_activity[offset(cells, {i, j, k})] != 0U) continue;
        x_activity[offset(xe, {i, j, k})] = 0U;
        x_activity[offset(xe, {i + 1, j, k})] = 0U;
        y_activity[offset(ye, {i, j, k})] = 0U;
        y_activity[offset(ye, {i, j + 1, k})] = 0U;
        z_activity[offset(ze, {i, j, k})] = 0U;
        z_activity[offset(ze, {i, j, k + 1})] = 0U;
      }
    }
  }
  const Span<const ImmersedLink> links = topology.links();
  for (std::size_t index = 0U; index < links.size; ++index) {
    const ImmersedLink& link = links.data[index];
    const Int3 cell = link.fluid_local_index;
    if (cell.x < 0 || cell.y < 0 || cell.z < 0 || cell.x >= cells.x ||
        cell.y >= cells.y || cell.z >= cells.z) {
      return {StatusCode::invalid_plan, kProductBinding};
    }
    switch (link.direction) {
      case ImmersedFaceDirection::x_negative:
        x_activity[offset(xe, cell)] = 0U;
        break;
      case ImmersedFaceDirection::x_positive:
        x_activity[offset(xe, {cell.x + 1, cell.y, cell.z})] = 0U;
        break;
      case ImmersedFaceDirection::y_negative:
        y_activity[offset(ye, cell)] = 0U;
        break;
      case ImmersedFaceDirection::y_positive:
        y_activity[offset(ye, {cell.x, cell.y + 1, cell.z})] = 0U;
        break;
      case ImmersedFaceDirection::z_negative:
        z_activity[offset(ze, cell)] = 0U;
        break;
      case ImmersedFaceDirection::z_positive:
        z_activity[offset(ze, {cell.x, cell.y, cell.z + 1})] = 0U;
        break;
    }
  }
  std::uint64_t local = kFnvOffset;
  const auto hash_values = [&](const std::vector<std::uint8_t>& values) {
    local = detail::product_mix(local, values.size());
    for (const std::uint8_t value : values)
      local = detail::product_mix(local, value);
  };
  hash_values(cell_activity);
  hash_values(x_activity);
  hash_values(y_activity);
  hash_values(z_activity);
  local = detail::product_mix(local, topology.fingerprint());
  local_fingerprint = local == 0U ? 1U : local;
  std::uint64_t collective = kFnvOffset;
  collective = detail::product_mix(collective,
                                   topology.geometry_fingerprint());
  collective = detail::product_mix(collective,
                                   topology.surface_fingerprint());
  collective = detail::product_mix(collective,
                                   topology.geometry_revision());
  collective_fingerprint = collective == 0U ? 1U : collective;
  return {};
}

}  // namespace plan_detail

}  // namespace hundun
