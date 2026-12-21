// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "linsys_mg_plan_detail.hpp"

namespace hundun::mg {

std::size_t flat(Int3 shape, Int3 cell) noexcept {
  return static_cast<std::size_t>(cell.x) +
         static_cast<std::size_t>(shape.x) *
             (static_cast<std::size_t>(cell.y) +
              static_cast<std::size_t>(shape.y) *
                  static_cast<std::size_t>(cell.z));
}

std::size_t face_flat(Int3 extents, Int3 face) noexcept {
  return flat(extents, face);
}

template <class Implementation>
void copy_finest_coefficients(const Implementation& implementation,
                              double* base) noexcept {
  const detail::MgLevelStorage& level = implementation.levels[0U];
  double* const diagonal = detail::block(base, level.diagonal_offset);
  double* const x = detail::block(base, level.x_offset);
  double* const y = detail::block(base, level.y_offset);
  double* const z = detail::block(base, level.z_offset);
  double* const volumes = detail::block(base, level.volume_offset);
  const Int3 cells = level.view.local_shape;
  for (std::int32_t k = 0; k < cells.z; ++k) {
    for (std::int32_t j = 0; j < cells.y; ++j) {
      for (std::int32_t i = 0; i < cells.x; ++i) {
        const Int3 cell{i, j, k};
        diagonal[flat(cells, cell)] =
            implementation.coefficients.diagonal.unchecked(cell, 0U);
        const Int3 global{level.patch.begin.x + i, level.patch.begin.y + j,
                          level.patch.begin.z + k};
        volumes[flat(cells, cell)] =
            implementation.spec.geometry->x().widths().data[
                static_cast<std::size_t>(global.x)] *
            implementation.spec.geometry->y().widths().data[
                static_cast<std::size_t>(global.y)] *
            implementation.spec.geometry->z().widths().data[
                static_cast<std::size_t>(global.z)];
        // Solid identity rows constrain a correction to zero. Their unit
        // diagonal is not a physical reaction to aggregate into fluid rows.
        // Fluid volume carries that distinction through every coarse level.
        if (implementation.spec.activity.cells.size != 0U &&
            implementation.spec.activity.cells.data[flat(cells, cell)] == 0U)
          volumes[flat(cells, cell)] = 0.0;
      }
    }
  }
  const Int3 x_extents{cells.x + 1, cells.y, cells.z};
  const Int3 y_extents{cells.x, cells.y + 1, cells.z};
  const Int3 z_extents{cells.x, cells.y, cells.z + 1};
  for (std::int32_t k = 0; k < x_extents.z; ++k) {
    for (std::int32_t j = 0; j < x_extents.y; ++j) {
      for (std::int32_t i = 0; i < x_extents.x; ++i) {
        const Int3 face{i, j, k};
        const std::size_t index = face_flat(x_extents, face);
        x[index] = implementation.coefficients.x.unchecked(face) *
                   (implementation.spec.activity.x_faces.size == 0U
                        ? 1.0
                        : implementation.spec.activity.x_faces.data[index]);
      }
    }
  }
  for (std::int32_t k = 0; k < y_extents.z; ++k) {
    for (std::int32_t j = 0; j < y_extents.y; ++j) {
      for (std::int32_t i = 0; i < y_extents.x; ++i) {
        const Int3 face{i, j, k};
        const std::size_t index = face_flat(y_extents, face);
        y[index] = implementation.coefficients.y.unchecked(face) *
                   (implementation.spec.activity.y_faces.size == 0U
                        ? 1.0
                        : implementation.spec.activity.y_faces.data[index]);
      }
    }
  }
  for (std::int32_t k = 0; k < z_extents.z; ++k) {
    for (std::int32_t j = 0; j < z_extents.y; ++j) {
      for (std::int32_t i = 0; i < z_extents.x; ++i) {
        const Int3 face{i, j, k};
        const std::size_t index = face_flat(z_extents, face);
        z[index] = implementation.coefficients.z.unchecked(face) *
                   (implementation.spec.activity.z_faces.size == 0U
                        ? 1.0
                        : implementation.spec.activity.z_faces.data[index]);
      }
    }
  }
  if (implementation.spec.activity.cells.size != 0U) {
    for (std::int32_t k = 0; k < cells.z; ++k) {
      for (std::int32_t j = 0; j < cells.y; ++j) {
        for (std::int32_t i = 0; i < cells.x; ++i) {
          const Int3 cell{i, j, k};
          const std::size_t index = flat(cells, cell);
          if (implementation.spec.activity.cells.data[index] == 0U) {
            diagonal[index] = 1.0;
            continue;
          }
          const double original_faces =
              implementation.coefficients.x.unchecked(cell) +
              implementation.coefficients.x.unchecked({i + 1, j, k}) +
              implementation.coefficients.y.unchecked(cell) +
              implementation.coefficients.y.unchecked({i, j + 1, k}) +
              implementation.coefficients.z.unchecked(cell) +
              implementation.coefficients.z.unchecked({i, j, k + 1});
          const double active_faces =
              x[face_flat(x_extents, cell)] +
              x[face_flat(x_extents, {i + 1, j, k})] +
              y[face_flat(y_extents, cell)] +
              y[face_flat(y_extents, {i, j + 1, k})] +
              z[face_flat(z_extents, cell)] +
              z[face_flat(z_extents, {i, j, k + 1})];
          diagonal[index] = diagonal[index] - original_faces + active_faces;
        }
      }
    }
  }
}

// The bound includes physical boundary faces, so it also bounds the Neumann
// self contribution. Use the already masked coefficients: solid identity rows
// and removed IBM faces must not change the decision. This numeric decision is
// collective and immutable throughout a Krylov solve.
template <class Implementation>
Status select_diagonal_shortcut(Implementation& implementation,
                                const double* base, bool& selected) noexcept {
  selected = false;
  const auto& spec = implementation.spec;
  if (spec.policy.diagonal_shortcut_maximum_ratio == 0.0 ||
      spec.null_space != MgNullSpace::none ||
      spec.operator_class !=
          MgOperatorClass::symmetric_diagonally_dominant_m_matrix) return {};
  const auto& level = implementation.levels[0U];
  const Int3 cells = level.view.local_shape;
  const Int3 xe{cells.x + 1, cells.y, cells.z};
  const Int3 ye{cells.x, cells.y + 1, cells.z};
  const Int3 ze{cells.x, cells.y, cells.z + 1};
  const double* diagonal = detail::block(base, level.diagonal_offset);
  const double* x = detail::block(base, level.x_offset);
  const double* y = detail::block(base, level.y_offset);
  const double* z = detail::block(base, level.z_offset);
  double local_maximum = 0.0;
  for (std::int32_t k = 0; k < cells.z; ++k)
    for (std::int32_t j = 0; j < cells.y; ++j)
      for (std::int32_t i = 0; i < cells.x; ++i) {
        const Int3 cell{i, j, k};
        const double sum = x[face_flat(xe, cell)] + x[face_flat(xe, {i + 1, j, k})] +
                           y[face_flat(ye, cell)] + y[face_flat(ye, {i, j + 1, k})] +
                           z[face_flat(ze, cell)] + z[face_flat(ze, {i, j, k + 1})];
        local_maximum = std::max(local_maximum, sum / diagonal[flat(cells, cell)]);
      }
  double global_maximum = 0.0;
  const Status status = implementation.services.reductions->checked_max(
      {&local_maximum, 1U}, {&global_maximum, 1U}, {});
  implementation.lowest = implementation.services.reductions->lowest_failing_rank();
  if (status)
    selected = global_maximum <= spec.policy.diagonal_shortcut_maximum_ratio;
  return status;
}

// Rediscretise the conservative face-flux operator by summing all fine faces
// that tile a coarse face.  This preserves constants and flux conservation;
// the coarse diagonal is rebuilt from those faces, including the physical
// boundary contribution already encoded in the fine diagonal.
std::int32_t axis_component(Int3 value, int axis) noexcept {
  return axis == 0 ? value.x : (axis == 1 ? value.y : value.z);
}

void set_axis_component(Int3& value, int axis,
                        std::int32_t selected) noexcept {
  if (axis == 0) {
    value.x = selected;
  } else if (axis == 1) {
    value.y = selected;
  } else {
    value.z = selected;
  }
}

Int3 tensor_extents(Int3 cells, int face_axis) noexcept {
  if (face_axis >= 0) {
    set_axis_component(cells, face_axis,
                       axis_component(cells, face_axis) + 1);
  }
  return cells;
}

std::size_t tensor_plane_size(Int3 extents, int axis) noexcept {
  if (axis == 0) {
    return static_cast<std::size_t>(extents.y) *
           static_cast<std::size_t>(extents.z);
  }
  if (axis == 1) {
    return static_cast<std::size_t>(extents.x) *
           static_cast<std::size_t>(extents.z);
  }
  return static_cast<std::size_t>(extents.x) *
         static_cast<std::size_t>(extents.y);
}

std::size_t tensor_plane_offset(Int3 extents, int axis,
                                Int3 point) noexcept {
  if (axis == 0) {
    return static_cast<std::size_t>(point.y) +
           static_cast<std::size_t>(extents.y) *
               static_cast<std::size_t>(point.z);
  }
  if (axis == 1) {
    return static_cast<std::size_t>(point.x) +
           static_cast<std::size_t>(extents.x) *
               static_cast<std::size_t>(point.z);
  }
  return static_cast<std::size_t>(point.x) +
         static_cast<std::size_t>(extents.x) *
             static_cast<std::size_t>(point.y);
}

void pack_tensor_plane(const double* source, Int3 extents, int axis,
                       std::int32_t selected, double* wire) noexcept {
  if (axis == 0) {
    for (std::int32_t k = 0; k < extents.z; ++k)
      for (std::int32_t j = 0; j < extents.y; ++j)
        wire[static_cast<std::size_t>(j) +
             static_cast<std::size_t>(extents.y) * k] =
            source[flat(extents, {selected, j, k})];
  } else if (axis == 1) {
    for (std::int32_t k = 0; k < extents.z; ++k)
      for (std::int32_t i = 0; i < extents.x; ++i)
        wire[static_cast<std::size_t>(i) +
             static_cast<std::size_t>(extents.x) * k] =
            source[flat(extents, {i, selected, k})];
  } else {
    for (std::int32_t j = 0; j < extents.y; ++j)
      for (std::int32_t i = 0; i < extents.x; ++i)
        wire[static_cast<std::size_t>(i) +
             static_cast<std::size_t>(extents.x) * j] =
            source[flat(extents, {i, j, selected})];
  }
}

int tensor_rank_stride(const MeshPatch& patch, int axis) noexcept {
  return axis == 0
             ? 1
             : (axis == 1 ? patch.process_grid.x
                          : patch.process_grid.x * patch.process_grid.y);
}

// Aggregate one cell or face channel in x->y->z order.  At an odd ownership
// boundary, the upper rank sends an already-aggregated plane to the lower
// rank.  Consequently the y plane contains completed x aggregation and the z
// plane contains completed x/y aggregation, including edges and corners.
template <class Implementation, class Loader>
Status aggregate_tensor_channel(Implementation& implementation,
                                const detail::MgLevelStorage& fine,
                                const detail::MgLevelStorage& coarse,
                                int face_axis, int channel,
                                Loader&& load, double* target) noexcept {
  const std::size_t values = implementation.coefficient_tensor_values;
  const std::size_t plane_capacity =
      implementation.coefficient_tensor_plane;
  double* const first = implementation.coefficient_tensor_storage.data();
  double* const second = first + values;
  double* const send_wire = second + values;
  double* const receive_wire = send_wire + plane_capacity;
  Int3 global = fine.view.global_shape;
  MeshPatch patch = fine.patch;
  Int3 extents = tensor_extents(patch.cells, face_axis);
  const std::size_t initial_values = cell_count(extents);
  Status local = initial_values != 0U && initial_values <= values &&
                         target != nullptr
                     ? Status{}
                     : Status{StatusCode::invalid_plan, kMgPlan};
  Status agreed = consensus(implementation, local);
  if (!agreed) return agreed;
  for (std::int32_t k = 0; k < extents.z; ++k)
    for (std::int32_t j = 0; j < extents.y; ++j)
      for (std::int32_t i = 0; i < extents.x; ++i)
        first[flat(extents, {i, j, k})] = load(Int3{i, j, k});

  double* current = first;
  double* next = second;
  Status deferred{};
  for (int axis = 0; axis < 3; ++axis) {
    const std::uint8_t bit = static_cast<std::uint8_t>(1U << axis);
    if ((fine.coarsen_mask & bit) == 0U) continue;
    Int3 next_global = global;
    MeshPatch next_patch = patch;
    const std::int32_t begin = axis_component(patch.begin, axis);
    const std::int32_t end =
        begin + axis_component(patch.cells, axis);
    const std::int32_t global_extent = axis_component(global, axis);
    set_axis_component(next_global, axis, (global_extent + 1) / 2);
    set_axis_component(next_patch.begin, axis, (begin + 1) / 2);
    set_axis_component(next_patch.cells, axis,
                       (end + 1) / 2 - (begin + 1) / 2);
    const Int3 next_extents = tensor_extents(next_patch.cells, face_axis);
    const std::size_t next_values = cell_count(next_extents);
    const std::size_t plane = tensor_plane_size(extents, axis);
    const std::int32_t coordinate =
        axis_component(patch.process_coord, axis);
    const std::int32_t process_extent =
        axis_component(patch.process_grid, axis);
    const bool send = coordinate > 0 && begin > 0 && (begin & 1) != 0;
    const bool receive = coordinate + 1 < process_extent &&
                         end < global_extent && (end & 1) != 0;
    const int stride = tensor_rank_stride(patch, axis);
    const std::int64_t expected_rank =
        static_cast<std::int64_t>(patch.process_coord.x) +
        static_cast<std::int64_t>(patch.process_grid.x) *
            (static_cast<std::int64_t>(patch.process_coord.y) +
             static_cast<std::int64_t>(patch.process_grid.y) *
                 patch.process_coord.z);
    local = next_values != 0U && next_values <= values && plane != 0U &&
                    plane <= plane_capacity &&
                    plane <= static_cast<std::size_t>(
                                 std::numeric_limits<int>::max()) &&
                    expected_rank == implementation.rank
                ? Status{}
                : Status{StatusCode::invalid_plan, kMgPlan};
    if (local && !deferred) local = deferred;
    agreed = consensus(implementation, local);
    if (!agreed) return agreed;
    deferred = {};

    if (send) {
      // A normal-face channel needs the aligned face one fine interval inside
      // the upper patch.  Cell and tangential-face channels donate index zero.
      const std::int32_t selected = face_axis == axis ? 1 : 0;
      pack_tensor_plane(current, extents, axis, selected, send_wire);
    }
    const int mpi_status = MPI_Sendrecv(
        send_wire, send ? static_cast<int>(plane) : 0, MPI_DOUBLE,
        send ? implementation.rank - stride : MPI_PROC_NULL,
        23000 + static_cast<int>((&coarse - implementation.levels.data()) *
                                 32U) +
            channel * 4 + axis,
        receive_wire, receive ? static_cast<int>(plane) : 0, MPI_DOUBLE,
        receive ? implementation.rank + stride : MPI_PROC_NULL,
        23000 + static_cast<int>((&coarse - implementation.levels.data()) *
                                 32U) +
            channel * 4 + axis,
        implementation.communicator, MPI_STATUS_IGNORE);
    deferred = mpi_status == MPI_SUCCESS
                   ? Status{}
                   : Status{StatusCode::mpi_failure, kMgCollective};

    bool mapping_valid = mpi_status == MPI_SUCCESS;
    if (mapping_valid) {
      for (std::int32_t k = 0; k < next_extents.z; ++k) {
        for (std::int32_t j = 0; j < next_extents.y; ++j) {
          for (std::int32_t i = 0; i < next_extents.x; ++i) {
            const Int3 output{i, j, k};
            const std::int32_t coarse_global =
                axis_component(next_patch.begin, axis) +
                axis_component(output, axis);
            double value = 0.0;
            if (face_axis == axis) {
              const std::int32_t fine_global =
                  std::min(2 * coarse_global, global_extent);
              Int3 source = output;
              set_axis_component(source, axis, fine_global - begin);
              const std::int32_t selected = axis_component(source, axis);
              if (selected >= 0 && selected < axis_component(extents, axis)) {
                value = current[flat(extents, source)];
              } else if (receive && fine_global == end + 1) {
                value = receive_wire[tensor_plane_offset(extents, axis,
                                                         output)];
              } else {
                mapping_valid = false;
              }
            } else {
              const std::int32_t first_child = 2 * coarse_global;
              for (int child = 0; child < 2; ++child) {
                const std::int32_t fine_global = first_child + child;
                if (fine_global >= global_extent) continue;
                Int3 source = output;
                set_axis_component(source, axis, fine_global - begin);
                const std::int32_t selected = axis_component(source, axis);
                if (selected >= 0 &&
                    selected < axis_component(extents, axis)) {
                  value += current[flat(extents, source)];
                } else if (receive && fine_global == end) {
                  value += receive_wire[tensor_plane_offset(extents, axis,
                                                            output)];
                } else {
                  mapping_valid = false;
                }
              }
            }
            next[flat(next_extents, output)] = value;
          }
        }
      }
    }
    if (deferred && !mapping_valid)
      deferred = {StatusCode::invalid_plan, kMgPlan};
    std::swap(current, next);
    global = next_global;
    patch = next_patch;
    extents = next_extents;
  }
  const Int3 target_extents =
      tensor_extents(coarse.view.local_shape, face_axis);
  local = same_shape(global, coarse.view.global_shape) &&
                  same_shape(patch.begin, coarse.patch.begin) &&
                  same_shape(patch.cells, coarse.patch.cells) &&
                  same_shape(extents, target_extents)
              ? Status{}
              : Status{StatusCode::invalid_plan, kMgPlan};
  if (local && !deferred) local = deferred;
  agreed = consensus(implementation, local);
  if (!agreed) return agreed;
  std::copy_n(current, cell_count(extents), target);
  return {};
}

// Conservative cell quantities and face transmissibilities use the same
// tensor path.  Rebuilding the diagonal last gives both ranks bit-identical
// shared-face contributions and preserves an independently aggregated
// reaction/mass term.
template <class Implementation>
Status build_coarse_coefficients(Implementation& implementation,
                                 double* base) noexcept {
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  ++implementation.matrix_work.coarse_coefficient_builds;
#endif
  copy_finest_coefficients(implementation, base);
  for (std::size_t level_index = 1U;
       level_index < implementation.levels.size(); ++level_index) {
    const detail::MgLevelStorage& fine =
        implementation.levels[level_index - 1U];
    const detail::MgLevelStorage& coarse = implementation.levels[level_index];
    const Int3 fs = fine.view.local_shape;
    const Int3 cs = coarse.view.local_shape;
    const double* const fd = detail::block(base, fine.diagonal_offset);
    const double* const fx = detail::block(base, fine.x_offset);
    const double* const fy = detail::block(base, fine.y_offset);
    const double* const fz = detail::block(base, fine.z_offset);
    const double* const fv = detail::block(base, fine.volume_offset);
    double* const cd = detail::block(base, coarse.diagonal_offset);
    double* const cx = detail::block(base, coarse.x_offset);
    double* const cy = detail::block(base, coarse.y_offset);
    double* const cz = detail::block(base, coarse.z_offset);
    double* const cv = detail::block(base, coarse.volume_offset);
    const Int3 fxe{fs.x + 1, fs.y, fs.z};
    const Int3 fye{fs.x, fs.y + 1, fs.z};
    const Int3 fze{fs.x, fs.y, fs.z + 1};

    Status status = aggregate_tensor_channel(
        implementation, fine, coarse, -1, 0,
        [&](Int3 cell) noexcept { return fv[flat(fs, cell)]; }, cv);
    if (!status) return status;
    status = aggregate_tensor_channel(
        implementation, fine, coarse, -1, 1,
        [&](Int3 cell) noexcept {
          if (fv[flat(fs, cell)] == 0.0) return 0.0;
          const double faces = fx[face_flat(fxe, cell)] +
                               fx[face_flat(fxe, {cell.x + 1, cell.y,
                                                  cell.z})] +
                               fy[face_flat(fye, cell)] +
                               fy[face_flat(fye, {cell.x, cell.y + 1,
                                                  cell.z})] +
                               fz[face_flat(fze, cell)] +
                               fz[face_flat(fze, {cell.x, cell.y,
                                                  cell.z + 1})];
          return std::max(0.0, fd[flat(fs, cell)] - faces);
        },
        cd);
    if (!status) return status;
    status = aggregate_tensor_channel(
        implementation, fine, coarse, 0, 2,
        [&](Int3 face) noexcept { return fx[face_flat(fxe, face)]; }, cx);
    if (!status) return status;
    status = aggregate_tensor_channel(
        implementation, fine, coarse, 1, 3,
        [&](Int3 face) noexcept { return fy[face_flat(fye, face)]; }, cy);
    if (!status) return status;
    status = aggregate_tensor_channel(
        implementation, fine, coarse, 2, 4,
        [&](Int3 face) noexcept { return fz[face_flat(fze, face)]; }, cz);
    if (!status) return status;
    const Int3 cxe{cs.x + 1, cs.y, cs.z};
    const Int3 cye{cs.x, cs.y + 1, cs.z};
    const Int3 cze{cs.x, cs.y, cs.z + 1};
    Status local{};
    for (std::int32_t k = 0; k < cs.z; ++k) {
      for (std::int32_t j = 0; j < cs.y; ++j) {
        for (std::int32_t i = 0; i < cs.x; ++i) {
          const Int3 cell{i, j, k};
          const std::size_t index = flat(cs, cell);
          cd[index] += cx[face_flat(cxe, cell)] +
                       cx[face_flat(cxe, {i + 1, j, k})] +
                       cy[face_flat(cye, cell)] +
                       cy[face_flat(cye, {i, j + 1, k})] +
                       cz[face_flat(cze, cell)] +
                       cz[face_flat(cze, {i, j, k + 1})];
          if (cv[index] == 0.0) cd[index] = 1.0;
          if (cv[index] < 0.0 || !std::isfinite(cv[index]) ||
              !(cd[index] > 0.0) || !std::isfinite(cd[index])) {
            local = {StatusCode::numerical_failure, kMgCoefficient};
          }
        }
      }
    }
    status = consensus(implementation, local);
    if (!status) return status;
  }
  return {};
}

template <class Implementation>
Status validate_certified_hierarchy(const Implementation& implementation,
                                    const double* base,
                                    bool finest_only) noexcept {
  if (implementation.spec.operator_class !=
      MgOperatorClass::symmetric_diagonally_dominant_m_matrix) {
    return {};
  }
  if (base == nullptr || implementation.levels.empty()) {
    return {StatusCode::numerical_failure, kMgCoefficient};
  }
  for (std::size_t level_index = 0U;
       level_index < (finest_only ? 1U : implementation.levels.size()); ++level_index) {
    const detail::MgLevelStorage& level = implementation.levels[level_index];
    const Int3 cells = level.view.local_shape;
    const Int3 xe{cells.x + 1, cells.y, cells.z};
    const Int3 ye{cells.x, cells.y + 1, cells.z};
    const Int3 ze{cells.x, cells.y, cells.z + 1};
    const double* const diagonal = detail::block(base, level.diagonal_offset);
    const double* const x = detail::block(base, level.x_offset);
    const double* const y = detail::block(base, level.y_offset);
    const double* const z = detail::block(base, level.z_offset);
    const double* const volumes = detail::block(base, level.volume_offset);
    for (std::int32_t k = 0; k < cells.z; ++k) {
      for (std::int32_t j = 0; j < cells.y; ++j) {
        for (std::int32_t i = 0; i < cells.x; ++i) {
          const Int3 cell{i, j, k};
          const std::size_t index = flat(cells, cell);
          const double faces =
              x[face_flat(xe, cell)] +
              x[face_flat(xe, {i + 1, j, k})] +
              y[face_flat(ye, cell)] +
              y[face_flat(ye, {i, j + 1, k})] +
              z[face_flat(ze, cell)] +
              z[face_flat(ze, {i, j, k + 1})];
          const bool inactive = volumes[index] == 0.0;
          if (!std::isfinite(diagonal[index]) ||
              !(diagonal[index] > 0.0) || !std::isfinite(faces) ||
              faces < 0.0) {
            return {StatusCode::numerical_failure, kMgCoefficient};
          }
          if (inactive) {
            if (diagonal[index] != 1.0 || faces != 0.0) {
              return {StatusCode::numerical_failure, kMgCoefficient};
            }
          } else {
            if (faces > diagonal[index]) {
              return {StatusCode::numerical_failure, kMgCoefficient};
            }
          }
        }
      }
    }
  }
  return {};
}

// A diagonal application only consumes the finest operator. Refill and
// validate it before deciding whether coarse numeric work is needed. The
// unused coarse storage stays private; a later cycle selection rebuilds it
// fully before publication. Disabled policies preserve the ordinary path.
template <class Implementation>
Status prepare_diagonal_shortcut(Implementation& implementation,
                                 double* base, bool& selected) noexcept {
  selected = false;
  if (implementation.spec.policy.diagonal_shortcut_maximum_ratio == 0.0 ||
      implementation.spec.null_space != MgNullSpace::none ||
      implementation.spec.operator_class !=
          MgOperatorClass::symmetric_diagonally_dominant_m_matrix) return {};
  copy_finest_coefficients(implementation, base);
  const Status local = validate_certified_hierarchy(implementation, base, true);
  const Status agreed = consensus(implementation, local);
  if (!agreed) return agreed;
  return select_diagonal_shortcut(implementation, base, selected);
}

template Status build_coarse_coefficients(NativeCartesianMgPlan::Impl& implementation,
                                 double* base) noexcept;
template Status validate_certified_hierarchy(const NativeCartesianMgPlan::Impl& implementation,
                                    const double* base,
                                    bool finest_only) noexcept;
template Status prepare_diagonal_shortcut(NativeCartesianMgPlan::Impl& implementation,
                                 double* base, bool& selected) noexcept;

}  // namespace hundun::mg
