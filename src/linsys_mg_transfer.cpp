// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "linsys_mg_plan_detail.hpp"

namespace hundun::mg {

double ghost_or_local(ConstFieldView field, Int3 local) noexcept {
  return field.unchecked(local, 0U);
}

template <class Implementation>
Status restrict_residual(Implementation& implementation,
                         std::size_t fine_index, StageId& stage) noexcept {
  const detail::MgLevelStorage& fine = implementation.levels[fine_index];
  const detail::MgLevelStorage& coarse = implementation.levels[fine_index + 1U];
  FieldView fr = implementation.services.workspace->level(
      fine_index, MgWorkspaceSlot::residual);
  // A transfer may need one donor owned by a neighbouring fine patch when a
  // ceil-mapped partition boundary is odd.
  Status status = implementation.services.workspace->revise_level(
      fine_index, MgWorkspaceSlot::residual);
  fr = implementation.services.workspace->level(
      fine_index, MgWorkspaceSlot::residual);
  if (!status) return status;
  HaloTicket ticket;
  std::array<FieldView, 1U> views{fr};
  HaloEngine* const halo = halo_for(implementation, fine_index);
  status = implementation.prepared_halo_epoch
               ? halo->begin_prepared(
                     stage++, {views.data(), views.size()},
                     implementation.prepared_halo_deferred, ticket)
               : halo->begin(stage++, {views.data(), views.size()}, ticket);
  if (status) {
    status = implementation.prepared_halo_epoch
                 ? halo->finish_prepared(
                       ticket, {views.data(), views.size()},
                       implementation.prepared_halo_deferred)
                 : halo->finish(ticket, {views.data(), views.size()});
    fr = views[0U];
  }
  if (!status) implementation.lowest = halo->lowest_failing_rank();
  if (!status) return status;
  FieldView crhs = implementation.services.workspace->level(
      fine_index + 1U, MgWorkspaceSlot::rhs);
  FieldView cx = implementation.services.workspace->level(
      fine_index + 1U, MgWorkspaceSlot::solution);
  const std::uint8_t mask = fine.coarsen_mask;
  const bool mx = (mask & detail::kMgAxisX) != 0U;
  const bool my = (mask & detail::kMgAxisY) != 0U;
  const bool mz = (mask & detail::kMgAxisZ) != 0U;
  const Int3 cs = coarse.view.local_shape;
  const ConstFieldView fine_residual = as_const(fr);
  for (std::int32_t ck = 0; ck < cs.z; ++ck) {
    for (std::int32_t cj = 0; cj < cs.y; ++cj) {
      for (std::int32_t ci = 0; ci < cs.x; ++ci) {
        const Int3 cg{coarse.patch.begin.x + ci,
                      coarse.patch.begin.y + cj,
                      coarse.patch.begin.z + ck};
        const std::int32_t xb = mx ? 2 * cg.x : cg.x;
        const std::int32_t yb = my ? 2 * cg.y : cg.y;
        const std::int32_t zb = mz ? 2 * cg.z : cg.z;
        double residual_sum = 0.0;
        for (int dz = 0; dz < (mz ? 2 : 1); ++dz)
          for (int dy = 0; dy < (my ? 2 : 1); ++dy)
            for (int dx = 0; dx < (mx ? 2 : 1); ++dx) {
              const Int3 fg{xb + dx, yb + dy, zb + dz};
              if (fg.x >= fine.view.global_shape.x ||
                  fg.y >= fine.view.global_shape.y ||
                  fg.z >= fine.view.global_shape.z) continue;
              const Int3 local{fg.x - fine.patch.begin.x,
                               fg.y - fine.patch.begin.y,
                               fg.z - fine.patch.begin.z};
              residual_sum += ghost_or_local(fine_residual, local);
            }
        // Pressure/momentum coefficients and right-hand sides are stored as
        // finite-volume integrated equations.  The coarse conservative row
        // is the sum of its child rows, so its defect must use the same sum;
        // a volume average is dimensionally inconsistent with the summed
        // reaction and face coefficients and suppresses coarse correction.
        crhs.unchecked({ci, cj, ck}, 0U) = residual_sum;
        cx.unchecked({ci, cj, ck}, 0U) = 0.0;
      }
    }
  }
  status = implementation.services.workspace->revise_level(
      fine_index + 1U, MgWorkspaceSlot::rhs);
  if (status && implementation.spec.null_space == MgNullSpace::constant) {
    crhs = implementation.services.workspace->level(
        fine_index + 1U, MgWorkspaceSlot::rhs);
    status = project_constant(implementation, fine_index + 1U, crhs);
    if (status) {
      status = implementation.services.workspace->revise_level(
          fine_index + 1U, MgWorkspaceSlot::rhs);
    }
  }
  if (status) status = implementation.services.workspace->revise_level(
      fine_index + 1U, MgWorkspaceSlot::solution);
  return status;
}

template <class Implementation>
Status extend_prolongation_face_halos(
    Implementation& implementation, std::size_t coarse_index,
    FieldView solution, StageId& stage, Status& deferred) noexcept {
  const detail::MgLevelStorage& coarse = implementation.levels[coarse_index];
  const MeshPatch patch = coarse.patch;
  const MgBoundarySet boundary = implementation.spec.boundaries;
  const bool periodic[3]{boundary.x_min == MgBoundaryKind::periodic,
                         boundary.y_min == MgBoundaryKind::periodic,
                         boundary.z_min == MgBoundaryKind::periodic};
  const std::uint8_t fine_mask =
      implementation.levels[coarse_index - 1U].coarsen_mask;
  const bool active[3]{
      (fine_mask & detail::kMgAxisX) != 0U &&
          (patch.process_grid.x > 1 || periodic[0]),
      (fine_mask & detail::kMgAxisY) != 0U &&
          (patch.process_grid.y > 1 || periodic[1]),
      (fine_mask & detail::kMgAxisZ) != 0U &&
          (patch.process_grid.z > 1 || periodic[2])};
  const int active_axes = static_cast<int>(active[0]) +
                          static_cast<int>(active[1]) +
                          static_cast<int>(active[2]);
  if (active_axes < 2) return {};

  constexpr int tag_base = 25000;
  static_assert(tag_base +
                        static_cast<int>(detail::kMgMaximumLevels * 8U) + 5 <=
                    32767,
                "prolongation extension tags fit MPI's required tag range");
  const auto component = [](Int3 value, int axis) noexcept {
    return axis == 0 ? value.x : (axis == 1 ? value.y : value.z);
  };
  const auto neighbor = [&](int axis, int direction) noexcept {
    int coordinate[3]{patch.process_coord.x, patch.process_coord.y,
                      patch.process_coord.z};
    const int grid[3]{patch.process_grid.x, patch.process_grid.y,
                      patch.process_grid.z};
    coordinate[axis] += direction;
    if (coordinate[axis] < 0 || coordinate[axis] >= grid[axis]) {
      if (!periodic[axis]) return MPI_PROC_NULL;
      coordinate[axis] = coordinate[axis] < 0 ? grid[axis] - 1 : 0;
    }
    return coordinate[0] + grid[0] *
                               (coordinate[1] + grid[1] * coordinate[2]);
  };

  bool prior[3]{};
  bool first = true;
  Status local{};
  const Int3 cells = coarse.view.local_shape;
  for (int axis = 0; axis < 3; ++axis) {
    if (!active[axis]) continue;
    if (first) {
      prior[axis] = true;
      first = false;
      continue;
    }
    ++stage;
    std::int32_t begin[3]{};
    std::int32_t end[3]{cells.x, cells.y, cells.z};
    end[axis] = 1;
    std::size_t count = 1U;
    for (int selected = 0; selected < 3; ++selected) {
      if (selected == axis) continue;
      if (prior[selected]) {
        begin[selected] = -1;
        ++end[selected];
      }
      // The exchanged-axis coordinate changes, while every plane coordinate
      // is retained.  Thus peers have equal counts under uneven partitions.
      count *= static_cast<std::size_t>(end[selected] - begin[selected]);
    }
    double* const send_min =
        implementation.prolongation_extension_send.data();
    double* const send_max = send_min + count;
    double* const receive_min =
        implementation.prolongation_extension_receive.data();
    double* const receive_max = receive_min + count;
    const auto pack = [&](std::int32_t selected,
                          double* wire) noexcept {
      std::size_t cursor = 0U;
      for (std::int32_t k = begin[2]; k < end[2]; ++k)
        for (std::int32_t j = begin[1]; j < end[1]; ++j)
          for (std::int32_t i = begin[0]; i < end[0]; ++i) {
            Int3 cell{i, j, k};
            if (axis == 0) cell.x = selected;
            if (axis == 1) cell.y = selected;
            if (axis == 2) cell.z = selected;
            wire[cursor++] = solution.unchecked(cell, 0U);
          }
    };
    pack(0, send_min);
    pack(component(cells, axis) - 1, send_max);

    const int minus = neighbor(axis, -1);
    const int plus = neighbor(axis, 1);
    const int minus_tag =
        tag_base + static_cast<int>(coarse_index * 8U + axis * 2U);
    const int plus_tag = minus_tag + 1;
    // Fixed blocking pairs have no request lifecycle to leak on an MPI error.
    // The first sends the minimum plane toward minus and receives the plus
    // neighbor's minimum plane; the second is the exact maximum-plane dual.
    int mpi_status = observe_mg_phase(
        implementation, coarse_index, &MgLevelApplyProfile::direct_mpi,
        [&]() noexcept {
          return MPI_Sendrecv(
              send_min, static_cast<int>(count), MPI_DOUBLE, minus, plus_tag,
              receive_max, static_cast<int>(count), MPI_DOUBLE, plus, plus_tag,
              implementation.communicator, MPI_STATUS_IGNORE);
        });
    if (mpi_status != MPI_SUCCESS && local) {
      local = {StatusCode::mpi_failure, kMgCollective};
    }
    mpi_status = observe_mg_phase(
        implementation, coarse_index, &MgLevelApplyProfile::direct_mpi,
        [&]() noexcept {
          return MPI_Sendrecv(
              send_max, static_cast<int>(count), MPI_DOUBLE, plus, minus_tag,
              receive_min, static_cast<int>(count), MPI_DOUBLE, minus, minus_tag,
              implementation.communicator, MPI_STATUS_IGNORE);
        });
    if (mpi_status != MPI_SUCCESS && local) {
      local = {StatusCode::mpi_failure, kMgCollective};
    }

    if (local) {
      const std::uint64_t messages =
          static_cast<std::uint64_t>(minus != MPI_PROC_NULL) +
          static_cast<std::uint64_t>(plus != MPI_PROC_NULL);
      const std::uint64_t payload_bytes =
          count > UINT64_MAX / sizeof(double)
              ? UINT64_MAX
              : static_cast<std::uint64_t>(count) * sizeof(double);
      const std::uint64_t bytes =
          messages == 0U || payload_bytes <= UINT64_MAX / (2U * messages)
              ? 2U * messages * payload_bytes
              : UINT64_MAX;
      const auto saturating_add = [](std::uint64_t& target,
                                     std::uint64_t increment) noexcept {
        target = increment > UINT64_MAX - target ? UINT64_MAX
                                                  : target + increment;
      };
      saturating_add(implementation.runtime_counters.point_to_point_messages,
                     messages);
      saturating_add(implementation.runtime_counters.point_to_point_bytes,
                     bytes);
      const auto unpack = [&](std::int32_t selected,
                              const double* wire) noexcept {
        std::size_t cursor = 0U;
        for (std::int32_t k = begin[2]; k < end[2]; ++k)
          for (std::int32_t j = begin[1]; j < end[1]; ++j)
            for (std::int32_t i = begin[0]; i < end[0]; ++i) {
              Int3 cell{i, j, k};
              if (axis == 0) cell.x = selected;
              if (axis == 1) cell.y = selected;
              if (axis == 2) cell.z = selected;
              solution.unchecked(cell, 0U) = wire[cursor++];
            }
      };
      if (minus != MPI_PROC_NULL) unpack(-1, receive_min);
      if (plus != MPI_PROC_NULL) {
        unpack(component(cells, axis), receive_max);
      }
    }
    prior[axis] = true;
  }
  if (!local && deferred) deferred = local;
  return {};
}

template <class Implementation>
Status prolongate_add(Implementation& implementation,
                      std::size_t fine_index, StageId& stage,
                      Status& deferred) noexcept {
  const detail::MgLevelStorage& fine = implementation.levels[fine_index];
  const detail::MgLevelStorage& coarse = implementation.levels[fine_index + 1U];
  FieldView fx = implementation.services.workspace->level(
      fine_index, MgWorkspaceSlot::solution);
  FieldView coarse_solution = implementation.services.workspace->level(
      fine_index + 1U, MgWorkspaceSlot::solution);
  Status status = exchange_solution(implementation, fine_index + 1U,
                                    coarse_solution, stage++);
  if (!status) return status;
  status = extend_prolongation_face_halos(
      implementation, fine_index + 1U, coarse_solution, stage, deferred);
  if (!status) return status;
  const ConstFieldView cx = as_const(coarse_solution);
  const bool mx = (fine.coarsen_mask & detail::kMgAxisX) != 0U;
  const bool my = (fine.coarsen_mask & detail::kMgAxisY) != 0U;
  const bool mz = (fine.coarsen_mask & detail::kMgAxisZ) != 0U;
  const MgBoundarySet boundary = implementation.spec.boundaries;
  const bool periodic_x = boundary.x_min == MgBoundaryKind::periodic;
  const bool periodic_y = boundary.y_min == MgBoundaryKind::periodic;
  const bool periodic_z = boundary.z_min == MgBoundaryKind::periodic;
  const Int3 fs = fine.view.local_shape;
  const double* const fluid_volumes = detail::block(
      implementation.hierarchy_storage.data(), fine.volume_offset);
  for (std::int32_t k = 0; k < fs.z; ++k)
    for (std::int32_t j = 0; j < fs.y; ++j)
      for (std::int32_t i = 0; i < fs.x; ++i) {
        if (fluid_volumes[flat(fs, {i,j,k})] == 0.0) {
          fx.unchecked({i,j,k}, 0U) = 0.0;
          continue;
        }
        const Int3 fg{fine.patch.begin.x + i, fine.patch.begin.y + j,
                      fine.patch.begin.z + k};
        const auto interpolation = [](std::int32_t fine_global,
                                      bool coarsened,
                                      std::int32_t coarse_extent,
                                      bool periodic,
                                      std::int32_t& left,
                                      std::int32_t& right,
                                      double& right_weight) noexcept {
          if (!coarsened) {
            left = fine_global;
            right = fine_global;
            right_weight = 0.0;
            return;
          }
          const std::int32_t parent = fine_global / 2;
          if ((fine_global & 1) == 0) {
            left = parent - 1;
            right = parent;
            right_weight = 0.75;
          } else {
            left = parent;
            right = parent + 1;
            right_weight = 0.25;
          }
          // Periodic endpoint indices deliberately remain -1/coarse_extent:
          // exchange_solution populated those one-cell halo locations with
          // the wrapped coarse neighbor.  Physical endpoints retain their
          // established constant-extension clamp.
          if (!periodic && left < 0) {
            left = 0;
            right = 0;
            right_weight = 0.0;
          } else if (!periodic && right >= coarse_extent) {
            left = coarse_extent - 1;
            right = coarse_extent - 1;
            right_weight = 0.0;
          }
        };
        std::int32_t xl = 0, xr = 0, yl = 0, yr = 0, zl = 0, zr = 0;
        double xw = 0.0, yw = 0.0, zw = 0.0;
        interpolation(fg.x, mx, coarse.view.global_shape.x, periodic_x, xl,
                      xr, xw);
        interpolation(fg.y, my, coarse.view.global_shape.y, periodic_y, yl,
                      yr, yw);
        interpolation(fg.z, mz, coarse.view.global_shape.z, periodic_z, zl,
                      zr, zw);
        double value = 0.0;
        for (int az = 0; az < (zl == zr ? 1 : 2); ++az) {
          const std::int32_t gz = az == 0 ? zl : zr;
          const double wz = az == 0 ? 1.0 - zw : zw;
          for (int ay = 0; ay < (yl == yr ? 1 : 2); ++ay) {
            const std::int32_t gy = ay == 0 ? yl : yr;
            const double wy = ay == 0 ? 1.0 - yw : yw;
            for (int ax = 0; ax < (xl == xr ? 1 : 2); ++ax) {
              const std::int32_t gx = ax == 0 ? xl : xr;
              const double wx = ax == 0 ? 1.0 - xw : xw;
              const Int3 local{gx - coarse.patch.begin.x,
                               gy - coarse.patch.begin.y,
                               gz - coarse.patch.begin.z};
              value += wx * wy * wz * cx.unchecked(local, 0U);
            }
          }
        }
        fx.unchecked({i, j, k}, 0U) += value;
      }
  return {};
}

template Status restrict_residual(NativeCartesianMgPlan::Impl& implementation,
                         std::size_t fine_index, StageId& stage) noexcept;
template Status prolongate_add(NativeCartesianMgPlan::Impl& implementation,
                      std::size_t fine_index, StageId& stage,
                      Status& deferred) noexcept;

}  // namespace hundun::mg
