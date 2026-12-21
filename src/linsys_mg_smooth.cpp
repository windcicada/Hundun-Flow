// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "linsys_mg_plan_detail.hpp"

namespace hundun::mg {

template <CartesianAxis axis, class Implementation>
Status line_smooth_axis(Implementation& implementation, std::size_t level_index,
                       std::uint32_t sweeps, bool reverse,
                       StageId& stage, Status& deferred) noexcept {
  const detail::MgLevelStorage& level = implementation.levels[level_index];
  const Int3 cells = level.view.local_shape;
  const std::int32_t extent = axis == CartesianAxis::x
                                  ? cells.x
                                  : (axis == CartesianAxis::y ? cells.y
                                                              : cells.z);
  // A one-cell local line is a valid Thomas solve with both endpoint values
  // supplied by the halo. Keeping the line route also keeps exchange stages
  // identical across odd partitions whose neighbours own two cells.
  if (extent < 1 || extent > static_cast<std::int32_t>(
                                 implementation.spec.policy
                                     .line_relaxation_maximum_extent)) {
    return point_smooth(implementation, level_index, sweeps, reverse, false,
                        stage, deferred);
  }
  FieldView x = implementation.services.workspace->level(
      level_index, MgWorkspaceSlot::solution);
  FieldView rhs = implementation.services.workspace->level(
      level_index, MgWorkspaceSlot::rhs);
  FieldView work = implementation.services.workspace->level(
      level_index, MgWorkspaceSlot::temporary);
  const double* const base = implementation.hierarchy_storage.data();
  const double* const diagonal = detail::block(base, level.diagonal_offset);
  const double* const xf = detail::block(base, level.x_offset);
  const double* const yf = detail::block(base, level.y_offset);
  const double* const zf = detail::block(base, level.z_offset);
  const Int3 xe{cells.x + 1, cells.y, cells.z};
  const Int3 ye{cells.x, cells.y + 1, cells.z};
  const Int3 ze{cells.x, cells.y, cells.z + 1};
  const MgBoundarySet boundary = implementation.spec.boundaries;
  // Views keep the same payload throughout a sweep. Refresh the const view
  // after Halo publishes its revision, outside the per-cell Thomas loop.
  ConstFieldView read_x;
  const FieldView dprime = implementation.services.workspace->level(
      level_index, MgWorkspaceSlot::residual);
  const auto solve_one = [&](std::int32_t fixed_a,
                             std::int32_t fixed_b) noexcept {
    auto cell_at = [&](std::int32_t along) noexcept {
      return axis == CartesianAxis::x
                 ? Int3{along, fixed_a, fixed_b}
                 : (axis == CartesianAxis::y
                        ? Int3{fixed_a, along, fixed_b}
                        : Int3{fixed_a, fixed_b, along});
    };
    auto low_face = [&](Int3 cell) noexcept {
      return axis == CartesianAxis::x
                 ? xf[face_flat(xe, cell)]
                 : (axis == CartesianAxis::y
                        ? yf[face_flat(ye, cell)]
                        : zf[face_flat(ze, cell)]);
    };
    auto high_face = [&](Int3 cell) noexcept {
      return axis == CartesianAxis::x
                 ? xf[face_flat(xe, {cell.x + 1, cell.y, cell.z})]
                 : (axis == CartesianAxis::y
                        ? yf[face_flat(ye, {cell.x, cell.y + 1, cell.z})]
                        : zf[face_flat(ze, {cell.x, cell.y, cell.z + 1})]);
    };
    auto transverse_rhs = [&](Int3 c) noexcept {
      double value = rhs.unchecked(c, 0U);
      if (axis != CartesianAxis::x) {
        value += xf[face_flat(xe, c)] *
                 level_neighbor(read_x, level.patch,
                                level.view.global_shape, c, CartesianAxis::x,
                                -1, boundary.x_min, boundary.x_max);
        value += xf[face_flat(xe, {c.x + 1, c.y, c.z})] *
                 level_neighbor(read_x, level.patch,
                                level.view.global_shape, c, CartesianAxis::x,
                                1, boundary.x_min, boundary.x_max);
      }
      if (axis != CartesianAxis::y) {
        value += yf[face_flat(ye, c)] *
                 level_neighbor(read_x, level.patch,
                                level.view.global_shape, c, CartesianAxis::y,
                                -1, boundary.y_min, boundary.y_max);
        value += yf[face_flat(ye, {c.x, c.y + 1, c.z})] *
                 level_neighbor(read_x, level.patch,
                                level.view.global_shape, c, CartesianAxis::y,
                                1, boundary.y_min, boundary.y_max);
      }
      if (axis != CartesianAxis::z) {
        value += zf[face_flat(ze, c)] *
                 level_neighbor(read_x, level.patch,
                                level.view.global_shape, c, CartesianAxis::z,
                                -1, boundary.z_min, boundary.z_max);
        value += zf[face_flat(ze, {c.x, c.y, c.z + 1})] *
                 level_neighbor(read_x, level.patch,
                                level.view.global_shape, c, CartesianAxis::z,
                                1, boundary.z_min, boundary.z_max);
      }
      return value;
    };
    // Thomas forward pass. temporary stores c-prime while residual stores
    // d-prime; both arrays are persistent MG workspace slots.
    for (std::int32_t n = 0; n < extent; ++n) {
      const Int3 c = cell_at(n);
      double a = n == 0 ? 0.0 : -low_face(c);
      double b = diagonal[flat(cells, c)];
      const double cc = n + 1 == extent ? 0.0 : -high_face(c);
      double d = transverse_rhs(c);
      if (n == 0) {
        d += low_face(c) * level_neighbor(
                                    read_x, level.patch,
                                    level.view.global_shape, c, axis, -1,
                                    axis == CartesianAxis::x
                                        ? boundary.x_min
                                        : (axis == CartesianAxis::y
                                               ? boundary.y_min
                                               : boundary.z_min),
                                    axis == CartesianAxis::x
                                        ? boundary.x_max
                                        : (axis == CartesianAxis::y
                                               ? boundary.y_max
                                               : boundary.z_max));
      }
      if (n + 1 == extent) {
        d += high_face(c) * level_neighbor(
                                     read_x, level.patch,
                                     level.view.global_shape, c, axis, 1,
                                     axis == CartesianAxis::x
                                         ? boundary.x_min
                                         : (axis == CartesianAxis::y
                                                ? boundary.y_min
                                                : boundary.z_min),
                                     axis == CartesianAxis::x
                                         ? boundary.x_max
                                         : (axis == CartesianAxis::y
                                                ? boundary.y_max
                                                : boundary.z_max));
      }
      if (n > 0) {
        const Int3 previous = cell_at(n - 1);
        const double denominator = b - a * work.unchecked(previous, 0U);
        if (!(std::abs(denominator) >
              std::numeric_limits<double>::min())) return false;
        work.unchecked(c, 0U) = cc / denominator;
        dprime.unchecked(c, 0U) =
            (d - a * dprime.unchecked(previous, 0U)) / denominator;
      } else {
        if (!(std::abs(b) > std::numeric_limits<double>::min())) return false;
        work.unchecked(c, 0U) = cc / b;
        dprime.unchecked(c, 0U) = d / b;
      }
    }
    for (std::int32_t n = extent; n-- > 0;) {
      const Int3 c = cell_at(n);
      const double value = n + 1 == extent
                               ? dprime.unchecked(c, 0U)
                               : dprime.unchecked(c, 0U) -
                                     work.unchecked(c, 0U) *
                                         x.unchecked(cell_at(n + 1), 0U);
      x.unchecked(c, 0U) = value;
    }
    return true;
  };
  for (std::uint32_t sweep = 0U; sweep < sweeps; ++sweep) {
    Status status = exchange_solution(implementation, level_index, x,
                                      stage++);
    if (!status) return status;
    read_x = as_const(x);
    bool okay = true;
    const std::int32_t a_extent = axis == CartesianAxis::x ? cells.y : cells.x;
    const std::int32_t b_extent = axis == CartesianAxis::z ? cells.y : cells.z;
    if (reverse) {
      for (std::int32_t b = b_extent; b-- > 0;)
        for (std::int32_t a = a_extent; a-- > 0;) okay = solve_one(a, b) && okay;
    } else {
      for (std::int32_t b = 0; b < b_extent; ++b)
        for (std::int32_t a = 0; a < a_extent; ++a) okay = solve_one(a, b) && okay;
    }
    if (!okay && deferred) {
      deferred = {StatusCode::numerical_failure, kMgApply};
    }
  }
  Status status = implementation.services.workspace->revise_level(
      level_index, MgWorkspaceSlot::solution);
  if (status) status = implementation.services.workspace->revise_level(
      level_index, MgWorkspaceSlot::temporary);
  if (status) status = implementation.services.workspace->revise_level(
      level_index, MgWorkspaceSlot::residual);
  return status;
}

// Dispatch once per sweep group so cell/face indexing and transverse
// neighbour selection specialize for the active line direction.
template <class Implementation>
Status line_smooth(Implementation& implementation, std::size_t level_index,
                   std::uint32_t sweeps, bool reverse, StageId& stage,
                   Status& deferred, std::uint8_t selected_mask = 0U) noexcept {
  const auto mask = selected_mask == 0U
      ? implementation.levels[level_index].view.line_axis_mask : selected_mask;
  if (mask == detail::kMgAxisX)
    return line_smooth_axis<CartesianAxis::x>(implementation,level_index,sweeps,
                                             reverse,stage,deferred);
  if (mask == detail::kMgAxisY)
    return line_smooth_axis<CartesianAxis::y>(implementation,level_index,sweeps,
                                             reverse,stage,deferred);
  if (mask == detail::kMgAxisZ)
    return line_smooth_axis<CartesianAxis::z>(implementation,level_index,sweeps,
                                             reverse,stage,deferred);
  return point_smooth(implementation,level_index,sweeps,reverse,false,stage,deferred);
}

template <class Implementation>
Status smooth(Implementation& implementation, std::size_t level,
              std::uint32_t sweeps, bool reverse,
              bool retain_final_matrix_action, StageId& stage,
              Status& deferred) noexcept {
  const std::uint8_t mask = implementation.levels[level].view.line_axis_mask;
  if (mask == 0U) {
    return point_smooth(implementation, level, sweeps, reverse,
                        retain_final_matrix_action, stage, deferred);
  }
  const std::uint8_t axes[3]{detail::kMgAxisX, detail::kMgAxisY,
                             detail::kMgAxisZ};
  if (reverse) {
    for (std::size_t index = 3U; index-- > 0U;) {
      if ((mask & axes[index]) != 0U) {
        const Status status = line_smooth(implementation, level, sweeps,
                                          true, stage, deferred, axes[index]);
        if (!status) return status;
      }
    }
  } else {
    for (const std::uint8_t axis : axes) {
      if ((mask & axis) != 0U) {
        const Status status = line_smooth(implementation, level, sweeps,
                                          false, stage, deferred, axis);
        if (!status) return status;
      }
    }
  }
  return {};
}

template Status smooth(NativeCartesianMgPlan::Impl& implementation, std::size_t level,
              std::uint32_t sweeps, bool reverse,
              bool retain_final_matrix_action, StageId& stage,
              Status& deferred) noexcept;

}  // namespace hundun::mg
