// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "linsys_mg_plan_detail.hpp"

namespace hundun::mg {

bool exterior(const MeshPatch& patch, Int3 global, CartesianAxis axis,
              bool minimum) noexcept {
  const std::int32_t begin = axis == CartesianAxis::x
                                 ? patch.begin.x
                                 : (axis == CartesianAxis::y ? patch.begin.y
                                                             : patch.begin.z);
  const std::int32_t count = axis == CartesianAxis::x
                                 ? patch.cells.x
                                 : (axis == CartesianAxis::y ? patch.cells.y
                                                             : patch.cells.z);
  const std::int32_t extent = axis == CartesianAxis::x
                                  ? global.x
                                  : (axis == CartesianAxis::y ? global.y
                                                              : global.z);
  return minimum ? begin == 0 : begin + count == extent;
}

double level_neighbor(ConstFieldView field, const MeshPatch& patch,
                      Int3 global, Int3 cell, CartesianAxis axis,
                      int direction, MgBoundaryKind minimum,
                      MgBoundaryKind maximum) noexcept {
  Int3 selected = cell;
  std::int32_t* index = axis == CartesianAxis::x
                            ? &selected.x
                            : (axis == CartesianAxis::y ? &selected.y
                                                        : &selected.z);
  const std::int32_t extent = axis == CartesianAxis::x
                                  ? field.interior.x
                                  : (axis == CartesianAxis::y
                                         ? field.interior.y
                                         : field.interior.z);
  *index += direction;
  if (*index >= 0 && *index < extent) {
    return field.unchecked(selected, 0U);
  }
  const bool at_global = exterior(patch, global, axis, direction < 0);
  if (!at_global) {
    return field.unchecked(selected, 0U);
  }
  const MgBoundaryKind boundary = direction < 0 ? minimum : maximum;
  if (boundary == MgBoundaryKind::periodic) {
    // Periodic topology is part of every reserved level halo, including the
    // single-rank local-copy case.  Reading that ghost keeps the operator
    // identical when a periodic axis is repartitioned.
    return field.unchecked(selected, 0U);
  }
  if (boundary == MgBoundaryKind::neumann) {
    *index = direction < 0 ? 0 : extent - 1;
    return field.unchecked(selected, 0U);
  }
  return 0.0;
}

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
double level_matrix_value_reference(const detail::MgLevelStorage& level,
                          ConstFieldView input, Int3 cells, Int3 xe, Int3 ye,
                          Int3 ze, const double* diagonal, const double* x,
                          const double* y, const double* z,
                          const MgBoundarySet& boundary, Int3 cell) noexcept {
  const std::int32_t i = cell.x;
  const std::int32_t j = cell.y;
  const std::int32_t k = cell.z;
  double value = diagonal[flat(cells, cell)] * input.unchecked(cell, 0U);
  value -= x[face_flat(xe, {i, j, k})] *
           level_neighbor(input, level.patch, level.view.global_shape, cell,
                          CartesianAxis::x, -1, boundary.x_min,
                          boundary.x_max);
  value -= x[face_flat(xe, {i + 1, j, k})] *
           level_neighbor(input, level.patch, level.view.global_shape, cell,
                          CartesianAxis::x, 1, boundary.x_min,
                          boundary.x_max);
  value -= y[face_flat(ye, {i, j, k})] *
           level_neighbor(input, level.patch, level.view.global_shape, cell,
                          CartesianAxis::y, -1, boundary.y_min,
                          boundary.y_max);
  value -= y[face_flat(ye, {i, j + 1, k})] *
           level_neighbor(input, level.patch, level.view.global_shape, cell,
                          CartesianAxis::y, 1, boundary.y_min,
                          boundary.y_max);
  value -= z[face_flat(ze, {i, j, k})] *
           level_neighbor(input, level.patch, level.view.global_shape, cell,
                          CartesianAxis::z, -1, boundary.z_min,
                          boundary.z_max);
  value -= z[face_flat(ze, {i, j, k + 1})] *
           level_neighbor(input, level.patch, level.view.global_shape, cell,
                          CartesianAxis::z, 1, boundary.z_min,
                          boundary.z_max);
  return value;
}
#endif

struct PointRowView {
  const double* input{};
  const double* input_x_low{};
  const double* input_x_high{};
  const double* input_y_low{};
  const double* input_y_high{};
  const double* input_z_low{};
  const double* input_z_high{};
  const double* diagonal{};
  const double* x_coefficient{};
  const double* y_coefficient_low{};
  const double* y_coefficient_high{};
  const double* z_coefficient_low{};
  const double* z_coefficient_high{};
};

const double* point_row_boundary_pointer(
    const double* padded, const double* self, const double* zero,
    detail::MgPointBoundaryMode mode) noexcept {
  switch (mode) {
    case detail::MgPointBoundaryMode::padded_ghost:
      return padded;
    case detail::MgPointBoundaryMode::self:
      return self;
    case detail::MgPointBoundaryMode::zero:
      return zero;
  }
  return zero;
}

PointRowView point_row(ConstFieldView input, const double* diagonal,
                       const double* x, const double* y, const double* z,
                       Int3 cells, std::int32_t j, std::int32_t k,
                       const std::array<detail::MgPointBoundaryMode, 6U>&
                           boundary_modes,
                       const double* zero) noexcept {
  const std::size_t cell_row =
      (static_cast<std::size_t>(k) * static_cast<std::size_t>(cells.y) +
       static_cast<std::size_t>(j)) * static_cast<std::size_t>(cells.x);
  const std::size_t x_row =
      (static_cast<std::size_t>(k) * static_cast<std::size_t>(cells.y) +
       static_cast<std::size_t>(j)) * static_cast<std::size_t>(cells.x + 1);
  const std::size_t y_row =
      (static_cast<std::size_t>(k) *
           static_cast<std::size_t>(cells.y + 1) +
       static_cast<std::size_t>(j)) * static_cast<std::size_t>(cells.x);
  const std::size_t z_row = cell_row;
  const std::size_t z_next_row =
      (static_cast<std::size_t>(k + 1) * static_cast<std::size_t>(cells.y) +
       static_cast<std::size_t>(j)) * static_cast<std::size_t>(cells.x);
  const double* const input_row =
      input.base + static_cast<std::size_t>(k) * input.stride_z +
      static_cast<std::size_t>(j) * input.stride_y;
  return {
      input_row,
      point_row_boundary_pointer(
          input_row - static_cast<std::ptrdiff_t>(1U), input_row, zero,
          boundary_modes[0U]),
      point_row_boundary_pointer(
          input_row + static_cast<std::ptrdiff_t>(cells.x),
          input_row + static_cast<std::ptrdiff_t>(cells.x - 1), zero,
          boundary_modes[1U]),
      j > 0
          ? input_row - static_cast<std::ptrdiff_t>(input.stride_y)
          : point_row_boundary_pointer(
                input_row - static_cast<std::ptrdiff_t>(input.stride_y),
                input_row, zero, boundary_modes[2U]),
      j + 1 < cells.y
          ? input_row + static_cast<std::ptrdiff_t>(input.stride_y)
          : point_row_boundary_pointer(
                input_row + static_cast<std::ptrdiff_t>(input.stride_y),
                input_row, zero, boundary_modes[3U]),
      k > 0
          ? input_row - static_cast<std::ptrdiff_t>(input.stride_z)
          : point_row_boundary_pointer(
                input_row - static_cast<std::ptrdiff_t>(input.stride_z),
                input_row, zero, boundary_modes[4U]),
      k + 1 < cells.z
          ? input_row + static_cast<std::ptrdiff_t>(input.stride_z)
          : point_row_boundary_pointer(
                input_row + static_cast<std::ptrdiff_t>(input.stride_z),
                input_row, zero, boundary_modes[5U]),
      diagonal + cell_row,
      x + x_row,
      y + y_row,
      y + y_row + static_cast<std::size_t>(cells.x),
      z + z_row,
      z + z_next_row,
  };
}

double point_row_value(const PointRowView& row, std::int32_t nx,
                       std::int32_t i) noexcept {
  const std::size_t index = static_cast<std::size_t>(i);
  const double x_low =
      i > 0
          ? row.input[index - 1U]
          : row.input_x_low[0U];
  const double x_high =
      i + 1 < nx
          ? row.input[index + 1U]
          : row.input_x_high[0U];
  double value = row.diagonal[index] * row.input[index];
  value -= row.x_coefficient[index] * x_low;
  value -= row.x_coefficient[index + 1U] * x_high;
  value -= row.y_coefficient_low[index] * row.input_y_low[index];
  value -= row.y_coefficient_high[index] * row.input_y_high[index];
  value -= row.z_coefficient_low[index] * row.input_z_low[index];
  value -= row.z_coefficient_high[index] * row.input_z_high[index];
  return value;
}

template <bool Defect>
void point_row_bulk_kernel(const PointRowView& row, const double* rhs,
                           double* output, std::int32_t begin,
                           std::int32_t end) noexcept {
  // All neighbor rows are resolved before this loop.  The scalar callers
  // prove the input/rhs/output and four MG slots are disjoint; the kernel
  // deliberately does not use restrict because a Neumann neighbor row is
  // allowed to alias the current input row.
  for (std::int32_t i = begin; i < end; ++i) {
    const std::size_t index = static_cast<std::size_t>(i);
    double value = row.diagonal[index] * row.input[index];
    value -= row.x_coefficient[index] * row.input[index - 1U];
    value -= row.x_coefficient[index + 1U] * row.input[index + 1U];
    value -= row.y_coefficient_low[index] * row.input_y_low[index];
    value -= row.y_coefficient_high[index] * row.input_y_high[index];
    value -= row.z_coefficient_low[index] * row.input_z_low[index];
    value -= row.z_coefficient_high[index] * row.input_z_high[index];
    if constexpr (Defect) {
      output[index] = rhs[index] - value;
    } else {
      output[index] = value;
    }
  }
}

template <bool StageZero>
double chebyshev_stream_direction(const double* direction, std::size_t index,
                                  double previous_factor,
                                  double scaled) noexcept {
  if constexpr (StageZero) {
    static_cast<void>(direction);
    static_cast<void>(index);
    static_cast<void>(previous_factor);
    return scaled;
  }
  return previous_factor * direction[index] + scaled;
}

template <bool StageZero>
std::uint32_t chebyshev_stream_cell(
    const PointRowView& row, std::int32_t nx, const double* rhs,
    const double* direction, double* residual, double* next, std::size_t index,
    double previous_factor, double residual_factor) noexcept {
  const double value =
      point_row_value(row, nx, static_cast<std::int32_t>(index));
  const double defect = rhs[index] - value;
  const double scaled = residual_factor * defect / row.diagonal[index];
  const double next_direction = chebyshev_stream_direction<StageZero>(
      direction, index, previous_factor, scaled);
  const double next_solution = row.input[index] + next_direction;
  const std::uint32_t invalid_mask =
      static_cast<std::uint32_t>(!std::isfinite(scaled)) |
      static_cast<std::uint32_t>(!std::isfinite(next_direction)) |
      static_cast<std::uint32_t>(!std::isfinite(next_solution));
  residual[index] = next_direction;
  next[index] = next_solution;
  return invalid_mask;
}

template <bool StageZero>
std::uint32_t chebyshev_stream_bulk_kernel(
    const PointRowView& row, const double* rhs, const double* direction,
    double* residual, double* next, std::int32_t begin, std::int32_t end,
    double previous_factor, double residual_factor) noexcept {
  std::uint32_t invalid_mask = 0U;
  for (std::int32_t i = begin; i < end; ++i) {
    const std::size_t index = static_cast<std::size_t>(i);
    double value = row.diagonal[index] * row.input[index];
    value -= row.x_coefficient[index] * row.input[index - 1U];
    value -= row.x_coefficient[index + 1U] * row.input[index + 1U];
    value -= row.y_coefficient_low[index] * row.input_y_low[index];
    value -= row.y_coefficient_high[index] * row.input_y_high[index];
    value -= row.z_coefficient_low[index] * row.input_z_low[index];
    value -= row.z_coefficient_high[index] * row.input_z_high[index];
    const double defect = rhs[index] - value;
    const double scaled = residual_factor * defect / row.diagonal[index];
    const double next_direction = chebyshev_stream_direction<StageZero>(
        direction, index, previous_factor, scaled);
    const double next_solution = row.input[index] + next_direction;
    const std::uint32_t cell_invalid =
        static_cast<std::uint32_t>(!std::isfinite(scaled)) |
        static_cast<std::uint32_t>(!std::isfinite(next_direction)) |
        static_cast<std::uint32_t>(!std::isfinite(next_solution));
    residual[index] = next_direction;
    next[index] = next_solution;
    invalid_mask |= cell_invalid;
  }
  return invalid_mask;
}

template <bool StageZero>
std::uint32_t chebyshev_stream_row(
    const PointRowView& row, std::int32_t nx, const double* rhs,
    const double* direction, double* residual, double* next,
    double previous_factor, double residual_factor) noexcept {
  std::uint32_t invalid_mask = 0U;
  if (nx <= 2) {
    for (std::int32_t i = 0; i < nx; ++i) {
      invalid_mask |= chebyshev_stream_cell<StageZero>(
          row, nx, rhs, direction, residual, next,
          static_cast<std::size_t>(i), previous_factor, residual_factor);
    }
    return invalid_mask;
  }
  invalid_mask |= chebyshev_stream_cell<StageZero>(
      row, nx, rhs, direction, residual, next, 0U, previous_factor,
      residual_factor);
  invalid_mask |= chebyshev_stream_bulk_kernel<StageZero>(
      row, rhs, direction, residual, next, 1, nx - 1, previous_factor,
      residual_factor);
  invalid_mask |= chebyshev_stream_cell<StageZero>(
      row, nx, rhs, direction, residual, next,
      static_cast<std::size_t>(nx - 1), previous_factor, residual_factor);
  return invalid_mask;
}

template <bool StageZero, class Implementation>
std::uint32_t chebyshev_stream_stage(
    Implementation& implementation, const detail::MgLevelStorage& level,
    ConstFieldView current, ConstFieldView rhs, FieldView residual,
    FieldView next, const double* diagonal, const double* x_coefficient,
    const double* y_coefficient, const double* z_coefficient, Int3 cells,
    double previous_factor, double residual_factor) noexcept {
  std::uint32_t invalid_mask = 0U;
  for (std::int32_t k = 0; k < cells.z; ++k) {
    for (std::int32_t j = 0; j < cells.y; ++j) {
      const PointRowView row =
          point_row(current, diagonal, x_coefficient, y_coefficient,
                    z_coefficient, cells, j, k, level.point_boundary_modes,
                    implementation.point_boundary_zero_storage.data());
      const double* const rhs_row =
          rhs.base + static_cast<std::size_t>(k) * rhs.stride_z +
          static_cast<std::size_t>(j) * rhs.stride_y;
      double* const next_row =
          next.base + static_cast<std::size_t>(k) * next.stride_z +
          static_cast<std::size_t>(j) * next.stride_y;
      double* const residual_row =
          residual.base + static_cast<std::size_t>(k) * residual.stride_z +
          static_cast<std::size_t>(j) * residual.stride_y;
      invalid_mask |= chebyshev_stream_row<StageZero>(
          row, cells.x, rhs_row, residual_row, residual_row, next_row,
          previous_factor, residual_factor);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
      const std::uint64_t row_cells = static_cast<std::uint64_t>(cells.x);
      implementation.matrix_work.defect_cell_visits += row_cells;
      implementation.matrix_work.chebyshev_stencil_evaluations += row_cells;
      implementation.matrix_work.chebyshev_updates += row_cells;
#endif
    }
  }
  return invalid_mask;
}

template <class Implementation>
void apply_level_matrix(const Implementation& implementation,
                        std::size_t level_index, ConstFieldView input,
                        FieldView output) noexcept {
  const detail::MgLevelStorage& level = implementation.levels[level_index];
  const double* const base = implementation.hierarchy_storage.data();
  const double* const diagonal = detail::block(base, level.diagonal_offset);
  const double* const x = detail::block(base, level.x_offset);
  const double* const y = detail::block(base, level.y_offset);
  const double* const z = detail::block(base, level.z_offset);
  const Int3 cells = level.view.local_shape;
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  const Int3 xe{cells.x + 1, cells.y, cells.z};
  const Int3 ye{cells.x, cells.y + 1, cells.z};
  const Int3 ze{cells.x, cells.y, cells.z + 1};
#endif
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  ++implementation.matrix_work.full_actions;
  if (implementation.reference_point_actions) {
    const MgBoundarySet boundary = implementation.spec.boundaries;
    for (std::int32_t k = 0; k < cells.z; ++k) {
      for (std::int32_t j = 0; j < cells.y; ++j) {
        for (std::int32_t i = 0; i < cells.x; ++i) {
          const Int3 cell{i, j, k};
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
          ++implementation.matrix_work.full_cell_visits;
#endif
          output.unchecked(cell, 0U) = level_matrix_value_reference(
              level, input, cells, xe, ye, ze, diagonal, x, y, z, boundary,
              cell);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
          ++implementation.matrix_work.residual_writes;
#endif
        }
      }
    }
    return;
  }
#endif
  for (std::int32_t k = 0; k < cells.z; ++k) {
    for (std::int32_t j = 0; j < cells.y; ++j) {
      const PointRowView row =
          point_row(input, diagonal, x, y, z, cells, j, k,
                    level.point_boundary_modes,
                    implementation.point_boundary_zero_storage.data());
      double* const output_row = output.base +
                                  static_cast<std::size_t>(k) * output.stride_z +
                                  static_cast<std::size_t>(j) * output.stride_y;
      if (cells.x <= 2) {
        for (std::int32_t i = 0; i < cells.x; ++i) {
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
          ++implementation.matrix_work.full_cell_visits;
#endif
          output_row[static_cast<std::size_t>(i)] =
              point_row_value(row, cells.x, i);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
          ++implementation.matrix_work.residual_writes;
#endif
        }
      } else {
        output_row[0U] = point_row_value(row, cells.x, 0);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
        ++implementation.matrix_work.full_cell_visits;
        ++implementation.matrix_work.residual_writes;
#endif
        point_row_bulk_kernel<false>(row, nullptr, output_row, 1,
                                      cells.x - 1);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
        implementation.matrix_work.full_cell_visits +=
            static_cast<std::uint64_t>(cells.x - 2);
        implementation.matrix_work.residual_writes +=
            static_cast<std::uint64_t>(cells.x - 2);
#endif
        output_row[static_cast<std::size_t>(cells.x - 1)] =
            point_row_value(row, cells.x, cells.x - 1);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
        ++implementation.matrix_work.full_cell_visits;
        ++implementation.matrix_work.residual_writes;
#endif
      }
    }
  }
}

template <class Implementation>
void apply_level_defect(const Implementation& implementation,
                        std::size_t level_index, ConstFieldView input,
                        ConstFieldView rhs, FieldView output) noexcept {
  const detail::MgLevelStorage& level = implementation.levels[level_index];
  const double* const base = implementation.hierarchy_storage.data();
  const double* const diagonal = detail::block(base, level.diagonal_offset);
  const double* const x = detail::block(base, level.x_offset);
  const double* const y = detail::block(base, level.y_offset);
  const double* const z = detail::block(base, level.z_offset);
  const Int3 cells = level.view.local_shape;
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  const Int3 xe{cells.x + 1, cells.y, cells.z};
  const Int3 ye{cells.x, cells.y + 1, cells.z};
  const Int3 ze{cells.x, cells.y, cells.z + 1};
  const bool chebyshev_stencil =
      level.point_smoother == MgPointSmootherKind::chebyshev_jacobi;
#endif
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  if (!chebyshev_stencil) {
    ++implementation.matrix_work.retained_final_defect_actions;
  }
  if (implementation.reference_point_actions) {
    const MgBoundarySet boundary = implementation.spec.boundaries;
    for (std::int32_t k = 0; k < cells.z; ++k) {
      for (std::int32_t j = 0; j < cells.y; ++j) {
        for (std::int32_t i = 0; i < cells.x; ++i) {
          const Int3 cell{i, j, k};
          const double value = level_matrix_value_reference(
              level, input, cells, xe, ye, ze, diagonal, x, y, z, boundary,
              cell);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
          ++implementation.matrix_work.defect_cell_visits;
          if (chebyshev_stencil) {
            ++implementation.matrix_work.chebyshev_stencil_evaluations;
          }
#endif
          output.unchecked(cell, 0U) = rhs.unchecked(cell, 0U) - value;
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
          ++implementation.matrix_work.defect_writes;
#endif
        }
      }
    }
    return;
  }
#endif
  for (std::int32_t k = 0; k < cells.z; ++k) {
    for (std::int32_t j = 0; j < cells.y; ++j) {
      const PointRowView row =
          point_row(input, diagonal, x, y, z, cells, j, k,
                    level.point_boundary_modes,
                    implementation.point_boundary_zero_storage.data());
      const double* const rhs_row = rhs.base +
                                     static_cast<std::size_t>(k) * rhs.stride_z +
                                     static_cast<std::size_t>(j) * rhs.stride_y;
      double* const output_row = output.base +
                                  static_cast<std::size_t>(k) * output.stride_z +
                                  static_cast<std::size_t>(j) * output.stride_y;
      if (cells.x <= 2) {
        for (std::int32_t i = 0; i < cells.x; ++i) {
          const std::size_t index = static_cast<std::size_t>(i);
          const double value = point_row_value(row, cells.x, i);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
          ++implementation.matrix_work.defect_cell_visits;
          if (chebyshev_stencil) {
            ++implementation.matrix_work.chebyshev_stencil_evaluations;
          }
#endif
          output_row[index] = rhs_row[index] - value;
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
          ++implementation.matrix_work.defect_writes;
#endif
        }
      } else {
        const std::size_t first = 0U;
        output_row[first] = rhs_row[first] -
                            point_row_value(row, cells.x, 0);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
        ++implementation.matrix_work.defect_cell_visits;
        ++implementation.matrix_work.defect_writes;
        if (chebyshev_stencil) {
          ++implementation.matrix_work.chebyshev_stencil_evaluations;
        }
#endif
        point_row_bulk_kernel<true>(row, rhs_row, output_row, 1,
                                     cells.x - 1);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
        implementation.matrix_work.defect_cell_visits +=
            static_cast<std::uint64_t>(cells.x - 2);
        implementation.matrix_work.defect_writes +=
            static_cast<std::uint64_t>(cells.x - 2);
        if (chebyshev_stencil) {
          implementation.matrix_work.chebyshev_stencil_evaluations +=
              static_cast<std::uint64_t>(cells.x - 2);
        }
#endif
        const std::size_t last = static_cast<std::size_t>(cells.x - 1);
        output_row[last] = rhs_row[last] -
                            point_row_value(row, cells.x, cells.x - 1);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
        ++implementation.matrix_work.defect_cell_visits;
        ++implementation.matrix_work.defect_writes;
        if (chebyshev_stencil) {
          ++implementation.matrix_work.chebyshev_stencil_evaluations;
        }
#endif
      }
    }
  }
}

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
// The original defect-publication/update lifecycle is retained only as a
// test oracle.  Production objects do not contain this path.
template <class Implementation>
Status chebyshev_point_smooth_legacy(Implementation& implementation,
                                     std::size_t level_index,
                                     std::uint32_t stages,
                                     bool retain_final_defect,
                                     StageId& stage,
                                     Status& deferred) noexcept {
  FieldView x = implementation.services.workspace->level(
      level_index, MgWorkspaceSlot::solution);
  FieldView rhs = implementation.services.workspace->level(
      level_index, MgWorkspaceSlot::rhs);
  FieldView residual = implementation.services.workspace->level(
      level_index, MgWorkspaceSlot::residual);
  FieldView direction = implementation.services.workspace->level(
      level_index, MgWorkspaceSlot::temporary);
  const detail::MgLevelStorage& level = implementation.levels[level_index];
  const double* const diagonal = detail::block(
      implementation.hierarchy_storage.data(), level.diagonal_offset);
  const Int3 cells = level.view.local_shape;
  constexpr double beta = 2.0;
  const double alpha =
      level.chebyshev_lower_spectrum_fraction * beta;
  const double theta = (beta + alpha) * 0.5;
  const double delta = (beta - alpha) * 0.5;
  const double sigma = theta / delta;
  double previous_rho = 1.0 / sigma;
  bool finite = std::isfinite(alpha) && std::isfinite(theta) &&
                std::isfinite(delta) && delta > 0.0 &&
                std::isfinite(sigma) && sigma > 0.0 &&
                std::isfinite(previous_rho);
  const auto consume_stage = [&](StageId& ordinal) noexcept {
    if (stage == std::numeric_limits<StageId>::max()) {
      return false;
    }
    ordinal = stage;
    ++stage;
    return true;
  };
  const auto update_cells = [&](double previous_factor,
                                double residual_factor) noexcept {
    for (std::int32_t k = 0; k < cells.z; ++k) {
      for (std::int32_t j = 0; j < cells.y; ++j) {
        double* const x_row = x.base +
                              static_cast<std::size_t>(k) * x.stride_z +
                              static_cast<std::size_t>(j) * x.stride_y;
        double* const direction_row =
            direction.base + static_cast<std::size_t>(k) * direction.stride_z +
            static_cast<std::size_t>(j) * direction.stride_y;
        const double* const residual_row =
            residual.base + static_cast<std::size_t>(k) * residual.stride_z +
            static_cast<std::size_t>(j) * residual.stride_y;
        const double* const diagonal_row =
            diagonal +
            (static_cast<std::size_t>(k) * static_cast<std::size_t>(cells.y) +
             static_cast<std::size_t>(j)) * static_cast<std::size_t>(cells.x);
        for (std::int32_t i = 0; i < cells.x; ++i) {
          const double scaled = residual_factor *
                                residual_row[static_cast<std::size_t>(i)] /
                                diagonal_row[static_cast<std::size_t>(i)];
          const double next_direction =
              previous_factor * direction_row[static_cast<std::size_t>(i)] +
              scaled;
          const double next_solution = x_row[static_cast<std::size_t>(i)] +
                                       next_direction;
          finite = finite && std::isfinite(scaled) &&
                   std::isfinite(next_direction) &&
                   std::isfinite(next_solution);
          direction_row[static_cast<std::size_t>(i)] = next_direction;
          x_row[static_cast<std::size_t>(i)] = next_solution;
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
          ++implementation.matrix_work.chebyshev_updates;
#endif
        }
      }
    }
  };

  if (stages == 0U) {
    return {StatusCode::invalid_plan, kMgApply};
  }

  for (std::uint32_t polynomial_stage = 0U;
       polynomial_stage < stages; ++polynomial_stage) {
    StageId ordinal = 0U;
    if (!consume_stage(ordinal)) {
      return {StatusCode::invalid_plan, kMgApply};
    }
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
    ++implementation.matrix_work.chebyshev_stages;
    ++implementation.matrix_work.chebyshev_exchange_actions;
#endif
    Status status = exchange_solution(implementation, level_index, x, ordinal);
    if (!status) {
      return status;
    }
    apply_level_defect(implementation, level_index, as_const(x),
                       as_const(rhs), residual);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
    ++implementation.matrix_work.chebyshev_defect_actions;
#endif
    if (polynomial_stage == 0U) {
      update_cells(0.0, 1.0 / theta);
    } else {
      const double rho = 1.0 / (2.0 * sigma - previous_rho);
      const double previous_factor = rho * previous_rho;
      const double residual_factor = 2.0 * rho / delta;
      finite = finite && std::isfinite(rho) && std::isfinite(previous_factor) &&
               std::isfinite(residual_factor);
      update_cells(previous_factor, residual_factor);
      previous_rho = rho;
    }
  }
  Status status{};
  if (retain_final_defect) {
    StageId ordinal = 0U;
    if (!consume_stage(ordinal)) {
      return {StatusCode::invalid_plan, kMgApply};
    }
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
    ++implementation.matrix_work.chebyshev_exchange_actions;
    ++implementation.matrix_work.chebyshev_retained_final_defect_actions;
#endif
    status = exchange_solution(implementation, level_index, x, ordinal);
    if (status) {
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
      ++implementation.matrix_work.retained_final_defect_actions;
#endif
      apply_level_defect(implementation, level_index, as_const(x),
                         as_const(rhs), residual);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
      ++implementation.matrix_work.chebyshev_defect_actions;
#endif
    }
  }
  if (status) status = implementation.services.workspace->revise_level(
      level_index, MgWorkspaceSlot::solution);
  if (status) status = implementation.services.workspace->revise_level(
      level_index, MgWorkspaceSlot::temporary);
  if (status) status = implementation.services.workspace->revise_level(
      level_index, MgWorkspaceSlot::residual);
  if (!finite && status && deferred) {
    deferred = {StatusCode::numerical_failure, kMgApply};
  }
  return status;
}

#endif

template <class Implementation>
Status chebyshev_point_smooth_streamed(Implementation& implementation,
                                       std::size_t level_index,
                                       std::uint32_t stages,
                                       bool retain_final_defect,
                                       StageId& stage,
                                       Status& deferred) noexcept {
  FieldView solution = implementation.services.workspace->level(
      level_index, MgWorkspaceSlot::solution);
  FieldView temporary = implementation.services.workspace->level(
      level_index, MgWorkspaceSlot::temporary);
  FieldView rhs = implementation.services.workspace->level(
      level_index, MgWorkspaceSlot::rhs);
  FieldView residual = implementation.services.workspace->level(
      level_index, MgWorkspaceSlot::residual);
  const detail::MgLevelStorage& level = implementation.levels[level_index];
  const double* const base = implementation.hierarchy_storage.data();
  const double* const diagonal = detail::block(base, level.diagonal_offset);
  const double* const x_coefficient = detail::block(base, level.x_offset);
  const double* const y_coefficient = detail::block(base, level.y_offset);
  const double* const z_coefficient = detail::block(base, level.z_offset);
  const Int3 cells = level.view.local_shape;
  constexpr double beta = 2.0;
  const double alpha =
      level.chebyshev_lower_spectrum_fraction * beta;
  const double theta = (beta + alpha) * 0.5;
  const double delta = (beta - alpha) * 0.5;
  const double sigma = theta / delta;
  double previous_rho = 1.0 / sigma;
  // This integer mask is status-only.  It does not guard, reorder or alter
  // any FP operation in the streamed cell recurrence.
  std::uint32_t invalid_mask =
      (std::isfinite(alpha) && std::isfinite(theta) &&
       std::isfinite(delta) && delta > 0.0 && std::isfinite(sigma) &&
       sigma > 0.0 && std::isfinite(previous_rho))
          ? 0U
          : 1U;
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  invalid_mask |=
      static_cast<std::uint32_t>(implementation.force_chebyshev_invalid);
#endif
  const auto consume_stage = [&](StageId& ordinal) noexcept {
    if (stage == std::numeric_limits<StageId>::max()) {
      return false;
    }
    ordinal = stage;
    ++stage;
    return true;
  };

  if (stages == 0U) {
    return {StatusCode::invalid_plan, kMgApply};
  }

  MgWorkspaceSlot current_slot = MgWorkspaceSlot::solution;
  FieldView current = solution;
  for (std::uint32_t polynomial_stage = 0U;
       polynomial_stage < stages; ++polynomial_stage) {
    StageId ordinal = 0U;
    if (!consume_stage(ordinal)) {
      return {StatusCode::invalid_plan, kMgApply};
    }
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
    ++implementation.matrix_work.chebyshev_stages;
    ++implementation.matrix_work.chebyshev_exchange_actions;
#endif
    Status status = exchange_level_slot(implementation, level_index,
                                        current_slot, current, ordinal);
    if (!status) {
      return status;
    }

    const MgWorkspaceSlot next_slot =
        current_slot == MgWorkspaceSlot::solution
            ? MgWorkspaceSlot::temporary
            : MgWorkspaceSlot::solution;
    FieldView next = implementation.services.workspace->level(level_index,
                                                               next_slot);
    const double rho = polynomial_stage == 0U
                           ? 0.0
                           : 1.0 / (2.0 * sigma - previous_rho);
    const double previous_factor =
        polynomial_stage == 0U ? 0.0 : rho * previous_rho;
    const double residual_factor =
        polynomial_stage == 0U ? 1.0 / theta : 2.0 * rho / delta;
    if (polynomial_stage != 0U) {
      invalid_mask |= static_cast<std::uint32_t>(!std::isfinite(rho));
      invalid_mask |=
          static_cast<std::uint32_t>(!std::isfinite(previous_factor));
      invalid_mask |=
          static_cast<std::uint32_t>(!std::isfinite(residual_factor));
      previous_rho = rho;
    }

    if (polynomial_stage == 0U) {
      invalid_mask |= chebyshev_stream_stage<true>(
          implementation, level, as_const(current), as_const(rhs), residual,
          next, diagonal, x_coefficient, y_coefficient, z_coefficient, cells,
          previous_factor, residual_factor);
    } else {
      invalid_mask |= chebyshev_stream_stage<false>(
          implementation, level, as_const(current), as_const(rhs), residual,
          next, diagonal, x_coefficient, y_coefficient, z_coefficient, cells,
          previous_factor, residual_factor);
    }
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
    // The old route published rhs-A*x as a complete residual field before
    // every polynomial update.  The streamed route consumes that value in
    // the same cell traversal and publishes only the recurrence direction.
    implementation.matrix_work.chebyshev_defect_actions++;
    implementation.matrix_work.chebyshev_elided_intermediate_residual_publications +=
        static_cast<std::uint64_t>(cells.x) *
        static_cast<std::uint64_t>(cells.y) *
        static_cast<std::uint64_t>(cells.z);
#endif
    current_slot = next_slot;
    current = next;
  }

  // The odd-degree result lives in temporary.  Only the interior is copied;
  // the authoritative solution halo is rebuilt by the retained exchange or
  // by the next smoother stage.
  if (current_slot == MgWorkspaceSlot::temporary) {
    for (std::int32_t k = 0; k < cells.z; ++k) {
      for (std::int32_t j = 0; j < cells.y; ++j) {
        const double* const temporary_row =
            temporary.base + static_cast<std::size_t>(k) * temporary.stride_z +
            static_cast<std::size_t>(j) * temporary.stride_y;
        double* const solution_row =
            solution.base + static_cast<std::size_t>(k) * solution.stride_z +
            static_cast<std::size_t>(j) * solution.stride_y;
        for (std::int32_t i = 0; i < cells.x; ++i) {
          solution_row[static_cast<std::size_t>(i)] =
              temporary_row[static_cast<std::size_t>(i)];
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
          ++implementation.matrix_work.chebyshev_copyback_cells;
#endif
        }
      }
    }
  }

  Status status{};
  if (retain_final_defect) {
    StageId ordinal = 0U;
    if (!consume_stage(ordinal)) {
      return {StatusCode::invalid_plan, kMgApply};
    }
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
    ++implementation.matrix_work.chebyshev_exchange_actions;
    ++implementation.matrix_work.chebyshev_retained_final_defect_actions;
#endif
    status = exchange_level_slot(implementation, level_index,
                                 MgWorkspaceSlot::solution, solution, ordinal);
    if (status) {
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
      ++implementation.matrix_work.retained_final_defect_actions;
#endif
      apply_level_defect(implementation, level_index, as_const(solution),
                         as_const(rhs), residual);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
      ++implementation.matrix_work.chebyshev_defect_actions;
#endif
    }
  }
  if (status) status = implementation.services.workspace->revise_level(
      level_index, MgWorkspaceSlot::solution);
  if (status) status = implementation.services.workspace->revise_level(
      level_index, MgWorkspaceSlot::temporary);
  if (status) status = implementation.services.workspace->revise_level(
      level_index, MgWorkspaceSlot::residual);
  if (invalid_mask != 0U && status && deferred) {
    deferred = {StatusCode::numerical_failure, kMgApply};
  }
  return status;
}

template <class Implementation>
Status chebyshev_point_smooth(Implementation& implementation,
                              std::size_t level_index, std::uint32_t stages,
                              bool retain_final_defect,
                              StageId& stage,
                              Status& deferred) noexcept {
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  if (implementation.reference_point_actions ||
      implementation.reference_chebyshev_lifecycle) {
    return chebyshev_point_smooth_legacy(implementation, level_index, stages,
                                         retain_final_defect, stage,
                                         deferred);
  }
#endif
  return chebyshev_point_smooth_streamed(implementation, level_index, stages,
                                         retain_final_defect, stage,
                                         deferred);
}

template <class Implementation>
bool fused_point_update_allowed(const Implementation& implementation,
                                std::size_t level_index) noexcept {
  const detail::MgLevelStorage& level = implementation.levels[level_index];
  const Int3 global = level.view.global_shape;
  const MgBoundarySet boundary = implementation.spec.boundaries;
  const bool x_periodic = boundary.x_min == MgBoundaryKind::periodic ||
                          boundary.x_max == MgBoundaryKind::periodic;
  const bool y_periodic = boundary.y_min == MgBoundaryKind::periodic ||
                          boundary.y_max == MgBoundaryKind::periodic;
  const bool z_periodic = boundary.z_min == MgBoundaryKind::periodic ||
                          boundary.z_max == MgBoundaryKind::periodic;
  return (!x_periodic || (global.x & 1) == 0) &&
         (!y_periodic || (global.y & 1) == 0) &&
         (!z_periodic || (global.z & 1) == 0);
}

template <class Implementation>
bool fused_point_actions_enabled(const Implementation& implementation,
                                 std::size_t level_index) noexcept {
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  if (implementation.reference_point_actions) return false;
#endif
  return fused_point_update_allowed(implementation, level_index);
}

template <class Implementation>
bool point_retained_defect_enabled(
    const Implementation& implementation) noexcept {
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  return !implementation.reference_point_actions;
#else
  static_cast<void>(implementation);
  return true;
#endif
}

template <class Implementation>
void fused_point_color_update(Implementation& implementation,
                              std::size_t level_index, FieldView x,
                              FieldView rhs, const double* diagonal,
                              Int3 cells, int color, bool reverse,
                              double omega) noexcept {
  const detail::MgLevelStorage& level = implementation.levels[level_index];
  const double* const base = implementation.hierarchy_storage.data();
  const double* const x_coefficient = detail::block(base, level.x_offset);
  const double* const y_coefficient = detail::block(base, level.y_offset);
  const double* const z_coefficient = detail::block(base, level.z_offset);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  const Int3 xe{cells.x + 1, cells.y, cells.z};
  const Int3 ye{cells.x, cells.y + 1, cells.z};
  const Int3 ze{cells.x, cells.y, cells.z + 1};
  const MgBoundarySet boundary = implementation.spec.boundaries;
#endif
  const ConstFieldView input = as_const(x);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  ++implementation.matrix_work.fused_color_actions;
#endif
  const auto update_row = [&](std::int32_t k, std::int32_t j,
                              bool reverse_i) noexcept {
    const PointRowView row =
        point_row(input, diagonal, x_coefficient, y_coefficient,
                  z_coefficient, cells, j, k, level.point_boundary_modes,
                  implementation.point_boundary_zero_storage.data());
    double* const x_row = x.base + static_cast<std::size_t>(k) * x.stride_z +
                          static_cast<std::size_t>(j) * x.stride_y;
    const double* const rhs_row =
        rhs.base + static_cast<std::size_t>(k) * rhs.stride_z +
        static_cast<std::size_t>(j) * rhs.stride_y;
    const auto update = [&](std::int32_t i) noexcept {
      const std::size_t index = static_cast<std::size_t>(i);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
      ++implementation.matrix_work.fused_cell_visits;
      const double value =
          implementation.reference_point_actions
              ? level_matrix_value_reference(
                    level, input, cells, xe, ye, ze, diagonal,
                    x_coefficient, y_coefficient, z_coefficient, boundary,
                    {i, j, k})
              : point_row_value(row, cells.x, i);
#else
      const double value = point_row_value(row, cells.x, i);
#endif
      x_row[index] += omega * (rhs_row[index] - value) / row.diagonal[index];
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
      ++implementation.matrix_work.fused_updates;
#endif
    };
    if (reverse_i) {
      for (std::int32_t i = cells.x; i-- > 0;) {
        if (((i + j + k) & 1) == color) update(i);
      }
    } else {
      for (std::int32_t i = 0; i < cells.x; ++i) {
        if (((i + j + k) & 1) == color) update(i);
      }
    }
  };
  if (reverse) {
    for (std::int32_t k = cells.z; k-- > 0;) {
      for (std::int32_t j = cells.y; j-- > 0;) {
        update_row(k, j, true);
      }
    }
  } else {
    for (std::int32_t k = 0; k < cells.z; ++k) {
      for (std::int32_t j = 0; j < cells.y; ++j) {
        update_row(k, j, false);
      }
    }
  }
}

template <class Implementation>
Status point_smooth(Implementation& implementation, std::size_t level_index,
                    std::uint32_t sweeps, bool reverse,
                    bool retain_final_matrix_action,
                    StageId& stage,
                    Status& deferred) noexcept {
  FieldView x = implementation.services.workspace->level(
      level_index, MgWorkspaceSlot::solution);
  FieldView rhs = implementation.services.workspace->level(
      level_index, MgWorkspaceSlot::rhs);
  FieldView residual = implementation.services.workspace->level(
      level_index, MgWorkspaceSlot::residual);
  const detail::MgLevelStorage& level = implementation.levels[level_index];
  const double* const diagonal = detail::block(
      implementation.hierarchy_storage.data(), level.diagonal_offset);
  const Int3 cells = level.view.local_shape;
  if (level.point_smoother == MgPointSmootherKind::chebyshev_jacobi) {
    return chebyshev_point_smooth(implementation, level_index, sweeps,
                                  retain_final_matrix_action, stage,
                                  deferred);
  }
  constexpr double omega = 0.72;
  const bool fused = fused_point_actions_enabled(implementation, level_index);
  const bool direct_defect = retain_final_matrix_action &&
                             point_retained_defect_enabled(implementation);
  Status status = exchange_solution(implementation, level_index, x, stage++);
  if (!status) return status;
  if (!fused || sweeps == 0U) {
    if (direct_defect && sweeps == 0U) {
      apply_level_defect(implementation, level_index, as_const(x),
                         as_const(rhs), residual);
    } else {
      apply_level_matrix(implementation, level_index, as_const(x), residual);
    }
  }
  for (std::uint32_t sweep = 0U; sweep < sweeps; ++sweep) {
    const int first = reverse ? 1 : 0;
    for (int pass = 0; pass < 2; ++pass) {
      const int color = (first + pass) & 1;
      if (!fused) {
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
        ++implementation.matrix_work.separated_color_actions;
#endif
        const auto update_row = [&](std::int32_t k, std::int32_t j,
                                    bool reverse_i) noexcept {
          double* const x_row =
              x.base + static_cast<std::size_t>(k) * x.stride_z +
              static_cast<std::size_t>(j) * x.stride_y;
          const double* const rhs_row =
              rhs.base + static_cast<std::size_t>(k) * rhs.stride_z +
              static_cast<std::size_t>(j) * rhs.stride_y;
          const double* const residual_row =
              residual.base + static_cast<std::size_t>(k) * residual.stride_z +
              static_cast<std::size_t>(j) * residual.stride_y;
          const double* const diagonal_row =
              diagonal +
              (static_cast<std::size_t>(k) *
                   static_cast<std::size_t>(cells.y) +
               static_cast<std::size_t>(j)) *
                  static_cast<std::size_t>(cells.x);
          const auto update = [&](std::int32_t i) noexcept {
            const std::size_t index = static_cast<std::size_t>(i);
            x_row[index] +=
                omega * (rhs_row[index] - residual_row[index]) /
                diagonal_row[index];
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
            ++implementation.matrix_work.separated_color_updates;
#endif
          };
          if (reverse_i) {
            for (std::int32_t i = cells.x; i-- > 0;) {
              if (((i + j + k) & 1) == color) update(i);
            }
          } else {
            for (std::int32_t i = 0; i < cells.x; ++i) {
              if (((i + j + k) & 1) == color) update(i);
            }
          }
        };
        if (reverse) {
          for (std::int32_t k = cells.z; k-- > 0;) {
            for (std::int32_t j = cells.y; j-- > 0;) {
              update_row(k, j, true);
            }
          }
        } else {
          for (std::int32_t k = 0; k < cells.z; ++k) {
            for (std::int32_t j = 0; j < cells.y; ++j) {
              update_row(k, j, false);
            }
          }
        }
      } else {
        fused_point_color_update(implementation, level_index, x, rhs,
                                 diagonal, cells, color, reverse, omega);
      }
      const bool final_update = sweep + 1U == sweeps && pass == 1;
      if (!final_update || retain_final_matrix_action) {
        status = exchange_solution(implementation, level_index, x, stage++);
        if (!status) return status;
        if (!fused || (final_update && retain_final_matrix_action)) {
          if (direct_defect && final_update) {
            apply_level_defect(implementation, level_index, as_const(x),
                               as_const(rhs), residual);
          } else {
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
            if (final_update && retain_final_matrix_action) {
              ++implementation.matrix_work.retained_final_full_actions;
            }
#endif
            apply_level_matrix(implementation, level_index, as_const(x),
                               residual);
          }
        }
      }
    }
  }
  if (!retain_final_matrix_action) {
    status = implementation.services.workspace->revise_level(
        level_index, MgWorkspaceSlot::solution);
    if (!status) return status;
  }
  status = implementation.services.workspace->revise_level(
      level_index, MgWorkspaceSlot::residual);
  return status;
}

template void apply_level_matrix(const NativeCartesianMgPlan::Impl& implementation,
                        std::size_t level_index, ConstFieldView input,
                        FieldView output) noexcept;
template bool point_retained_defect_enabled(
    const NativeCartesianMgPlan::Impl& implementation) noexcept;
template Status point_smooth(NativeCartesianMgPlan::Impl& implementation, std::size_t level_index,
                    std::uint32_t sweeps, bool reverse,
                    bool retain_final_matrix_action,
                    StageId& stage,
                    Status& deferred) noexcept;

}  // namespace hundun::mg
