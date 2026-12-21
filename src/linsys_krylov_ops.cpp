// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "linsys_krylov_detail.hpp"

namespace hundun::krylov {

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
std::size_t g_forced_single_reduction_breakdown_count = 0U;
#endif

Status local_multidot(const ConstFieldView* basis, std::size_t count,
                      ConstFieldView right, double* dots) noexcept {
  if (basis == nullptr || dots == nullptr || count == 0U ||
      count > kMaximumFgmresBasisUpdateCount)
    return {StatusCode::invalid_plan, kLinearSolveWorkspace};
  // Preserve each dot's z/y/x compensated addition order. Only loop tiling
  // changes: share the right-hand x strip across basis vectors in L1 cache.
  constexpr std::int32_t width = 256;
  std::array<double, width> right_strip{};
  std::array<double, kMaximumFgmresBasisUpdateCount + 1U> sums{}, corrections{};
  for (std::int32_t z = 0; z < right.interior.z; ++z)
    for (std::int32_t y = 0; y < right.interior.y; ++y)
      for (std::int32_t first = 0; first < right.interior.x; first += width) {
        const auto length = std::min(width, right.interior.x - first);
        for (std::int32_t x = 0; x < length; ++x)
          right_strip[x] = right.unchecked({first + x, y, z}, 0U);
        for (std::size_t i = 0U; i <= count; ++i) {
          double sum = sums[i], correction = corrections[i];
          const auto left = i == count ? right : basis[i];
          for (std::int32_t x = 0; x < length; ++x) {
            const double product = left.unchecked({first + x, y, z}, 0U) * right_strip[x];
            if (!std::isfinite(product))
              return {StatusCode::numerical_failure, kLinearSolveNonFinite};
            const double next = sum + product;
            correction += std::abs(sum) >= std::abs(product)
                ? (sum - next) + product : (product - next) + sum;
            sum = next;
          }
          sums[i] = sum;
          corrections[i] = correction;
        }
      }
  for (std::size_t i = 0U; i <= count; ++i) {
    dots[i] = sums[i] + corrections[i];
    if (!std::isfinite(dots[i]))
      return {StatusCode::numerical_failure, kLinearSolveNonFinite};
  }
  return {};
}

void fill_field(FieldView field, double value) noexcept {
  for (std::int32_t z = 0; z < field.interior.z; ++z) {
    for (std::int32_t y = 0; y < field.interior.y; ++y) {
      for (std::int32_t x = 0; x < field.interior.x; ++x) {
        field.unchecked({x, y, z}, 0U) = value;
      }
    }
  }
}

Status reset_to_zero_initial_guess(ConstFieldView rhs, FieldView solution,
                                   FieldView residual) noexcept {
  for (std::int32_t z = 0; z < rhs.interior.z; ++z) {
    for (std::int32_t y = 0; y < rhs.interior.y; ++y) {
      for (std::int32_t x = 0; x < rhs.interior.x; ++x) {
        const double value = rhs.unchecked({x, y, z}, 0U);
        solution.unchecked({x, y, z}, 0U) = 0.0;
        residual.unchecked({x, y, z}, 0U) = value;
      }
    }
  }
  return {};
}

Status axpby(FieldView destination, double left_scale,
             ConstFieldView left, double right_scale,
             ConstFieldView right) noexcept {
  for (std::int32_t z = 0; z < destination.interior.z; ++z) {
    for (std::int32_t y = 0; y < destination.interior.y; ++y) {
      for (std::int32_t x = 0; x < destination.interior.x; ++x) {
        const double value =
            left_scale * left.unchecked({x, y, z}, 0U) +
            right_scale * right.unchecked({x, y, z}, 0U);
        if (!std::isfinite(value)) {
          return {StatusCode::numerical_failure, kLinearSolveNonFinite};
        }
        destination.unchecked({x, y, z}, 0U) = value;
      }
    }
  }
  return {};
}

Status add_scaled(FieldView destination, double scale,
                  ConstFieldView source) noexcept {
  for (std::int32_t z = 0; z < destination.interior.z; ++z) {
    for (std::int32_t y = 0; y < destination.interior.y; ++y) {
      for (std::int32_t x = 0; x < destination.interior.x; ++x) {
        const double value = destination.unchecked({x, y, z}, 0U) +
                             scale * source.unchecked({x, y, z}, 0U);
        if (!std::isfinite(value)) {
          return {StatusCode::numerical_failure, kLinearSolveNonFinite};
        }
        destination.unchecked({x, y, z}, 0U) = value;
      }
    }
  }
  return {};
}

Status add_scaled_basis(FieldView destination, const ConstFieldView* sources,
                        const double* scales, std::size_t count) noexcept {
  if (sources == nullptr || scales == nullptr || count == 0U ||
      count > kMaximumFgmresBasisUpdateCount) {
    return {StatusCode::invalid_plan, kLinearSolveWorkspace};
  }

  std::array<double, kFgmresBasisUpdateStripCells> strip;
  for (std::int32_t z = 0; z < destination.interior.z; ++z) {
    for (std::int32_t y = 0; y < destination.interior.y; ++y) {
      for (std::int32_t x_begin = 0; x_begin < destination.interior.x;
           x_begin += static_cast<std::int32_t>(
               kFgmresBasisUpdateStripCells)) {
        const std::size_t width = std::min(
            kFgmresBasisUpdateStripCells,
            static_cast<std::size_t>(destination.interior.x - x_begin));
        double* const destination_row =
            destination.base + static_cast<std::size_t>(z) *
                                   destination.stride_z +
            static_cast<std::size_t>(y) * destination.stride_y +
            static_cast<std::size_t>(x_begin);
        std::copy_n(destination_row, width, strip.data());

        for (std::size_t row = 0U; row < count; ++row) {
          const double* const source_row =
              sources[row].base + static_cast<std::size_t>(z) *
                                      sources[row].stride_z +
              static_cast<std::size_t>(y) * sources[row].stride_y +
              static_cast<std::size_t>(x_begin);
          const double scale = scales[row];
          std::uint32_t finite = 1U;
#if defined(__clang__)
#pragma clang loop vectorize(enable)
#endif
          for (std::size_t lane = 0U; lane < width; ++lane) {
            const double value =
                strip[lane] + scale * source_row[lane];
            strip[lane] = value;
            finite &= static_cast<std::uint32_t>(std::isfinite(value));
          }
          if (finite == 0U) {
            // This private strip is intentionally not published.  Earlier
            // completed strips may differ from the cell-major failure path,
            // but the caller reaches finish_failure before publishing a
            // solution.
            return {StatusCode::numerical_failure, kLinearSolveNonFinite};
          }
        }
        std::copy_n(strip.data(), width, destination_row);
      }
    }
  }
  return {};
}

Status single_reduction_fgmres_norm(const double* projections,
                                    std::size_t count, double bar_norm,
                                    double& t, double& next_norm) noexcept {
  if (projections == nullptr || count == 0U ||
      count > kMaximumFgmresBasisUpdateCount || !std::isfinite(bar_norm)) {
    t = std::numeric_limits<double>::quiet_NaN();
    next_norm = std::numeric_limits<double>::quiet_NaN();
    return {StatusCode::numerical_failure, kLinearSolveNonFinite};
  }
  t = bar_norm;
  for (std::size_t row = 0U; row < count; ++row) {
    const double projection = projections[row];
    if (!std::isfinite(projection)) {
      t = std::numeric_limits<double>::quiet_NaN();
      next_norm = std::numeric_limits<double>::quiet_NaN();
      return {StatusCode::numerical_failure, kLinearSolveNonFinite};
    }
    const double square = projection * projection;
    if (!std::isfinite(square)) {
      t = std::numeric_limits<double>::quiet_NaN();
      next_norm = std::numeric_limits<double>::quiet_NaN();
      return {StatusCode::numerical_failure, kLinearSolveNonFinite};
    }
    t = t - square;
    if (!std::isfinite(t)) {
      t = std::numeric_limits<double>::quiet_NaN();
      next_norm = std::numeric_limits<double>::quiet_NaN();
      return {StatusCode::numerical_failure, kLinearSolveNonFinite};
    }
  }
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  if (g_forced_single_reduction_breakdown_count == count) {
    t = -1.0;
  }
#endif
  if (t < 0.0) {
    next_norm = 0.0;
    return {StatusCode::numerical_failure, kLinearSolveBreakdown};
  }
  next_norm = std::sqrt(t);
  return std::isfinite(next_norm)
             ? Status{}
             : Status{StatusCode::numerical_failure,
                      kLinearSolveNonFinite};
}

Status scale_copy(FieldView destination, ConstFieldView source,
                  double scale) noexcept {
  for (std::int32_t z = 0; z < destination.interior.z; ++z) {
    for (std::int32_t y = 0; y < destination.interior.y; ++y) {
      for (std::int32_t x = 0; x < destination.interior.x; ++x) {
        const double value = scale * source.unchecked({x, y, z}, 0U);
        if (!std::isfinite(value)) {
          return {StatusCode::numerical_failure, kLinearSolveNonFinite};
        }
        destination.unchecked({x, y, z}, 0U) = value;
      }
    }
  }
  return {};
}

Status merge_status(Status primary, Status secondary) noexcept {
  return primary ? secondary : primary;
}

Status global_dot(ReductionEngine& reductions, ConstFieldView left,
                  ConstFieldView right, Status pending,
                  double& result) noexcept {
  double local = 0.0;
  const Status arithmetic = local_dot(left, right, local);
  pending = merge_status(pending, arithmetic);
  double global = 0.0;
  const Status reduced = reductions.checked_sum(
      {&local, 1U}, {&global, 1U}, pending);
  if (!reduced) {
    return reduced;
  }
  if (!std::isfinite(global)) {
    return {StatusCode::numerical_failure, kLinearSolveNonFinite};
  }
  result = global;
  return {};
}

Status global_norm(ReductionEngine& reductions, ConstFieldView field,
                   Status pending, double& norm, bool maximum_norm) noexcept {
  double local_scale = 0.0;
  Status arithmetic{};
  for (std::int32_t z = 0; z < field.interior.z; ++z) {
    for (std::int32_t y = 0; y < field.interior.y; ++y) {
      for (std::int32_t x = 0; x < field.interior.x; ++x) {
        const double value = field.unchecked({x, y, z}, 0U);
        if (!std::isfinite(value)) {
          arithmetic = {StatusCode::numerical_failure,
                        kLinearSolveNonFinite};
        } else {
          local_scale = std::max(local_scale, std::abs(value));
        }
      }
    }
  }
  pending = merge_status(pending, arithmetic);
  double global_scale = 0.0;
  Status status = reductions.checked_max(
      {&local_scale, 1U}, {&global_scale, 1U}, pending);
  if (!status) {
    return status;
  }
  if (maximum_norm || global_scale == 0.0) {
    norm = global_scale;
    return {};
  }
  double local_scaled_squares = 0.0;
  double correction = 0.0;
  for (std::int32_t z = 0; z < field.interior.z; ++z) {
    for (std::int32_t y = 0; y < field.interior.y; ++y) {
      for (std::int32_t x = 0; x < field.interior.x; ++x) {
        const double scaled = field.unchecked({x, y, z}, 0U) / global_scale;
        const double square = scaled * scaled;
        const double next = local_scaled_squares + square;
        if (std::abs(local_scaled_squares) >= std::abs(square)) {
          correction += (local_scaled_squares - next) + square;
        } else {
          correction += (square - next) + local_scaled_squares;
        }
        local_scaled_squares = next;
      }
    }
  }
  local_scaled_squares += correction;
  double global_scaled_squares = 0.0;
  status = reductions.checked_sum(
      {&local_scaled_squares, 1U}, {&global_scaled_squares, 1U});
  if (!status) {
    return status;
  }
  if (global_scaled_squares < 0.0 ||
      !std::isfinite(global_scaled_squares)) {
    return {StatusCode::numerical_failure, kLinearSolveNonFinite};
  }
  norm = global_scale * std::sqrt(global_scaled_squares);
  return std::isfinite(norm)
             ? Status{}
             : Status{StatusCode::numerical_failure,
                      kLinearSolveNonFinite};
}

Status stable_norm_from_global_scale(ConstFieldView field, double global_scale,
                                     double& norm) noexcept {
  if (global_scale == 0.0) {
    norm = 0.0;
    return {};
  }
  double local_scaled_squares = 0.0;
  double correction = 0.0;
  for (std::int32_t z = 0; z < field.interior.z; ++z) {
    for (std::int32_t y = 0; y < field.interior.y; ++y) {
      for (std::int32_t x = 0; x < field.interior.x; ++x) {
        const double scaled = field.unchecked({x, y, z}, 0U) / global_scale;
        const double square = scaled * scaled;
        const double next = local_scaled_squares + square;
        if (std::abs(local_scaled_squares) >= std::abs(square)) {
          correction += (local_scaled_squares - next) + square;
        } else {
          correction += (square - next) + local_scaled_squares;
        }
        local_scaled_squares = next;
      }
    }
  }
  local_scaled_squares += correction;
  norm = global_scale * std::sqrt(local_scaled_squares);
  return std::isfinite(norm)
             ? Status{}
             : Status{StatusCode::numerical_failure,
                      kLinearSolveNonFinite};
}

Status global_norm_from_local_scale(ReductionEngine& reductions,
                                    ConstFieldView field, double local_scale,
                                    Status pending, double& norm) noexcept {
  double global_scale = 0.0;
  const Status status = reductions.checked_max(
      {&local_scale, 1U}, {&global_scale, 1U}, pending);
  if (!status) {
    return status;
  }
  if (global_scale == 0.0) {
    norm = 0.0;
    return {};
  }
  double local_scaled_squares = 0.0;
  double correction = 0.0;
  for (std::int32_t z = 0; z < field.interior.z; ++z) {
    for (std::int32_t y = 0; y < field.interior.y; ++y) {
      for (std::int32_t x = 0; x < field.interior.x; ++x) {
        const double scaled = field.unchecked({x, y, z}, 0U) / global_scale;
        const double square = scaled * scaled;
        const double next = local_scaled_squares + square;
        if (std::abs(local_scaled_squares) >= std::abs(square)) {
          correction += (local_scaled_squares - next) + square;
        } else {
          correction += (square - next) + local_scaled_squares;
        }
        local_scaled_squares = next;
      }
    }
  }
  local_scaled_squares += correction;
  double global_scaled_squares = 0.0;
  const Status reduced = reductions.checked_sum(
      {&local_scaled_squares, 1U}, {&global_scaled_squares, 1U});
  if (!reduced) {
    return reduced;
  }
  if (global_scaled_squares < 0.0 ||
      !std::isfinite(global_scaled_squares)) {
    return {StatusCode::numerical_failure, kLinearSolveNonFinite};
  }
  norm = global_scale * std::sqrt(global_scaled_squares);
  return std::isfinite(norm)
             ? Status{}
             : Status{StatusCode::numerical_failure,
                      kLinearSolveNonFinite};
}

}  // namespace hundun::krylov

namespace hundun {

using namespace krylov;

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
namespace detail {

Status krylov_multidot_for_test(const ConstFieldView* basis, std::size_t count,
                                ConstFieldView right, double* dots) noexcept {
  return local_multidot(basis, count, right, dots);
}

Status fused_krylov_basis_update_for_test(
    FieldView destination, const ConstFieldView* sources,
    const double* scales, std::size_t count) noexcept {
  return add_scaled_basis(destination, sources, scales, count);
}

bool krylov_basis_update_inputs_disjoint_for_test(
    FieldView destination, const ConstFieldView* sources,
    std::size_t count) noexcept {
  if (destination.base == nullptr || sources == nullptr || count == 0U ||
      count > kMaximumFgmresBasisUpdateCount) {
    return false;
  }
  for (std::size_t row = 0U; row < count; ++row) {
    if (sources[row].base == nullptr ||
        views_overlap(as_const(destination), sources[row])) {
      return false;
    }
  }
  return true;
}

Status single_reduction_fgmres_norm_for_test(
    Span<const double> projections, double bar_norm, double& t,
    double& next_norm) noexcept {
  return single_reduction_fgmres_norm(projections.data, projections.size,
                                      bar_norm, t, next_norm);
}

void force_single_reduction_fgmres_breakdown_for_test(
    std::size_t projection_count) noexcept {
  g_forced_single_reduction_breakdown_count = projection_count;
}

}  // namespace detail
#endif

}  // namespace hundun
