// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#pragma once

#include "linear.hpp"
#include "app_timing_detail.hpp"

#include "data_view_interval_detail.hpp"
#include "linsys_krylov_test_detail.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>

namespace hundun::krylov {

inline constexpr std::uint32_t kLinearSolvePlan = 601U;
inline constexpr std::uint32_t kLinearSolveWorkspace = 602U;
inline constexpr std::uint32_t kLinearSolveBreakdown = 604U;
inline constexpr std::uint32_t kLinearSolveNonFinite = 605U;
inline constexpr std::uint32_t kLinearSolveConvergenceAudit = 606U;
// FGMRES owns 2 * restart + 8 vector slots.  The validated workspace
// contract stores that count in uint8_t, so restart and each Arnoldi update
// are bounded by (uint8_t_max - 8) / 2.
inline constexpr std::size_t kMaximumFgmresBasisUpdateCount =
    (std::numeric_limits<std::uint8_t>::max() - 8U) / 2U;
static_assert(kMaximumFgmresBasisUpdateCount == 123U);
inline constexpr std::size_t kFgmresBasisUpdateStripCells = 64U;
// Sanan--Schnepp--May Algorithm 14 uses a fixed private shift.  It is part of
// the registered method, not a case knob or a runtime spectral estimate.
inline constexpr double kSingleReductionFgmresShift = 1.0;
struct OperatorApplyStatus {
  Status status{};
  bool collective_failure{};
};

Status local_multidot(const ConstFieldView* basis, std::size_t count,
                      ConstFieldView right, double* dots) noexcept;
void fill_field(FieldView field, double value) noexcept;
Status reset_to_zero_initial_guess(ConstFieldView rhs, FieldView solution,
                                   FieldView residual) noexcept;
Status axpby(FieldView destination, double left_scale,
             ConstFieldView left, double right_scale,
             ConstFieldView right) noexcept;
Status form_bicgstab_intermediate(FieldView destination,
                                  ConstFieldView residual,
                                  ConstFieldView image, double alpha,
                                  double& produced_local_scale) noexcept;
Status add_scaled(FieldView destination, double scale,
                  ConstFieldView source) noexcept;
Status add_scaled_basis(FieldView destination, const ConstFieldView* sources,
                        const double* scales, std::size_t count) noexcept;
Status single_reduction_fgmres_norm(const double* projections,
                                    std::size_t count, double bar_norm,
                                    double& t, double& next_norm) noexcept;
Status scale_copy(FieldView destination, ConstFieldView source,
                  double scale) noexcept;
Status merge_status(Status primary, Status secondary) noexcept;
Status global_dot(ReductionEngine& reductions, ConstFieldView left,
                  ConstFieldView right, Status pending,
                  double& result) noexcept;
Status global_norm(ReductionEngine& reductions, ConstFieldView field,
                   Status pending, double& norm, bool maximum_norm=false) noexcept;
Status global_norm_from_local_scale(ReductionEngine& reductions,
                                    ConstFieldView field, double local_scale,
                                    Status pending, double& norm) noexcept;
Status revise(SolverWorkspace& workspace, std::uint8_t slot,
              FieldView& view, Status pending = {}) noexcept;
OperatorApplyStatus apply_operator(const LinearOperator& linear_operator,
                                   FieldView input, FieldView& output,
                                   std::uint8_t output_slot,
                                   SolverWorkspace& workspace,
                                   LinearSolveResult& result) noexcept;
Status apply_preconditioner(LinearPreconditioner& preconditioner,
                            ConstFieldView input, FieldView& output,
                            std::uint8_t output_slot,
                            std::uint32_t iteration,
                            SolverWorkspace& workspace,
                            LinearSolveResult& result,
                            const LinearPreconditionerBatchTicket* ticket =
                                nullptr) noexcept;
void update_reduction_count(LinearSolveResult& result,
                            const ReductionEngine& reductions,
                            std::uint64_t initial_calls) noexcept;
Status collective_account(ResourceCounters* resources,
                          std::uint32_t iterations,
                          ReductionEngine& reductions) noexcept;
LinearSolveResult invalid_result(Status status,
                                 LinearTermination termination,
                                 ReductionEngine& reductions,
                                 std::uint64_t initial_calls) noexcept;
Status prepare_solve(LinearAlgorithm algorithm,
                     const LinearOperator& linear_operator,
                     LinearPreconditioner& preconditioner,
                     const LinearSolveInvocation& invocation,
                     const SolverWorkspace& workspace,
                     ReductionEngine& reductions,
                     LinearPreconditionerStatusScope* status_scope = nullptr,
                     LinearPreconditionerBatchTicket* batch_ticket = nullptr,
                     LinearPreconditionerApplyLifecycle* apply_lifecycle =
                         nullptr, bool zero_start=false)
    noexcept;
Status compute_true_residual(const LinearOperator& linear_operator,
                             ConstFieldView rhs, FieldView solution,
                             FieldView& residual, std::uint8_t residual_slot,
                             FieldView& operator_output,
                             std::uint8_t operator_slot,
                             SolverWorkspace& workspace,
                             ReductionEngine& reductions,
                             LinearSolveResult& result,
                             double& norm, bool maximum_norm=false) noexcept;
Status compute_true_residual_norm_in_place(
    const LinearOperator& linear_operator, ConstFieldView rhs,
    FieldView solution, FieldView& operator_output,
    std::uint8_t operator_slot, SolverWorkspace& workspace,
    ReductionEngine& reductions, LinearSolveResult& result,
    double& norm) noexcept;
double convergence_limit(const LinearSolveInvocation& invocation,
                         double rhs_norm, LinearSolveResult& result) noexcept;
Status audit_convergence(const LinearSolveInvocation& invocation,
                         ConstFieldView solution,
                         ConstFieldView true_residual,
                         ReductionEngine& reductions,
                         LinearSolveResult& result,
                         bool& accepted) noexcept;
LinearSolveResult finish_failure(LinearSolveResult result, Status status,
                                 LinearTermination termination,
                                 ResourceCounters* resources,
                                 ReductionEngine& reductions,
                                 std::uint64_t initial_calls) noexcept;
LinearSolveResult finish_success(LinearSolveResult result,
                                 ConstFieldView solution,
                                 const LinearSolveInvocation& invocation,
                                 ResourceCounters* resources,
                                 ReductionEngine& reductions,
                                 std::uint64_t initial_calls) noexcept;

template <class Left, class Right>
bool views_overlap(const BasicFieldView<Left>& left,
                   const BasicFieldView<Right>& right) noexcept {
  return detail::field_views_overlap(left, right);
}

template <class T>
bool valid_scalar_view(const BasicFieldView<T>& view) noexcept {
  if (view.base == nullptr || view.interior.x <= 0 || view.interior.y <= 0 ||
      view.interior.z <= 0 || view.ghosts.x < 0 || view.ghosts.y < 0 ||
      view.ghosts.z < 0 || view.components != 1U || view.stride_y == 0U ||
      view.stride_z == 0U || view.component_stride == 0U ||
      view.storage_identity == 0U || view.revision_domain == 0U) {
    return false;
  }
  const std::size_t padded_x =
      static_cast<std::size_t>(view.interior.x) +
      2U * static_cast<std::size_t>(view.ghosts.x);
  const std::size_t padded_y =
      static_cast<std::size_t>(view.interior.y) +
      2U * static_cast<std::size_t>(view.ghosts.y);
  if (view.stride_y < padded_x ||
      padded_y > std::numeric_limits<std::size_t>::max() / view.stride_y) {
    return false;
  }
  return view.stride_z >= view.stride_y * padded_y;
}

template <class Left, class Right>
Status local_dot(const BasicFieldView<Left>& left,
                 const BasicFieldView<Right>& right,
                 double& result) noexcept {
  double sum = 0.0;
  double correction = 0.0;
  for (std::int32_t z = 0; z < left.interior.z; ++z) {
    for (std::int32_t y = 0; y < left.interior.y; ++y) {
      for (std::int32_t x = 0; x < left.interior.x; ++x) {
        const double product = left.unchecked({x, y, z}, 0U) *
                               right.unchecked({x, y, z}, 0U);
        if (!std::isfinite(product)) {
          return {StatusCode::numerical_failure, kLinearSolveNonFinite};
        }
        const double next = sum + product;
        if (std::abs(sum) >= std::abs(product)) {
          correction += (sum - next) + product;
        } else {
          correction += (product - next) + sum;
        }
        sum = next;
      }
    }
  }
  result = sum + correction;
  return std::isfinite(result)
             ? Status{}
             : Status{StatusCode::numerical_failure,
                      kLinearSolveNonFinite};
}

template <class Left, class Right>
Status local_dot_pair(const BasicFieldView<Left>& left,
                      const BasicFieldView<Right>& right,
                      double& first_result, double& second_result) noexcept {
  double first_sum = 0.0;
  double first_correction = 0.0;
  double second_sum = 0.0;
  double second_correction = 0.0;
  for (std::int32_t z = 0; z < left.interior.z; ++z) {
    for (std::int32_t y = 0; y < left.interior.y; ++y) {
      for (std::int32_t x = 0; x < left.interior.x; ++x) {
        const double first_product =
            left.unchecked({x, y, z}, 0U) *
            right.unchecked({x, y, z}, 0U);
        if (!std::isfinite(first_product)) {
          return {StatusCode::numerical_failure, kLinearSolveNonFinite};
        }
        const double second_product =
            left.unchecked({x, y, z}, 0U) *
            left.unchecked({x, y, z}, 0U);
        if (!std::isfinite(second_product)) {
          return {StatusCode::numerical_failure, kLinearSolveNonFinite};
        }

        const double first_next = first_sum + first_product;
        if (std::abs(first_sum) >= std::abs(first_product)) {
          first_correction += (first_sum - first_next) + first_product;
        } else {
          first_correction += (first_product - first_next) + first_sum;
        }
        first_sum = first_next;

        const double second_next = second_sum + second_product;
        if (std::abs(second_sum) >= std::abs(second_product)) {
          second_correction +=
              (second_sum - second_next) + second_product;
        } else {
          second_correction +=
              (second_product - second_next) + second_sum;
        }
        second_sum = second_next;
      }
    }
  }
  const double first = first_sum + first_correction;
  const double second = second_sum + second_correction;
  if (!std::isfinite(first) || !std::isfinite(second)) {
    return {StatusCode::numerical_failure, kLinearSolveNonFinite};
  }
  first_result = first;
  second_result = second;
  return {};
}

template <class Source>
Status copy_field(const BasicFieldView<Source>& source,
                  FieldView destination) noexcept {
  for (std::int32_t z = 0; z < source.interior.z; ++z) {
    for (std::int32_t y = 0; y < source.interior.y; ++y) {
      for (std::int32_t x = 0; x < source.interior.x; ++x) {
        const double value = source.unchecked({x, y, z}, 0U);
        if (!std::isfinite(value)) {
          return {StatusCode::numerical_failure, kLinearSolveNonFinite};
        }
        destination.unchecked({x, y, z}, 0U) = value;
      }
    }
  }
  return {};
}

}  // namespace hundun::krylov
