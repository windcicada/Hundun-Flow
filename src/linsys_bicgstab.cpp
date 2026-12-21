// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "linsys_krylov_detail.hpp"

namespace hundun::krylov {

Status form_bicgstab_intermediate(FieldView destination,
                                  ConstFieldView residual,
                                  ConstFieldView image, double alpha,
                                  double& produced_local_scale) noexcept {
  double local_scale = 0.0;
  for (std::int32_t z = 0; z < destination.interior.z; ++z) {
    for (std::int32_t y = 0; y < destination.interior.y; ++y) {
      for (std::int32_t x = 0; x < destination.interior.x; ++x) {
        const Int3 cell{x, y, z};
        const double value =
            1.0 * residual.unchecked(cell, 0U) +
            -alpha * image.unchecked(cell, 0U);
        if (!std::isfinite(value)) {
          return {StatusCode::numerical_failure, kLinearSolveNonFinite};
        }
        destination.unchecked(cell, 0U) = value;
        local_scale = std::max(local_scale, std::abs(value));
      }
    }
  }
  produced_local_scale = local_scale;
  return {};
}

// On the first bounded iteration the shadow residual and direction
// are both r. Accumulate the same ordered, compensated local dot while
// r is hot. An unusable dot still takes the ordinary checked dot path.
Status seed_bicgstab(ConstFieldView residual, FieldView shadow,
                     FieldView direction, double& rho) noexcept {
  double sum = 0.0;
  double correction = 0.0;
  for (std::int32_t z = 0; z < residual.interior.z; ++z) {
    for (std::int32_t y = 0; y < residual.interior.y; ++y) {
      for (std::int32_t x = 0; x < residual.interior.x; ++x) {
        const Int3 cell{x, y, z};
        const double value = residual.unchecked(cell, 0U);
        if (!std::isfinite(value)) {
          return {StatusCode::numerical_failure, kLinearSolveNonFinite};
        }
        shadow.unchecked(cell, 0U) = value;
        direction.unchecked(cell, 0U) = value;
        const double product = value * value;
        const double next = sum + product;
        // Both operands are non-negative.
        correction += sum >= product ? (sum - next) + product
                                     : (product - next) + sum;
        sum = next;
      }
    }
  }
  rho = sum + correction;
  return {};
}

Status update_bicgstab_search_direction(FieldView direction,
                                        ConstFieldView residual,
                                        ConstFieldView image, double beta,
                                        double omega) noexcept {
  for (std::int32_t z = 0; z < direction.interior.z; ++z) {
    for (std::int32_t y = 0; y < direction.interior.y; ++y) {
      for (std::int32_t x = 0; x < direction.interior.x; ++x) {
        const Int3 cell{x, y, z};
        const double intermediate =
            1.0 * direction.unchecked(cell, 0U) +
            -omega * image.unchecked(cell, 0U);
        if (!std::isfinite(intermediate)) {
          return {StatusCode::numerical_failure, kLinearSolveNonFinite};
        }
        const double value = 1.0 * residual.unchecked(cell, 0U) +
                             beta * intermediate;
        if (!std::isfinite(value)) {
          return {StatusCode::numerical_failure, kLinearSolveNonFinite};
        }
        direction.unchecked(cell, 0U) = value;
      }
    }
  }
  return {};
}

Status update_bicgstab_solution_residual(
    ConstFieldView previous, FieldView solution,
    ConstFieldView first_correction,
    ConstFieldView second_correction, FieldView residual,
    ConstFieldView intermediate_residual, ConstFieldView image, double alpha,
    double omega, double* produced_local_scale = nullptr,
    const ConstFieldView* rho_left = nullptr, double* produced_local_rho = nullptr,
    bool* rho_available = nullptr) noexcept {
  double local_scale = 0.0;
  double rho_sum = 0.0;
  double rho_correction = 0.0;
  bool local_rho_available = rho_left != nullptr;
  if (rho_available != nullptr) {
    *rho_available = false;
  }
  for (std::int32_t z = 0; z < solution.interior.z; ++z) {
    for (std::int32_t y = 0; y < solution.interior.y; ++y) {
      for (std::int32_t x = 0; x < solution.interior.x; ++x) {
        const Int3 cell{x, y, z};
        const double solution_intermediate =
            previous.unchecked(cell, 0U) +
            alpha * first_correction.unchecked(cell, 0U);
        if (!std::isfinite(solution_intermediate)) {
          return {StatusCode::numerical_failure, kLinearSolveNonFinite};
        }
        const double next_solution =
            solution_intermediate +
            omega * second_correction.unchecked(cell, 0U);
        if (!std::isfinite(next_solution)) {
          return {StatusCode::numerical_failure, kLinearSolveNonFinite};
        }
        const double next_residual =
            1.0 * intermediate_residual.unchecked(cell, 0U) +
            -omega * image.unchecked(cell, 0U);
        if (!std::isfinite(next_residual)) {
          return {StatusCode::numerical_failure, kLinearSolveNonFinite};
        }
        if (local_rho_available) {
          const double product =
              rho_left->unchecked(cell, 0U) * next_residual;
          if (!std::isfinite(product)) {
            local_rho_available = false;
          } else {
            const double next = rho_sum + product;
            if (!std::isfinite(next)) {
              local_rho_available = false;
            } else {
              const double correction =
                  std::abs(rho_sum) >= std::abs(product)
                      ? (rho_sum - next) + product
                      : (product - next) + rho_sum;
              if (!std::isfinite(correction)) {
                local_rho_available = false;
              } else {
                rho_correction += correction;
                if (!std::isfinite(rho_correction)) {
                  local_rho_available = false;
                }
                rho_sum = next;
              }
            }
          }
        }
        solution.unchecked(cell, 0U) = next_solution;
        residual.unchecked(cell, 0U) = next_residual;
        local_scale = std::max(local_scale, std::abs(next_residual));
      }
    }
  }
  if (produced_local_scale != nullptr) {
    *produced_local_scale = local_scale;
  }
  if (local_rho_available && produced_local_rho != nullptr) {
    const double local_rho = rho_sum + rho_correction;
    if (std::isfinite(local_rho)) {
      *produced_local_rho = local_rho;
      if (rho_available != nullptr) {
        *rho_available = true;
      }
    }
  }
  return {};
}

}  // namespace hundun::krylov

namespace hundun {

using namespace krylov;

LinearSolveResult solve_bicgstab(const LinearOperator& linear_operator,
                                 LinearPreconditioner& preconditioner,
                                 const LinearSolveInvocation& invocation,
                                 SolverWorkspace& workspace,
                                 ReductionEngine& reductions,
                                 ResourceCounters* resources) noexcept {
  return detail::solve_bicgstab_impl(linear_operator,preconditioner,invocation,
                                     workspace,reductions,resources,false);
}

LinearSolveResult detail::solve_bicgstab_impl(
    const LinearOperator& linear_operator, LinearPreconditioner& preconditioner,
    const LinearSolveInvocation& invocation, SolverWorkspace& workspace,
    ReductionEngine& reductions, ResourceCounters* resources,bool zero_start) noexcept {
  const std::uint64_t initial_calls = reductions.counters().calls;
  LinearPreconditionerStatusScope preconditioner_status_scope{
      LinearPreconditionerStatusScope::rank_local};
  LinearPreconditionerApplyLifecycle preconditioner_apply_lifecycle{
      LinearPreconditionerApplyLifecycle::per_call_checked};
  LinearPreconditionerBatchTicket batch_ticket{};
  const Status prepared = prepare_solve(
      LinearAlgorithm::bicgstab, linear_operator, preconditioner, invocation,
      workspace, reductions, &preconditioner_status_scope, &batch_ticket,
      &preconditioner_apply_lifecycle,zero_start);
  if (!prepared) {
    return invalid_result(prepared, LinearTermination::invalid_plan,
                          reductions, initial_calls);
  }
  const bool prepared_batch =
      preconditioner_apply_lifecycle ==
      LinearPreconditionerApplyLifecycle::prepared_batch;
  const bool recurrence=invocation.control.bounded_recurrence;
  const bool reuse_scale=std::getenv("HF_P3_LINEAR")!=nullptr;
  LinearSolveResult result;
  const Int3 shape = invocation.rhs.interior;
  FieldView x = workspace.vector(0U, shape);
  FieldView r = workspace.vector(1U, shape);
  FieldView r_hat = workspace.vector(2U, shape);
  FieldView p = workspace.vector(3U, shape);
  // Bounded iterations consume r when forming s. Overwrite it, then
  // turn s back into the next residual after the two omega products.
  FieldView separate_s = workspace.vector(4U, shape);
  // Prepared preconditioners bind inputs 3/4 and outputs 5/6 once.
  // They must keep those bindings for the entire solve.
  const bool reuse_vectors = recurrence && !prepared_batch;
  FieldView& s = reuse_vectors ? r : separate_s;
  FieldView p_hat = workspace.vector(5U, shape);
  FieldView s_hat = workspace.vector(6U, shape);
  FieldView v = workspace.vector(7U, shape);
  FieldView t = workspace.vector(8U, shape);
  FieldView ax = workspace.vector(9U, shape);

  double rhs_norm = 0.0;
  Status status = global_norm(reductions, invocation.rhs, {}, rhs_norm, invocation.control.maximum_norm);
  if (!status) {
    return finish_failure(result, status, LinearTermination::non_finite,
                          resources, reductions, initial_calls);
  }
  const double tolerance = convergence_limit(invocation, rhs_norm, result);
  if (rhs_norm == 0.0) {
    fill_field(x, 0.0);
    status = revise(workspace, 0U, x);
    status = reductions.consensus(status);
    status = merge_status(
        status, collective_account(resources, 0U, reductions));
    if (!status) {
      return finish_failure(result, status, LinearTermination::invalid_plan,
                            nullptr, reductions, initial_calls);
    }
    if (invocation.convergence_audit != nullptr) {
      fill_field(r, 0.0);
      status = revise(workspace, 1U, r);
      status = reductions.consensus(status);
      bool audit_accepted = false;
      if (status) {
        status = audit_convergence(invocation, as_const(x), as_const(r),
                                   reductions, result, audit_accepted);
      }
      if (!status || !audit_accepted) {
        return finish_failure(result,
                              status ? Status{StatusCode::rejected_step,
                                              kLinearSolveConvergenceAudit}
                                     : status,
                              LinearTermination::convergence_audit_failure,
                              resources, reductions, initial_calls);
      }
    }
    status = copy_field(as_const(x), invocation.solution);
    if (!status) {
      return finish_failure(result, status, LinearTermination::non_finite,
                            nullptr, reductions, initial_calls);
    }
    result.status = {};
    result.termination = LinearTermination::zero_rhs;
    update_reduction_count(result, reductions, initial_calls);
    return result;
  }
  if (zero_start) {
    // For the homogeneous correction matrix A*0 is exactly zero. The
    // checked RHS norm is also the true initial residual norm. All later
    // residuals, including the terminal one, still use the full operator.
    status = reset_to_zero_initial_guess(invocation.rhs, x, r);
    status = revise(workspace, 0U, x, status);
    status = revise(workspace, 1U, r, status);
    result.initial_true_residual=rhs_norm;
  } else {
    status=revise(workspace,0U,x,copy_field(invocation.solution,x));
  }
  status = reductions.consensus(status);
  if (!status) {
    return finish_failure(result, status, LinearTermination::invalid_plan,
                          resources, reductions, initial_calls);
  }
  if (!zero_start)
    status = compute_true_residual(linear_operator, invocation.rhs, x, r, 1U,
                                   ax, 9U, workspace, reductions, result,
                                   result.initial_true_residual, invocation.control.maximum_norm);
  if (!status) {
    return finish_failure(result, status, LinearTermination::operator_failure,
                          resources, reductions, initial_calls);
  }
  result.final_true_residual = result.initial_true_residual;
  result.recursive_residual = result.initial_true_residual;
  if (!std::isfinite(tolerance)) {
    return finish_failure(
        result, {StatusCode::numerical_failure, kLinearSolveNonFinite},
        LinearTermination::non_finite, resources, reductions, initial_calls);
  }
  if (result.initial_true_residual <= tolerance) {
    bool audit_accepted = false;
    status = audit_convergence(invocation, as_const(x), as_const(r), reductions,
                               result, audit_accepted);
    if (!status) {
      return finish_failure(result, status,
                            LinearTermination::convergence_audit_failure,
                            resources, reductions, initial_calls);
    }
    if (audit_accepted) {
      return finish_success(result, as_const(x), invocation, resources,
                            reductions, initial_calls);
    }
    if (result.initial_true_residual == 0.0) {
      return finish_failure(
          result, {StatusCode::rejected_step, kLinearSolveConvergenceAudit},
          LinearTermination::convergence_audit_failure, resources, reductions,
          initial_calls);
    }
  }
  double cached_rho_local = 0.0;
  status = revise(workspace, 2U, r_hat,
                  recurrence ? seed_bicgstab(as_const(r), r_hat, p, cached_rho_local)
                             : copy_field(as_const(r), r_hat));
  status = reductions.consensus(status);
  if (!status) {
    return finish_failure(result, status, LinearTermination::non_finite,
                          resources, reductions, initial_calls);
  }

  // Only the bounded recurrence can pin the best iterate by view.
  // Other solves can also update x at the half step.
  std::uint8_t x_slot = 0U;
  FieldView best = recurrence ? x : workspace.vector(10U, shape);
  double best_norm = result.initial_true_residual;
  if (!recurrence && invocation.control.accept_iteration_limit)
    copy_field(as_const(x), best);
  const auto retain_best = [&](double norm) {
    if (invocation.control.accept_iteration_limit && norm < best_norm) {
      best_norm = norm;
      if (recurrence)
        best = x;
      else
        copy_field(as_const(x), best);
    }
  };
  const auto capped_result = [&]() {
    if(invocation.control.accept_iteration_limit) {
      // cgstab retains the iterate with the smallest residual at the cap.
      auto checked=compute_true_residual(linear_operator,invocation.rhs,best,r,1U,
          ax,9U,workspace,reductions,result,result.final_true_residual,invocation.control.maximum_norm);
      if(!checked)return finish_failure(result,checked,LinearTermination::operator_failure,
          resources,reductions,initial_calls);
      result.recursive_residual=recurrence ? best_norm : result.final_true_residual;
      auto capped=finish_success(result,as_const(best),invocation,resources,reductions,initial_calls);
      if(capped.status)capped.termination=LinearTermination::maximum_iterations;
      return capped;
    }
    return finish_failure(result,{StatusCode::rejected_step,kLinearSolveBreakdown},
        LinearTermination::maximum_iterations,resources,reductions,initial_calls);
  };
  double rho_previous = 1.0;
  double alpha = 1.0;
  double omega = 1.0;
  bool cached_rho_available = recurrence && std::isfinite(cached_rho_local);
  bool fresh = true;
  while (result.iterations < invocation.control.maximum_iterations) {
    double rho = 0.0;
    if (cached_rho_available) {
      cached_rho_available = false;
      double global = 0.0;
      status = reductions.checked_sum({&cached_rho_local, 1U}, {&global, 1U},
                                      {});
      if (status && !std::isfinite(global)) {
        status = {StatusCode::numerical_failure, kLinearSolveNonFinite};
      }
      if (status) {
        rho = global;
      }
    } else {
      status = global_dot(reductions, as_const(r_hat), as_const(r), {}, rho);
    }
    if (!status) {
      return finish_failure(result, status, LinearTermination::non_finite,
                            resources, reductions, initial_calls);
    }
    if (rho == 0.0 || !std::isfinite(rho)) {
      return finish_failure(
          result, {StatusCode::numerical_failure, kLinearSolveBreakdown},
          LinearTermination::breakdown, resources, reductions, initial_calls);
    }
    if (fresh) {
      status = revise(workspace, 3U, p,
                      recurrence ? Status{} : copy_field(as_const(r), p));
    } else {
      if (omega == 0.0 || !std::isfinite(omega)) {
        return finish_failure(
            result, {StatusCode::numerical_failure, kLinearSolveBreakdown},
            LinearTermination::breakdown, resources, reductions,
            initial_calls);
      }
      const double beta = (rho / rho_previous) * (alpha / omega);
      status = update_bicgstab_search_direction(
          p, as_const(r), as_const(v), beta, omega);
      status = revise(workspace, 3U, p, status);
    }
    status = reductions.consensus(status);
    if (!status) {
      return finish_failure(result, status, LinearTermination::non_finite,
                            resources, reductions, initial_calls);
    }

    const Status preconditioner_status = apply_preconditioner(
        preconditioner, as_const(p), p_hat, 5U, result.iterations * 2U,
        workspace, result, prepared_batch ? &batch_ticket : nullptr);
    const Status preconditioner_consensus =
        preconditioner_status_scope ==
                LinearPreconditionerStatusScope::collective
            ? preconditioner_status
            : reductions.consensus(preconditioner_status);
    if (!preconditioner_consensus) {
      return finish_failure(result, preconditioner_consensus,
                            LinearTermination::preconditioner_failure,
                            resources, reductions, initial_calls);
    }
    const OperatorApplyStatus operator_apply =
        apply_operator(linear_operator, p_hat, v, 7U, workspace, result);
    if (operator_apply.collective_failure) {
      return finish_failure(result, operator_apply.status,
                            LinearTermination::operator_failure, resources,
                            reductions, initial_calls);
    }
    double denominator = 0.0;
    status = global_dot(reductions, as_const(r_hat), as_const(v),
                        operator_apply.status, denominator);
    if (!status) {
      return finish_failure(
          result, status, LinearTermination::operator_failure, resources,
          reductions, initial_calls);
    }
    if (denominator == 0.0 || !std::isfinite(denominator)) {
      return finish_failure(
          result, {StatusCode::numerical_failure, kLinearSolveBreakdown},
          LinearTermination::breakdown, resources, reductions, initial_calls);
    }
    alpha = rho / denominator;
    double s_local_scale = 0.0;
    status = revise(
        workspace, reuse_vectors ? 1U : 4U, s,
        recurrence ? axpby(s, 1.0, as_const(r), -alpha, as_const(v))
                   : form_bicgstab_intermediate(s, as_const(r), as_const(v),
                                                alpha, s_local_scale));
    // Only the non-bounded path needs an intermediate norm.
    double s_norm = 0.0;
    status = recurrence ? status : invocation.control.maximum_norm
                 ? (reuse_scale && status ? reductions.checked_max({&s_local_scale,1U},{&s_norm,1U},status) : global_norm(reductions, as_const(s), status, s_norm, true))
                 : status
                 ? global_norm_from_local_scale(reductions, as_const(s),
                                                s_local_scale, {}, s_norm)
                 : global_norm(reductions, as_const(s), status, s_norm);
    if (!status && !recurrence) {
      return finish_failure(result, status, LinearTermination::non_finite,
                            resources, reductions, initial_calls);
    }
    if (!recurrence && s_norm <= tolerance) {
      status = revise(workspace, 0U, x,
                      add_scaled(x, alpha, as_const(p_hat)));
      ++result.iterations;
      status = compute_true_residual(
          linear_operator, invocation.rhs, x, r, 1U, ax, 9U, workspace,
          reductions, result, result.final_true_residual, invocation.control.maximum_norm);
      if (!status) {
        return finish_failure(result, status,
                              LinearTermination::operator_failure, resources,
                              reductions, initial_calls);
      }
      retain_best(result.final_true_residual);
      result.recursive_residual = result.final_true_residual;
      if (result.final_true_residual <= tolerance) {
        bool audit_accepted = false;
        status = audit_convergence(invocation, as_const(x), as_const(r),
                                   reductions, result, audit_accepted);
        if (!status) {
          return finish_failure(result, status,
                                LinearTermination::convergence_audit_failure,
                                resources, reductions, initial_calls);
        }
        if (audit_accepted) {
          return finish_success(result, as_const(x), invocation, resources,
                                reductions, initial_calls);
        }
        if (result.final_true_residual == 0.0) {
          return finish_failure(
              result, {StatusCode::rejected_step, kLinearSolveConvergenceAudit},
              LinearTermination::convergence_audit_failure, resources,
              reductions, initial_calls);
        }
      }
      if (result.iterations == invocation.control.maximum_iterations) {
        return capped_result();
      }
      status = revise(workspace, 2U, r_hat,
                      copy_field(as_const(r), r_hat));
      status = reductions.consensus(status);
      if (!status) {
        return finish_failure(result, status, LinearTermination::non_finite,
                              resources, reductions, initial_calls);
      }
      rho_previous = 1.0;
      alpha = 1.0;
      omega = 1.0;
      fresh = true;
      continue;
    }

    // A collective preconditioner requires agreement before entering its call.
    if(recurrence && preconditioner_status_scope==LinearPreconditionerStatusScope::collective)
      status=reductions.consensus(status);
    // The second correction dies at its last read in the full update.
    // Use its storage for the new x, keeping both x and the best iterate
    // intact until the global norm is known. At most two slots are live.
    std::uint8_t correction_slot = 6U;
    if (reuse_vectors) {
      for (const auto slot : std::array<std::uint8_t, 3>{6U, 0U, 10U}) {
        const FieldView available = workspace.vector(slot, shape);
        if (available.base != x.base && available.base != best.base) {
          s_hat = available;
          correction_slot = slot;
          break;
        }
      }
    }
    const Status s_preconditioner_status = status ? apply_preconditioner(
        preconditioner, as_const(s), s_hat, correction_slot, result.iterations * 2U + 1U,
        workspace, result, prepared_batch ? &batch_ticket : nullptr) : status;
    const Status s_preconditioner_consensus =
        preconditioner_status_scope ==
                LinearPreconditionerStatusScope::collective
            ? s_preconditioner_status
            : reductions.consensus(s_preconditioner_status);
    if (!s_preconditioner_consensus) {
      return finish_failure(result, s_preconditioner_consensus,
                            LinearTermination::preconditioner_failure,
                            resources, reductions, initial_calls);
    }
    const OperatorApplyStatus t_operator_apply = apply_operator(
        linear_operator, s_hat, t, 8U, workspace, result);
    if (t_operator_apply.collective_failure) {
      return finish_failure(result, t_operator_apply.status,
                            LinearTermination::operator_failure, resources,
                            reductions, initial_calls);
    }
    double local[2]{};
    double global[2]{};
    Status arithmetic =
        local_dot_pair(as_const(t), as_const(s), local[0], local[1]);
    arithmetic = merge_status(t_operator_apply.status, arithmetic);
    status = reductions.checked_sum({local, 2U}, {global, 2U}, arithmetic);
    if (!status) {
      return finish_failure(result, status, LinearTermination::operator_failure,
                            resources, reductions, initial_calls);
    }
    if ((!recurrence && !(global[1] > 0.0)) || !std::isfinite(global[0]) ||
        !std::isfinite(global[1])) {
      return finish_failure(
          result, {StatusCode::numerical_failure, kLinearSolveBreakdown},
          LinearTermination::breakdown, resources, reductions, initial_calls);
    }
    omega = recurrence && (global[1]<=1e-30 || std::abs(global[0])>2.*std::abs(global[1]))
        ? 1. : global[0] / global[1];
    if (omega == 0.0 || !std::isfinite(omega)) {
      return finish_failure(
          result, {StatusCode::numerical_failure, kLinearSolveBreakdown},
          LinearTermination::breakdown, resources, reductions, initial_calls);
    }
    double r_local_scale = 0.0;
    double produced_rho_local = 0.0;
    bool produced_rho_available = false;
    const ConstFieldView rho_left = as_const(r_hat);
    const ConstFieldView previous = as_const(x);
    if (reuse_vectors) {
      x_slot = correction_slot;
      x = s_hat;
    } else if (recurrence && best.base == x.base) {
      x_slot = x_slot == 0U ? 10U : 0U;
      x = workspace.vector(x_slot, shape);
    }
    status = update_bicgstab_solution_residual(
        previous, x, as_const(p_hat), as_const(s_hat), r, as_const(s), as_const(t),
        alpha, omega, &r_local_scale, &rho_left, &produced_rho_local,
        &produced_rho_available);
    status = revise(workspace, x_slot, x, status);
    status = revise(workspace, 1U, r, status);
    ++result.iterations;
    double recursive = 0.0;
    status = invocation.control.maximum_norm
                 ? (reuse_scale && status ? reductions.checked_max({&r_local_scale,1U},{&recursive,1U},status) : global_norm(reductions, as_const(r), status, recursive, true))
                 : status
                 ? global_norm_from_local_scale(reductions, as_const(r),
                                                r_local_scale, {}, recursive)
                 : global_norm(reductions, as_const(r), status, recursive);
    if (!status) {
      return finish_failure(result, status, LinearTermination::non_finite,
                            resources, reductions, initial_calls);
    }
    retain_best(recursive);
    result.recursive_residual = recursive;
    if(recurrence && (recursive<=tolerance || result.iterations==invocation.control.maximum_iterations)) {
      if(recursive>tolerance)return capped_result();
      // Observe the final equation once; recurrence decides the stopping step.
      status=compute_true_residual(linear_operator,invocation.rhs,x,r,1U,ax,9U,
          workspace,reductions,result,result.final_true_residual,true);
      if(!status)return finish_failure(result,status,LinearTermination::operator_failure,
          resources,reductions,initial_calls);
      return finish_success(result,as_const(x),invocation,resources,reductions,initial_calls);
    }
    const bool verify = !recurrence && (recursive <= tolerance ||
                        result.iterations %
                                invocation.control.true_residual_interval ==
                            0U ||
                        result.iterations ==
                            invocation.control.maximum_iterations);
    if (verify) {
      cached_rho_available = false;
      status = compute_true_residual(
          linear_operator, invocation.rhs, x, r, 1U, ax, 9U, workspace,
          reductions, result, result.final_true_residual, invocation.control.maximum_norm);
      if (!status) {
        return finish_failure(result, status,
                              LinearTermination::operator_failure, resources,
                              reductions, initial_calls);
      }
      retain_best(result.final_true_residual);
      result.recursive_residual = result.final_true_residual;
      if (result.final_true_residual <= tolerance) {
        bool audit_accepted = false;
        status = audit_convergence(invocation, as_const(x), as_const(r),
                                   reductions, result, audit_accepted);
        if (!status) {
          return finish_failure(result, status,
                                LinearTermination::convergence_audit_failure,
                                resources, reductions, initial_calls);
        }
        if (audit_accepted) {
          return finish_success(result, as_const(x), invocation, resources,
                                reductions, initial_calls);
        }
        if (result.final_true_residual == 0.0) {
          return finish_failure(
              result, {StatusCode::rejected_step, kLinearSolveConvergenceAudit},
              LinearTermination::convergence_audit_failure, resources,
              reductions, initial_calls);
        }
      }
      if (result.iterations == invocation.control.maximum_iterations) {
        return capped_result();
      }
      status = revise(workspace, 2U, r_hat,
                      copy_field(as_const(r), r_hat));
      status = reductions.consensus(status);
      if (!status) {
        return finish_failure(result, status, LinearTermination::non_finite,
                              resources, reductions, initial_calls);
      }
      rho_previous = 1.0;
      alpha = 1.0;
      omega = 1.0;
      fresh = true;
      continue;
    }
    cached_rho_local = produced_rho_local;
    cached_rho_available = produced_rho_available;
    rho_previous = rho;
    fresh = false;
  }
  return capped_result();
}

}  // namespace hundun
