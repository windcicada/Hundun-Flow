// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "linsys_krylov_detail.hpp"

namespace hundun {

using namespace krylov;

LinearSolveResult solve_pcg(const LinearOperator& linear_operator,
                            LinearPreconditioner& preconditioner,
                            const LinearSolveInvocation& invocation,
                            SolverWorkspace& workspace,
                            ReductionEngine& reductions,
                            ResourceCounters* resources) noexcept {
  const std::uint64_t initial_calls = reductions.counters().calls;
  const Status prepared = prepare_solve(LinearAlgorithm::pcg, linear_operator,
                                        preconditioner, invocation, workspace,
                                        reductions);
  if (!prepared) {
    return invalid_result(prepared, LinearTermination::invalid_plan,
                          reductions, initial_calls);
  }
  LinearSolveResult result;
  const Int3 shape = invocation.rhs.interior;
  FieldView x = workspace.vector(0U, shape);
  FieldView r = workspace.vector(1U, shape);
  FieldView z = workspace.vector(2U, shape);
  FieldView p = workspace.vector(3U, shape);
  FieldView ap = workspace.vector(4U, shape);

  double rhs_norm = 0.0;
  Status status = global_norm(reductions, invocation.rhs, {}, rhs_norm);
  if (!status) {
    return finish_failure(result, status, LinearTermination::non_finite,
                          resources, reductions, initial_calls);
  }
  const double tolerance = convergence_limit(invocation, rhs_norm, result);
  if (rhs_norm == 0.0) {
    fill_field(x, 0.0);
    status = revise(workspace, 0U, x);
    status = reductions.consensus(status);
    if (status && invocation.convergence_audit != nullptr) {
      fill_field(r, 0.0);
      status = revise(workspace, 1U, r);
      status = reductions.consensus(status);
      bool accepted = false;
      if (status)
        status = audit_convergence(invocation, as_const(x), as_const(r),
                                   reductions, result, accepted);
      if (!status || !accepted)
        return finish_failure(result,
            status ? Status{StatusCode::rejected_step, kLinearSolveConvergenceAudit} : status,
            LinearTermination::convergence_audit_failure, resources,
            reductions, initial_calls);
    }
    status = merge_status(
        status, collective_account(resources, 0U, reductions));
    if (!status) {
      return finish_failure(result, status, LinearTermination::invalid_plan,
                            nullptr, reductions, initial_calls);
    }
    status = copy_field(as_const(x), invocation.solution);
    if (!status) {
      return finish_failure(result, status, LinearTermination::non_finite,
                            nullptr, reductions, initial_calls);
    }
    result.status = {};
    result.termination = LinearTermination::zero_rhs;
    result.initial_true_residual = 0.0;
    result.final_true_residual = 0.0;
    result.recursive_residual = 0.0;
    update_reduction_count(result, reductions, initial_calls);
    return result;
  }

  status = revise(workspace, 0U, x, copy_field(invocation.solution, x));
  status = reductions.consensus(status);
  if (!status) {
    return finish_failure(result, status, LinearTermination::invalid_plan,
                          resources, reductions, initial_calls);
  }
  status = compute_true_residual(linear_operator, invocation.rhs, x, r, 1U,
                                 ap, 4U, workspace, reductions, result,
                                 result.initial_true_residual);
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
    bool accepted = false;
    status = audit_convergence(invocation, as_const(x), as_const(r),
                               reductions, result, accepted);
    if (!status)
      return finish_failure(result, status,
          LinearTermination::convergence_audit_failure, resources,
          reductions, initial_calls);
    if (accepted)
      return finish_success(result, as_const(x), invocation, resources,
                            reductions, initial_calls);
    if (result.initial_true_residual == 0.0)
      return finish_failure(result,
          {StatusCode::rejected_step, kLinearSolveConvergenceAudit},
          LinearTermination::convergence_audit_failure, resources,
          reductions, initial_calls);
  }

  status = apply_preconditioner(preconditioner, as_const(r), z, 2U, 0U,
                                workspace, result);
  double rho = 0.0;
  status = global_dot(reductions, as_const(r), as_const(z), status, rho);
  if (!status) {
    return finish_failure(result, status,
                          LinearTermination::preconditioner_failure,
                          resources, reductions, initial_calls);
  }
  if (!(rho > 0.0) || !std::isfinite(rho)) {
    return finish_failure(
        result, {StatusCode::numerical_failure, kLinearSolveBreakdown},
        LinearTermination::breakdown, resources, reductions, initial_calls);
  }
  status = revise(workspace, 3U, p, copy_field(as_const(z), p));
  status = reductions.consensus(status);
  if (!status) {
    return finish_failure(result, status, LinearTermination::non_finite,
                          resources, reductions, initial_calls);
  }

  while (result.iterations < invocation.control.maximum_iterations) {
    const OperatorApplyStatus operator_apply =
        apply_operator(linear_operator, p, ap, 4U, workspace, result);
    if (operator_apply.collective_failure) {
      return finish_failure(result, operator_apply.status,
                            LinearTermination::operator_failure, resources,
                            reductions, initial_calls);
    }
    double denominator = 0.0;
    status = global_dot(reductions, as_const(p), as_const(ap),
                        operator_apply.status, denominator);
    if (!status) {
      return finish_failure(result, status,
                            LinearTermination::operator_failure, resources,
                            reductions, initial_calls);
    }
    if (!(denominator > 0.0) || !std::isfinite(denominator)) {
      return finish_failure(
          result, {StatusCode::numerical_failure, kLinearSolveBreakdown},
          LinearTermination::breakdown, resources, reductions, initial_calls);
    }
    const double alpha = rho / denominator;
    if (!std::isfinite(alpha)) {
      return finish_failure(
          result, {StatusCode::numerical_failure, kLinearSolveNonFinite},
          LinearTermination::non_finite, resources, reductions, initial_calls);
    }
    status = revise(workspace, 0U, x, add_scaled(x, alpha, as_const(p)));
    status = revise(workspace, 1U, r,
                    merge_status(status,
                                 add_scaled(r, -alpha, as_const(ap))));
    ++result.iterations;
    double recursive = 0.0;
    status = global_norm(reductions, as_const(r), status, recursive);
    if (!status) {
      return finish_failure(result, status, LinearTermination::non_finite,
                            resources, reductions, initial_calls);
    }
    result.recursive_residual = recursive;
    const bool verify = recursive <= tolerance ||
                        result.iterations %
                                invocation.control.true_residual_interval ==
                            0U ||
                        result.iterations ==
                            invocation.control.maximum_iterations;
    if (verify) {
      status = compute_true_residual(
          linear_operator, invocation.rhs, x, r, 1U, ap, 4U, workspace,
          reductions, result, result.final_true_residual);
      if (!status) {
        return finish_failure(result, status,
                              LinearTermination::operator_failure, resources,
                              reductions, initial_calls);
      }
      result.recursive_residual = result.final_true_residual;
      if (result.final_true_residual <= tolerance) {
        bool accepted = false;
        status = audit_convergence(invocation, as_const(x), as_const(r),
                                   reductions, result, accepted);
        if (!status)
          return finish_failure(result, status,
              LinearTermination::convergence_audit_failure, resources,
              reductions, initial_calls);
        if (accepted)
          return finish_success(result, as_const(x), invocation, resources,
                                reductions, initial_calls);
        if (result.final_true_residual == 0.0)
          return finish_failure(result,
              {StatusCode::rejected_step, kLinearSolveConvergenceAudit},
              LinearTermination::convergence_audit_failure, resources,
              reductions, initial_calls);
      }
      if (result.iterations == invocation.control.maximum_iterations) {
        return finish_failure(
            result, {StatusCode::rejected_step, kLinearSolveBreakdown},
            LinearTermination::maximum_iterations, resources, reductions,
            initial_calls);
      }
      status = apply_preconditioner(preconditioner, as_const(r), z, 2U,
                                    result.iterations, workspace, result);
      status = global_dot(reductions, as_const(r), as_const(z), status, rho);
      if (!status) {
        return finish_failure(result, status,
                              LinearTermination::preconditioner_failure,
                              resources, reductions, initial_calls);
      }
      if (!(rho > 0.0) || !std::isfinite(rho)) {
        return finish_failure(
            result, {StatusCode::numerical_failure, kLinearSolveBreakdown},
            LinearTermination::breakdown, resources, reductions,
            initial_calls);
      }
      status = revise(workspace, 3U, p, copy_field(as_const(z), p));
      status = reductions.consensus(status);
      if (!status) {
        return finish_failure(result, status, LinearTermination::non_finite,
                              resources, reductions, initial_calls);
      }
      continue;
    }

    status = apply_preconditioner(preconditioner, as_const(r), z, 2U,
                                  result.iterations, workspace, result);
    double rho_next = 0.0;
    status = global_dot(reductions, as_const(r), as_const(z), status,
                        rho_next);
    if (!status) {
      return finish_failure(result, status,
                            LinearTermination::preconditioner_failure,
                            resources, reductions, initial_calls);
    }
    if (!(rho_next > 0.0) || !std::isfinite(rho_next)) {
      return finish_failure(
          result, {StatusCode::numerical_failure, kLinearSolveBreakdown},
          LinearTermination::breakdown, resources, reductions, initial_calls);
    }
    const double beta = rho_next / rho;
    status = revise(workspace, 3U, p,
                    axpby(p, 1.0, as_const(z), beta, as_const(p)));
    status = reductions.consensus(status);
    if (!status) {
      return finish_failure(result, status, LinearTermination::non_finite,
                            resources, reductions, initial_calls);
    }
    rho = rho_next;
  }
  return finish_failure(result,
                        {StatusCode::rejected_step, kLinearSolveBreakdown},
                        LinearTermination::maximum_iterations, resources,
                        reductions, initial_calls);
}

}  // namespace hundun
