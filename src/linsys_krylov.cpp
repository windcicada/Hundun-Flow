// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "data_case_ids.hpp"
#include "linsys_krylov_detail.hpp"

namespace hundun::case_id {
// Preconditioner capabilities enter the collective contract, not case input.
template<> struct Table<LinearPreconditionerClass> {
  static constexpr Entry<LinearPreconditionerClass> entries[] = {
      {LinearPreconditionerClass::fixed_spd, 0},
      {LinearPreconditionerClass::fixed_general, 1},
      {LinearPreconditionerClass::flexible, 2},
  };
};
}  // namespace hundun::case_id

namespace hundun::krylov {

bool same_shape(Int3 left, Int3 right) noexcept {
  return left.x == right.x && left.y == right.y && left.z == right.z;
}

bool shape_contains(Int3 outer, Int3 inner) noexcept {
  return inner.x > 0 && inner.y > 0 && inner.z > 0 &&
         inner.x <= outer.x && inner.y <= outer.y && inner.z <= outer.z;
}

bool same_identity(LinearIdentity left, LinearIdentity right) noexcept {
  return left.symbolic == right.symbolic && left.numeric == right.numeric &&
         left.hierarchy == right.hierarchy &&
         left.workspace == right.workspace &&
         left.fingerprint == right.fingerprint;
}

bool valid_identity(LinearIdentity identity) noexcept {
  return identity.symbolic != 0U && identity.numeric != 0U &&
         identity.hierarchy != 0U && identity.workspace != 0U &&
         identity.fingerprint != 0U;
}

bool valid_preconditioner_status_scope(
    LinearPreconditionerStatusScope scope) noexcept {
  switch (scope) {
    case LinearPreconditionerStatusScope::rank_local:
    case LinearPreconditionerStatusScope::collective:
      return true;
  }
  return false;
}

bool matching_collective_operator_failure(
    Status status,
    LinearOperatorFailureProvenance provenance) noexcept {
  return !status && !provenance.status &&
         provenance.status.code == status.code &&
         provenance.status.detail == status.detail &&
         provenance.status_scope == LinearOperatorStatusScope::collective &&
         provenance.lowest_failing_rank >= 0;
}

bool valid_preconditioner_apply_lifecycle(
    LinearPreconditionerApplyLifecycle lifecycle) noexcept {
  switch (lifecycle) {
    case LinearPreconditionerApplyLifecycle::per_call_checked:
    case LinearPreconditionerApplyLifecycle::prepared_batch:
      return true;
  }
  return false;
}

std::uint64_t mix_contract(std::uint64_t hash, std::uint64_t value) noexcept {
  constexpr std::uint64_t prime = UINT64_C(1099511628211);
  hash ^= value;
  hash *= prime;
  return hash;
}

std::uint64_t double_bits(double value) noexcept {
  std::uint64_t result = 0U;
  static_assert(sizeof(result) == sizeof(value));
  std::memcpy(&result, &value, sizeof(result));
  return result;
}

PlanFingerprint solve_contract_fingerprint(
    LinearAlgorithm algorithm, const LinearOperatorCertificate& op,
    const LinearPreconditionerCertificate& preconditioner,
    const LinearSolveInvocation& invocation,
    const LinearWorkspaceRequirements& workspace) noexcept {
  std::uint64_t hash = UINT64_C(1469598103934665603);
  hash = mix_contract(hash, case_id::encode(algorithm));
  hash = mix_contract(hash, invocation.expected_identity.symbolic);
  hash = mix_contract(hash, invocation.expected_identity.hierarchy);
  hash = mix_contract(hash, invocation.expected_identity.numeric != 0U);
  hash = mix_contract(hash, invocation.expected_identity.workspace != 0U);
  hash = mix_contract(hash, invocation.expected_identity.fingerprint != 0U);
  hash = mix_contract(hash, op.collective_fingerprint);
  hash = mix_contract(hash, preconditioner.collective_fingerprint);
  hash = mix_contract(hash, static_cast<std::uint64_t>(op.operator_class));
  hash = mix_contract(
      hash, case_id::encode(preconditioner.preconditioner_class));
  hash = mix_contract(
      hash, static_cast<std::uint64_t>(preconditioner.status_scope));
  hash = mix_contract(
      hash, static_cast<std::uint64_t>(preconditioner.apply_lifecycle));
  hash = mix_contract(hash, double_bits(invocation.control.absolute_tolerance));
  hash = mix_contract(hash, double_bits(invocation.control.relative_tolerance));
  hash = mix_contract(hash, invocation.control.maximum_iterations);
  hash = mix_contract(hash, invocation.control.true_residual_interval);
  hash = mix_contract(hash, invocation.control.restart);
  hash = mix_contract(hash, invocation.control.maximum_norm);
  hash = mix_contract(hash, invocation.control.accept_iteration_limit);
  hash = mix_contract(hash, invocation.control.bounded_recurrence);
  hash = mix_contract(
      hash, invocation.convergence_audit == nullptr
                ? 0U
                : invocation.convergence_audit->certificate()
                      .collective_fingerprint);
  hash = mix_contract(hash, workspace.maximum_restart);
  hash = mix_contract(hash, workspace.reduction_capacity);
  hash = mix_contract(hash, static_cast<std::uint64_t>(workspace.reduction_mode));
  hash = mix_contract(hash, workspace.execution_revision);
  return hash == 0U ? PlanFingerprint{1U} : hash;
}

Status revise(SolverWorkspace& workspace, std::uint8_t slot,
              FieldView& view, Status pending) noexcept {
  const Status revised = workspace.revise_vector(slot);
  if (revised) {
    const FieldView refreshed = workspace.vector(slot, view.interior);
    if (refreshed.base == nullptr) {
      return {StatusCode::invalid_plan, kLinearSolveWorkspace};
    }
    view = refreshed;
  }
  return merge_status(pending, revised);
}

OperatorApplyStatus apply_operator(const LinearOperator& linear_operator,
                                   FieldView input, FieldView& output,
                                   std::uint8_t output_slot,
                                   SolverWorkspace& workspace,
                                   LinearSolveResult& result) noexcept {
  detail::LocalElapsedTimer timer(result.operator_nanoseconds);
  const Status applied = linear_operator.apply(input, output);
  ++result.operator_applies;
  if (!applied) {
    const LinearOperatorFailureProvenance provenance =
        linear_operator.failure_provenance();
    if (matching_collective_operator_failure(applied, provenance)) {
      result.lowest_failing_rank = provenance.lowest_failing_rank;
      return {applied, true};
    }
  }
  return {revise(workspace, output_slot, output, applied), false};
}

Status apply_preconditioner(LinearPreconditioner& preconditioner,
                            ConstFieldView input, FieldView& output,
                            std::uint8_t output_slot,
                            std::uint32_t iteration,
                            SolverWorkspace& workspace,
                            LinearSolveResult& result,
                            const LinearPreconditionerBatchTicket* ticket) noexcept {
  detail::LocalElapsedTimer timer(result.preconditioner_nanoseconds);
  const Status applied =
      ticket == nullptr
          ? preconditioner.apply(input, output, iteration)
          : preconditioner.apply_prepared(input, output, iteration, *ticket);
  ++result.preconditioner_applies;
  return revise(workspace, output_slot, output, applied);
}

void update_reduction_count(LinearSolveResult& result,
                            const ReductionEngine& reductions,
                            std::uint64_t initial_calls) noexcept {
  const std::uint64_t final_calls = reductions.counters().calls;
  const std::uint64_t total_calls =
      final_calls >= initial_calls ? final_calls - initial_calls : 0U;
  const std::uint64_t excluded_calls =
      result.recycle_reduction_calls <=
              std::numeric_limits<std::uint64_t>::max() -
                  result.recycle_capture_reduction_calls
          ? result.recycle_reduction_calls +
                result.recycle_capture_reduction_calls
          : total_calls;
  result.reduction_calls =
      total_calls >= excluded_calls
          ? total_calls - excluded_calls
          : 0U;
  result.lowest_failing_rank = reductions.lowest_failing_rank();
}

Status validate_iteration_account(const ResourceCounters* resources,
                                  std::uint32_t iterations) noexcept {
  if (resources == nullptr || iterations == 0U) {
    return {};
  }
  return iterations >
                 std::numeric_limits<std::uint64_t>::max() -
                     resources->linear_iterations
             ? Status{StatusCode::invalid_plan, kLinearSolveWorkspace}
             : Status{};
}

void publish_iteration_account(ResourceCounters* resources,
                               std::uint32_t iterations) noexcept {
  if (resources != nullptr) {
    resources->linear_iterations += iterations;
  }
}

Status collective_account(ResourceCounters* resources,
                          std::uint32_t iterations,
                          ReductionEngine& reductions) noexcept {
  const Status consensus = reductions.consensus(
      validate_iteration_account(resources, iterations));
  if (consensus) {
    publish_iteration_account(resources, iterations);
  }
  return consensus;
}

LinearSolveResult invalid_result(Status status,
                                 LinearTermination termination,
                                 ReductionEngine& reductions,
                                 std::uint64_t initial_calls) noexcept {
  LinearSolveResult result;
  result.status = status;
  result.termination = termination;
  update_reduction_count(result, reductions, initial_calls);
  return result;
}

Status validate_common(LinearAlgorithm algorithm,
                       const LinearOperator& linear_operator,
                       const LinearPreconditioner& preconditioner,
                       const LinearSolveInvocation& invocation,
                       const SolverWorkspace& workspace,
                       const ReductionEngine& reductions) noexcept {
  const LinearOperatorCertificate op = linear_operator.certificate();
  const LinearPreconditionerCertificate pc = preconditioner.certificate();
  const LinearWorkspaceRequirements& requirements = workspace.requirements();
  const FieldView workspace_vector = workspace.vector(
      0U, requirements.maximum_shape);
  const LinearSolveControl control = invocation.control;
  if (!case_id::known(algorithm) || !case_id::known(pc.preconditioner_class) ||
      !valid_scalar_view(invocation.rhs) ||
      !valid_scalar_view(invocation.solution) ||
      !same_shape(invocation.rhs.interior, invocation.solution.interior) ||
      views_overlap(invocation.rhs, invocation.solution) ||
      views_overlap(invocation.rhs, workspace_vector) ||
      views_overlap(invocation.solution, workspace_vector) ||
      workspace.overlaps_storage(invocation.rhs) ||
      workspace.overlaps_storage(invocation.solution) ||
      !valid_identity(invocation.expected_identity) ||
      invocation.expected_identity.workspace != workspace.fingerprint() ||
      !same_identity(op.identity, invocation.expected_identity) ||
      !same_identity(pc.identity, invocation.expected_identity) ||
      op.collective_fingerprint == 0U || pc.collective_fingerprint == 0U ||
      !valid_preconditioner_status_scope(pc.status_scope) ||
      !valid_preconditioner_apply_lifecycle(pc.apply_lifecycle) ||
      (pc.apply_lifecycle ==
           LinearPreconditionerApplyLifecycle::prepared_batch &&
       (algorithm != LinearAlgorithm::fgmres &&
        algorithm != LinearAlgorithm::bicgstab)) ||
      (pc.apply_lifecycle ==
           LinearPreconditionerApplyLifecycle::prepared_batch &&
       pc.status_scope != LinearPreconditionerStatusScope::collective) ||
      !same_shape(op.local_shape, invocation.rhs.interior) ||
      requirements.algorithm != algorithm ||
      (control.bounded_recurrence && (!control.maximum_norm || !control.accept_iteration_limit)) ||
      ((control.maximum_norm || control.accept_iteration_limit || control.bounded_recurrence) &&
       (algorithm != LinearAlgorithm::bicgstab || invocation.convergence_audit != nullptr)) ||
      !shape_contains(requirements.maximum_shape, invocation.rhs.interior) ||
      workspace.fingerprint() == 0U || reductions.capacity() == 0U ||
      reductions.capacity() < requirements.reduction_capacity ||
      reductions.mode() != requirements.reduction_mode ||
      !std::isfinite(control.absolute_tolerance) ||
      !std::isfinite(control.relative_tolerance) ||
      control.absolute_tolerance < 0.0 || control.relative_tolerance < 0.0 ||
      (control.absolute_tolerance == 0.0 &&
       control.relative_tolerance == 0.0) ||
      control.maximum_iterations == 0U ||
      control.true_residual_interval == 0U ||
      (invocation.convergence_audit != nullptr &&
       invocation.convergence_audit->certificate().collective_fingerprint ==
            0U)) {
    return {StatusCode::invalid_plan, kLinearSolvePlan};
  }
  if (algorithm == LinearAlgorithm::pcg) {
    if (control.restart != 0U || op.operator_class != LinearOperatorClass::spd ||
        pc.preconditioner_class != LinearPreconditionerClass::fixed_spd) {
      return {StatusCode::invalid_plan, kLinearSolvePlan};
    }
  } else if (algorithm == LinearAlgorithm::fgmres) {
    if (control.restart == 0U ||
        control.restart > requirements.maximum_restart) {
      return {StatusCode::invalid_plan, kLinearSolvePlan};
    }
  } else if (control.restart != 0U ||
             pc.preconditioner_class !=
                 LinearPreconditionerClass::fixed_general) {
    return {StatusCode::invalid_plan, kLinearSolvePlan};
  }
  return {};
}

Status prepare_solve(LinearAlgorithm algorithm,
                     const LinearOperator& linear_operator,
                     LinearPreconditioner& preconditioner,
                     const LinearSolveInvocation& invocation,
                     const SolverWorkspace& workspace,
                     ReductionEngine& reductions,
                     LinearPreconditionerStatusScope* status_scope,
                     LinearPreconditionerBatchTicket* batch_ticket,
                     LinearPreconditionerApplyLifecycle* apply_lifecycle, bool zero_start)
    noexcept {
  const LinearOperatorCertificate op = linear_operator.certificate();
  const LinearPreconditionerCertificate pc = preconditioner.certificate();
  if (status_scope != nullptr) {
    *status_scope = pc.status_scope;
  }
  if (apply_lifecycle != nullptr) {
    *apply_lifecycle = pc.apply_lifecycle;
  }
  const Status local_valid = validate_common(
      algorithm, linear_operator, preconditioner, invocation, workspace,
      reductions);
  auto contract = solve_contract_fingerprint(
      algorithm, op, pc, invocation, workspace.requirements());
  // The zero start omits a collective matrix application. Agree before
  // entering either sequence, with no extra reduction.
  if(zero_start) {
    contract=mix_contract(contract,UINT64_C(0x5a45524f53544152));
    if(!contract) contract=1;
  }
  // Agree on the callback contract before entering cold prepare.  This keeps
  // lifecycle mismatches and invalid values ahead of every callback while
  // retaining the existing two solve-preparation collectives.
  const Status contract_status = reductions.consensus_contract(contract);
  if (!contract_status) {
    return contract_status;
  }

  Status local = local_valid;
  if (local && pc.apply_lifecycle ==
                   LinearPreconditionerApplyLifecycle::prepared_batch) {
    if (batch_ticket == nullptr || (algorithm != LinearAlgorithm::fgmres &&
                                    algorithm != LinearAlgorithm::bicgstab)) {
      local = {StatusCode::invalid_plan, kLinearSolvePlan};
    } else {
      const bool bicgstab = algorithm == LinearAlgorithm::bicgstab;
      const std::size_t input_begin = bicgstab ? 3U : 1U;
      const std::size_t output_begin =
          bicgstab ? 5U
                   : static_cast<std::size_t>(invocation.control.restart) + 2U;
      const std::size_t slot_count =
          bicgstab ? 2U : static_cast<std::size_t>(invocation.control.restart);
      const std::size_t maximum_applications =
          bicgstab ? static_cast<std::size_t>(
                         invocation.control.maximum_iterations) *
                         2U
                   : invocation.control.maximum_iterations;
      if (slot_count == 0U || maximum_applications == 0U ||
          input_begin > std::numeric_limits<std::uint8_t>::max() ||
          output_begin > std::numeric_limits<std::uint8_t>::max() ||
          maximum_applications > std::numeric_limits<std::uint32_t>::max()) {
        local = {StatusCode::invalid_plan, kLinearSolveWorkspace};
      } else {
        const LinearPreconditionerBatchDescriptor descriptor{
            &workspace,
            invocation.rhs.interior,
            static_cast<std::uint8_t>(input_begin),
            static_cast<std::uint8_t>(output_begin),
            static_cast<std::uint8_t>(slot_count),
            static_cast<std::uint32_t>(maximum_applications)};
        *batch_ticket = {};
        local = preconditioner.prepare_batch(descriptor, *batch_ticket);
      }
    }
  }
  // Cold preparation is local/no-MPI and contributes to the second
  // solve-preparation collective; the contract collective above is what
  // prevents a lifecycle mismatch from entering any callback.
  const Status agreed = reductions.consensus(local);
  if (!agreed && batch_ticket != nullptr) {
    *batch_ticket = {};
  }
  return agreed;
}

Status publish_solution(ConstFieldView source, FieldView destination,
                        ResourceCounters* resources,
                        std::uint32_t iterations,
                        ReductionEngine& reductions) noexcept {
  const Status accounted =
      collective_account(resources, iterations, reductions);
  if (!accounted) {
    return accounted;
  }
  return copy_field(source, destination);
}

Status compute_true_residual(const LinearOperator& linear_operator,
                             ConstFieldView rhs, FieldView solution,
                             FieldView& residual, std::uint8_t residual_slot,
                             FieldView& operator_output,
                             std::uint8_t operator_slot,
                             SolverWorkspace& workspace,
                             ReductionEngine& reductions,
                             LinearSolveResult& result,
                             double& norm, bool maximum_norm) noexcept {
  const OperatorApplyStatus applied = apply_operator(
      linear_operator, solution, operator_output, operator_slot, workspace,
      result);
  if (applied.collective_failure) {
    return applied.status;
  }
  Status pending = applied.status;
  // The infinity norm is a max over precisely the values written here.
  // Preserve the checked collective, revision and failure path.
  const char* fuse=std::getenv("HF_P6_NORM");
  if (maximum_norm && fuse && fuse[0]=='1' && !fuse[1]) {
    double scale{},global{};
    const Status formed=form_bicgstab_intermediate(
        residual,rhs,as_const(operator_output),1.,scale);
    pending=revise(workspace,residual_slot,residual,merge_status(pending,formed));
    const auto checked=reductions.checked_max({&scale,1U},{&global,1U},pending);
    if(checked)norm=global;
    return checked;
  }
  const Status formed = axpby(residual, 1.0, rhs, -1.0,
                              as_const(operator_output));
  pending = revise(workspace, residual_slot, residual,
                   merge_status(pending, formed));
  return global_norm(reductions, as_const(residual), pending, norm, maximum_norm);
}

Status compute_true_residual_norm_in_place(
    const LinearOperator& linear_operator, ConstFieldView rhs,
    FieldView solution, FieldView& operator_output,
    std::uint8_t operator_slot, SolverWorkspace& workspace,
    ReductionEngine& reductions, LinearSolveResult& result,
    double& norm) noexcept {
  const OperatorApplyStatus applied = apply_operator(
      linear_operator, solution, operator_output, operator_slot, workspace,
      result);
  if (applied.collective_failure) {
    return applied.status;
  }
  Status pending = applied.status;
  const Status formed = axpby(operator_output, 1.0, rhs, -1.0,
                              as_const(operator_output));
  pending = revise(workspace, operator_slot, operator_output,
                   merge_status(pending, formed));
  return global_norm(reductions, as_const(operator_output), pending, norm);
}

double convergence_limit(const LinearSolveInvocation& invocation,
                         double rhs_norm, LinearSolveResult& result) noexcept {
  const double limit = std::max(invocation.control.absolute_tolerance,
                               invocation.control.relative_tolerance * rhs_norm);
  if (std::isfinite(limit)) {
    result.true_residual_criterion_valid = true;
    result.rhs_norm = rhs_norm;
    result.absolute_tolerance = invocation.control.absolute_tolerance;
    result.relative_tolerance = invocation.control.relative_tolerance;
    result.true_residual_limit = limit;
  }
  return limit;
}

Status audit_convergence(const LinearSolveInvocation& invocation,
                         ConstFieldView solution,
                         ConstFieldView true_residual,
                         ReductionEngine& reductions,
                         LinearSolveResult& result,
                         bool& accepted) noexcept {
  accepted = true;
  if (invocation.convergence_audit == nullptr) return {};
  if (result.convergence_audits ==
      std::numeric_limits<std::uint64_t>::max()) {
    return {StatusCode::invalid_plan, kLinearSolveConvergenceAudit};
  }
  LinearConvergenceAuditResult audit;
  const Status status = invocation.convergence_audit->evaluate(
      solution, true_residual, reductions, audit);
  if (!status) return status;
  const LinearConvergenceFailureProvenance& provenance =
      audit.failure_provenance;
  const bool valid_failure_provenance =
      !provenance.valid ||
      (!audit.accepted && audit.terminal_rejection &&
       provenance.global_index.x >= 0 && provenance.global_index.y >= 0 &&
       provenance.global_index.z >= 0 && provenance.owner_rank >= 0 &&
       provenance.pressure_activity <= 1U &&
       std::isfinite(provenance.predecessor_application_scale) &&
       provenance.predecessor_application_scale > 0.0 &&
       provenance.predecessor_application_scale <= 1.0 &&
       std::isfinite(provenance.predecessor_maximum_depletion) &&
       provenance.predecessor_maximum_depletion >= 0.0 &&
       std::isfinite(provenance.density) && provenance.density > 0.0 &&
       std::isfinite(provenance.psi) && provenance.psi >= 0.0 &&
       std::isfinite(provenance.raw_correction) &&
       std::isfinite(provenance.depletion) && provenance.depletion > 0.0 &&
       provenance.depletion == audit.maximum_depletion &&
       std::isfinite(provenance.bdf_storage) &&
       std::isfinite(provenance.flux_divergence) &&
       std::isfinite(provenance.reconstructed_rhs) &&
       std::isfinite(provenance.sealed_rhs) &&
       std::isfinite(provenance.rhs_absolute_mismatch) &&
       provenance.rhs_absolute_mismatch >= 0.0 &&
       std::isfinite(provenance.rhs_relative_mismatch) &&
       provenance.rhs_relative_mismatch >= 0.0);
  if (!std::isfinite(audit.metric) || audit.metric < 0.0 ||
      !std::isfinite(audit.limit) || !(audit.limit > 0.0) ||
      !std::isfinite(audit.application_scale) ||
      !(audit.application_scale > 0.0) || audit.application_scale > 1.0 ||
      !std::isfinite(audit.unscaled_metric) || audit.unscaled_metric < 0.0 ||
      !std::isfinite(audit.maximum_depletion) ||
      audit.maximum_depletion < 0.0 ||
      !std::isfinite(audit.operator_parity_error) ||
      audit.operator_parity_error < 0.0 ||
      !valid_failure_provenance ||
      (audit.accepted && audit.terminal_rejection) ||
      audit.accepted != (audit.metric <= audit.limit)) {
    return {StatusCode::invalid_plan, kLinearSolveConvergenceAudit};
  }
  ++result.convergence_audits;
  result.final_convergence_metric = audit.metric;
  result.convergence_limit = audit.limit;
  result.convergence_application_scale = audit.application_scale;
  result.convergence_unscaled_metric = audit.unscaled_metric;
  result.convergence_maximum_depletion = audit.maximum_depletion;
  result.convergence_operator_parity_error = audit.operator_parity_error;
  if (provenance.valid)
    result.convergence_failure_provenance = provenance;
  accepted = audit.accepted;
  if (!accepted) {
    if (result.convergence_rejections ==
        std::numeric_limits<std::uint64_t>::max()) {
      return {StatusCode::invalid_plan, kLinearSolveConvergenceAudit};
    }
    ++result.convergence_rejections;
  }
  if (audit.terminal_rejection) {
    return {StatusCode::rejected_step, kLinearSolveConvergenceAudit};
  }
  return {};
}

LinearSolveResult finish_failure(LinearSolveResult result, Status status,
                                 LinearTermination termination,
                                 ResourceCounters* resources,
                                 ReductionEngine& reductions,
                                 std::uint64_t initial_calls) noexcept {
  result.status = status;
  result.termination = termination;
  const int original_failing_rank =
      result.lowest_failing_rank >= 0
          ? result.lowest_failing_rank
          : reductions.lowest_failing_rank();
  if (resources != nullptr && result.iterations != 0U) {
    const Status accounted = collective_account(
        resources, result.iterations, reductions);
    if (!accounted) {
      result.status = accounted;
      result.termination = LinearTermination::invalid_plan;
    }
  }
  update_reduction_count(result, reductions, initial_calls);
  if (original_failing_rank >= 0) {
    result.lowest_failing_rank = original_failing_rank;
  }
  return result;
}

LinearSolveResult finish_success(LinearSolveResult result,
                                 ConstFieldView solution,
                                 const LinearSolveInvocation& invocation,
                                 ResourceCounters* resources,
                                 ReductionEngine& reductions,
                                 std::uint64_t initial_calls) noexcept {
  const Status published = publish_solution(solution, invocation.solution,
                                            resources, result.iterations,
                                            reductions);
  if (!published) {
    return finish_failure(result, published, LinearTermination::invalid_plan,
                          nullptr, reductions, initial_calls);
  }
  result.status = {};
  result.termination = LinearTermination::converged;
  update_reduction_count(result, reductions, initial_calls);
  return result;
}

}  // namespace hundun::krylov
