// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "linsys_krylov_detail.hpp"

namespace hundun {

using namespace krylov;

LinearSolveResult solve_fgmres(const LinearOperator& linear_operator,
                               LinearPreconditioner& preconditioner,
                               const LinearSolveInvocation& invocation,
                               SolverWorkspace& workspace,
                               ReductionEngine& reductions,
                               ResourceCounters* resources,
                               FgmresRecoveryObservation*
                                   recovery_observation) noexcept {
  if (recovery_observation != nullptr) *recovery_observation = {};
  const std::uint64_t initial_calls = reductions.counters().calls;
  LinearPreconditionerStatusScope preconditioner_status_scope{
      LinearPreconditionerStatusScope::rank_local};
  LinearPreconditionerApplyLifecycle preconditioner_apply_lifecycle{
      LinearPreconditionerApplyLifecycle::per_call_checked};
  LinearPreconditionerBatchTicket batch_ticket{};
  const Status prepared = prepare_solve(LinearAlgorithm::fgmres,
                                        linear_operator, preconditioner,
                                        invocation, workspace, reductions,
                                        &preconditioner_status_scope,
                                        &batch_ticket,
                                        &preconditioner_apply_lifecycle);
  if (!prepared) {
    return invalid_result(prepared, LinearTermination::invalid_plan,
                          reductions, initial_calls);
  }
  if (recovery_observation != nullptr) recovery_observation->available = true;
  const bool prepared_batch =
      preconditioner_apply_lifecycle ==
      LinearPreconditionerApplyLifecycle::prepared_batch;
  LinearSolveResult result;
  const Int3 shape = invocation.rhs.interior;
  const std::uint32_t restart = invocation.control.restart;
  const std::uint8_t x_slot = 0U;
  const std::uint8_t v_begin = 1U;
  const std::uint8_t z_begin =
      static_cast<std::uint8_t>(v_begin + restart + 1U);
  const std::uint8_t ax_slot =
      static_cast<std::uint8_t>(2U * restart + 2U);
  FieldView x = workspace.vector(x_slot, shape);
  FieldView ax = workspace.vector(ax_slot, shape);

  double rhs_norm = 0.0;
  Status status = global_norm(reductions, invocation.rhs, {}, rhs_norm);
  if (!status) {
    return finish_failure(result, status, LinearTermination::non_finite,
                          resources, reductions, initial_calls);
  }
  const double tolerance = convergence_limit(invocation, rhs_norm, result);
  if (rhs_norm == 0.0) {
    fill_field(x, 0.0);
    status = revise(workspace, x_slot, x);
    status = reductions.consensus(status);
    if (!status) {
      return finish_failure(result, status, LinearTermination::invalid_plan,
                            nullptr, reductions, initial_calls);
    }
    FieldView zero_residual = workspace.vector(v_begin, shape);
    fill_field(zero_residual, 0.0);
    status = revise(workspace, v_begin, zero_residual);
    status = reductions.consensus(status);
    bool audit_accepted = false;
    if (status)
      status = audit_convergence(invocation, as_const(x),
                                 as_const(zero_residual), reductions, result,
                                 audit_accepted);
    if (!status || !audit_accepted) {
      return finish_failure(
          result,
          status ? Status{StatusCode::rejected_step,
                          kLinearSolveConvergenceAudit}
                 : status,
          LinearTermination::convergence_audit_failure, resources,
          reductions, initial_calls);
    }
    const bool consume_projection = workspace.recycle_projection_pending();
    workspace.recycle_skip_projection(&result);
    if (consume_projection) {
      status = reductions.consensus({});
      if (!status) {
        return finish_failure(result, status,
                              LinearTermination::invalid_plan, nullptr,
                              reductions, initial_calls);
      }
    }
    status = collective_account(resources, 0U, reductions);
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
    update_reduction_count(result, reductions, initial_calls);
    return result;
  }
  status = revise(workspace, x_slot, x,
                  copy_field(invocation.solution, x));
  status = reductions.consensus(status);
  if (!status) {
    return finish_failure(result, status, LinearTermination::invalid_plan,
                          resources, reductions, initial_calls);
  }
  FieldView v0 = workspace.vector(v_begin, shape);
  if (recovery_observation != nullptr)
    ++recovery_observation->initial_residual_applies;
  status = compute_true_residual(linear_operator, invocation.rhs, x, v0,
                                 v_begin, ax, ax_slot, workspace, reductions,
                                 result, result.initial_true_residual);
  if (!status) {
    return finish_failure(result, status, LinearTermination::operator_failure,
                          resources, reductions, initial_calls);
  }
  Status initial_guess_selection_status;
  const bool reset_initial_guess =
      workspace.recycle_initial_guess_guard_active() &&
      result.initial_true_residual > rhs_norm;
  if (reset_initial_guess) {
    initial_guess_selection_status =
        reset_to_zero_initial_guess(invocation.rhs, x, v0);
    initial_guess_selection_status = revise(
        workspace, x_slot, x, initial_guess_selection_status);
    initial_guess_selection_status = revise(
        workspace, v_begin, v0, initial_guess_selection_status);
    result.initial_true_residual = rhs_norm;
  }
  result.final_true_residual = result.initial_true_residual;
  result.recursive_residual = result.initial_true_residual;
  if (!std::isfinite(tolerance)) {
    if (reset_initial_guess) {
      const Status selected =
          reductions.consensus(initial_guess_selection_status);
      if (!selected) {
        return finish_failure(result, selected,
                              LinearTermination::invalid_plan, resources,
                              reductions, initial_calls);
      }
    }
    return finish_failure(
        result, {StatusCode::numerical_failure, kLinearSolveNonFinite},
        LinearTermination::non_finite, resources, reductions, initial_calls);
  }
  bool convergence_audit_deferred = false;
  if (result.initial_true_residual <= tolerance) {
    if (reset_initial_guess) {
      status = reductions.consensus(initial_guess_selection_status);
      initial_guess_selection_status = {};
      if (!status) {
        return finish_failure(result, status,
                              LinearTermination::invalid_plan, resources,
                              reductions, initial_calls);
      }
    }
    const bool consume_projection = workspace.recycle_projection_pending();
    workspace.recycle_skip_projection(&result);
    if (consume_projection) {
      status = reductions.consensus({});
      if (!status) {
        return finish_failure(result, status,
                              LinearTermination::invalid_plan, resources,
                              reductions, initial_calls);
      }
    }
    bool audit_accepted = false;
    status = audit_convergence(invocation, as_const(x), as_const(v0),
                               reductions, result, audit_accepted);
    if (!status) {
      return finish_failure(
          result, status, LinearTermination::convergence_audit_failure,
          resources, reductions, initial_calls);
    }
    if (audit_accepted) {
      return finish_success(result, as_const(x), invocation, resources,
                            reductions, initial_calls);
    }
    if (result.initial_true_residual == 0.0) {
      return finish_failure(
          result,
          {StatusCode::rejected_step, kLinearSolveConvergenceAudit},
          LinearTermination::convergence_audit_failure, resources,
          reductions, initial_calls);
    }
    convergence_audit_deferred = true;
  }

  auto apply_recycle_projection = [&](FieldView& current_x,
                                      FieldView& current_residual,
                                      double baseline_residual) noexcept
      -> Status {
    if (!workspace.recycle_projection_pending()) return {};
    const std::uint64_t projection_reduction_begin =
        reductions.counters().calls;
    const std::size_t offered = workspace.recycle_correction_count();
    std::uint64_t operator_applies = 0U;
    std::size_t retained = 0U;
    bool projection_attempted = offered != 0U;
    bool projection_accepted = false;
    double projected_residual = 0.0;
    auto finish_projection = [&](Status pending) noexcept {
      const std::uint64_t final_calls = reductions.counters().calls;
      const std::uint64_t reduction_calls =
          final_calls >= projection_reduction_begin
              ? final_calls - projection_reduction_begin
              : 0U;
      workspace.recycle_set_projection_result(
          result, offered, static_cast<std::uint64_t>(retained),
          operator_applies, reduction_calls, projection_attempted,
          projection_accepted, projected_residual);
      const int projection_failure_rank =
          result.lowest_failing_rank >= 0
              ? result.lowest_failing_rank
              : reductions.lowest_failing_rank();
      workspace.recycle_skip_projection();
      // Projection ownership is single-use on every rank, including failure
      // and fallback.  Seal that state transition collectively without
      // counting it as checked numerical work.  Preserve the provenance from
      // the packet/operator that actually failed before this final agreement
      // can overwrite ReductionEngine's last-failure slot.
      const Status consumed = reductions.consensus(pending);
      if (projection_failure_rank >= 0) {
        result.lowest_failing_rank = projection_failure_rank;
      }
      return consumed;
    };

    if (offered == 0U) return finish_projection({});

    std::array<FieldView, kLinearRecycleMaximumDirections> images{};
    std::array<FieldView, kLinearRecycleMaximumDirections> directions{};
    std::array<std::uint8_t, kLinearRecycleMaximumDirections> image_slots{};
    std::array<double, kLinearRecycleMaximumDirections> pre_qr_norms{};
    std::array<std::size_t, kLinearRecycleMaximumDirections>
        retained_indices{};
    LinearSolveResult projection_operator_result{};
    double maximum_pre_qr_norm = 0.0;
    for (std::size_t index = 0U; index < offered; ++index) {
      directions[index] = workspace.recycle_correction_storage(index, shape);
      if (directions[index].base == nullptr) {
        return finish_projection(
            {StatusCode::invalid_plan, kLinearSolveWorkspace});
      }
    }
    for (std::size_t index = 0U; index < offered; ++index) {
      image_slots[index] =
          static_cast<std::uint8_t>(v_begin + 1U + index);
      images[index] = workspace.vector(image_slots[index], shape);
      bool aliases_direction = false;
      for (std::size_t direction = 0U; direction < offered; ++direction) {
        aliases_direction =
            detail::field_views_overlap(as_const(directions[direction]),
                                        as_const(images[index])) ||
            aliases_direction;
      }
      if (aliases_direction) {
        image_slots[index] = workspace.recycle_snapshot_slot();
        images[index] = workspace.recycle_snapshot(shape);
      }
      bool disjoint = images[index].base != nullptr;
      for (std::size_t direction = 0U; direction < offered; ++direction) {
        disjoint =
            !detail::field_views_overlap(as_const(directions[direction]),
                                         as_const(images[index])) &&
            disjoint;
      }
      for (std::size_t prior = 0U; prior < index; ++prior) {
        disjoint =
            !detail::field_views_overlap(as_const(images[prior]),
                                         as_const(images[index])) &&
            disjoint;
      }
      if (!disjoint) {
        return finish_projection(
            {StatusCode::invalid_plan, kLinearSolveWorkspace});
      }
      const OperatorApplyStatus applied = apply_operator(
          linear_operator, directions[index], images[index],
          image_slots[index], workspace, projection_operator_result);
      ++operator_applies;
      if (applied.collective_failure) {
        result.lowest_failing_rank =
            projection_operator_result.lowest_failing_rank;
        return finish_projection(applied.status);
      }
      const Status norm_status = global_norm(
          reductions, as_const(images[index]), applied.status,
          pre_qr_norms[index]);
      if (!norm_status) return finish_projection(norm_status);
      maximum_pre_qr_norm =
          std::max(maximum_pre_qr_norm, pre_qr_norms[index]);
    }

    if (!(maximum_pre_qr_norm > 0.0) ||
        !std::isfinite(maximum_pre_qr_norm)) {
      return finish_projection({});
    }
    const double rank_threshold =
        64.0 * std::numeric_limits<double>::epsilon() *
        maximum_pre_qr_norm;
    for (std::size_t index = 0U; index < offered; ++index) {
      if (!(pre_qr_norms[index] > rank_threshold)) continue;

      double image_norm = 0.0;
      if (retained != 0U) {
        Status orthogonalization_status{};
        for (std::size_t pass = 0U; pass < 2U; ++pass) {
          std::array<double, kLinearRecycleMaximumDirections> local_dots{};
          std::array<double, kLinearRecycleMaximumDirections> global_dots{};
          Status arithmetic{};
          for (std::size_t prior = 0U; prior < retained; ++prior) {
            const std::size_t prior_index = retained_indices[prior];
            double local = 0.0;
            arithmetic = merge_status(
                arithmetic,
                local_dot(as_const(images[prior_index]),
                          as_const(images[index]), local));
            local_dots[prior] = local;
          }
          const Status reduced = reductions.checked_sum(
              {local_dots.data(), retained}, {global_dots.data(), retained},
              merge_status(orthogonalization_status, arithmetic));
          if (!reduced) return finish_projection(reduced);
          orthogonalization_status = {};
          for (std::size_t prior = 0U; prior < retained; ++prior) {
            const std::size_t prior_index = retained_indices[prior];
            const double coefficient = global_dots[prior];
            if (!std::isfinite(coefficient)) {
              orthogonalization_status = merge_status(
                  orthogonalization_status,
                  {StatusCode::numerical_failure, kLinearSolveNonFinite});
              continue;
            }
            orthogonalization_status = merge_status(
                orthogonalization_status,
                add_scaled(images[index], -coefficient,
                           as_const(images[prior_index])));
            orthogonalization_status = merge_status(
                orthogonalization_status,
                add_scaled(directions[index], -coefficient,
                           as_const(directions[prior_index])));
          }
          orthogonalization_status = merge_status(
              orthogonalization_status,
              workspace.revise_vector(image_slots[index]));
          orthogonalization_status = merge_status(
              orthogonalization_status,
              workspace.revise_vector(
                  workspace.recycle_correction_logical_slot(index)));
        }
        const Status norm_status = global_norm(
            reductions, as_const(images[index]), orthogonalization_status,
            image_norm);
        if (!norm_status) return finish_projection(norm_status);
      } else {
        // No prior retained image means neither CGS pass has changed this
        // current A2*d image.  Reuse the bit-identical checked pre-QR norm
        // instead of repeating its max/sum packets.
        image_norm = pre_qr_norms[index];
      }
      if (!(image_norm > rank_threshold) || !std::isfinite(image_norm)) {
        continue;
      }
      const double inverse_norm = 1.0 / image_norm;
      Status normalized = scale_copy(images[index], as_const(images[index]),
                                     inverse_norm);
      normalized = merge_status(
          normalized,
          scale_copy(directions[index], as_const(directions[index]),
                     inverse_norm));
      normalized = merge_status(
          normalized, workspace.revise_vector(image_slots[index]));
      normalized = merge_status(
          normalized,
          workspace.revise_vector(
              workspace.recycle_correction_logical_slot(index)));
      normalized = reductions.consensus(normalized);
      if (!normalized) return finish_projection(normalized);
      retained_indices[retained] = index;
      ++retained;
    }

    if (retained == 0U) return finish_projection({});

    std::array<double, kLinearRecycleMaximumDirections> local_alpha{};
    std::array<double, kLinearRecycleMaximumDirections> global_alpha{};
    Status alpha_arithmetic{};
    for (std::size_t index = 0U; index < retained; ++index) {
      const std::size_t retained_index = retained_indices[index];
      double local = 0.0;
      alpha_arithmetic = merge_status(
          alpha_arithmetic,
          local_dot(as_const(images[retained_index]),
                    as_const(current_residual), local));
      local_alpha[index] = local;
    }
    Status alpha_status = reductions.checked_sum(
        {local_alpha.data(), retained}, {global_alpha.data(), retained},
        alpha_arithmetic);
    if (!alpha_status) return finish_projection(alpha_status);

    FieldView candidate = workspace.recycle_snapshot(shape);
    if (candidate.base == nullptr ||
        detail::field_views_overlap(as_const(candidate),
                                    as_const(current_residual))) {
      return finish_projection(
          {StatusCode::invalid_plan, kLinearSolveWorkspace});
    }
    Status candidate_status = copy_field(as_const(current_x), candidate);
    for (std::size_t index = 0U; index < retained; ++index) {
      const std::size_t retained_index = retained_indices[index];
      if (!std::isfinite(global_alpha[index])) {
        candidate_status = merge_status(
            candidate_status,
            {StatusCode::numerical_failure, kLinearSolveNonFinite});
      } else {
        candidate_status = merge_status(
            candidate_status,
            add_scaled(candidate, global_alpha[index],
                       as_const(directions[retained_index])));
      }
    }
    candidate_status = revise(workspace, workspace.recycle_snapshot_slot(),
                              candidate, candidate_status);
    candidate_status = reductions.consensus(candidate_status);
    if (!candidate_status) return finish_projection(candidate_status);

    FieldView candidate_operator = workspace.vector(ax_slot, shape);
    const OperatorApplyStatus operator_apply = apply_operator(
        linear_operator, candidate, candidate_operator, ax_slot, workspace,
        projection_operator_result);
    ++operator_applies;
    if (operator_apply.collective_failure) {
      result.lowest_failing_rank =
          projection_operator_result.lowest_failing_rank;
      return finish_projection(operator_apply.status);
    }
    Status residual_status = axpby(
        candidate_operator, 1.0, invocation.rhs, -1.0,
        as_const(candidate_operator));
    Status operator_status =
        merge_status(operator_apply.status, residual_status);
    operator_status = revise(workspace, ax_slot, candidate_operator,
                             operator_status);
    double candidate_norm = 0.0;
    operator_status = global_norm(reductions, as_const(candidate_operator),
                                  operator_status, candidate_norm);
    if (!operator_status) return finish_projection(operator_status);
    projected_residual = candidate_norm;
    if (std::isfinite(candidate_norm) && candidate_norm < baseline_residual) {
      Status admitted = copy_field(as_const(candidate), current_x);
      admitted = revise(workspace, x_slot, current_x, admitted);
      admitted = merge_status(
          admitted, copy_field(as_const(candidate_operator), current_residual));
      admitted = revise(workspace, v_begin, current_residual, admitted);
      admitted = reductions.consensus(admitted);
      if (!admitted) return finish_projection(admitted);
      result.final_true_residual = candidate_norm;
      result.recursive_residual = candidate_norm;
      projection_accepted = true;
    }
    return finish_projection({});
  };

  auto publish_recycle_cycle = [&](ConstFieldView solution) noexcept
      -> Status {
    if (!workspace.recycle_capture_active()) return {};
    const Status published =
        workspace.recycle_capture_cycle_publish(solution, reductions);
    if (published) {
      result.recycle_cycle_corrections =
          workspace.recycle_capture_cycle_corrections();
      result.recycle_capture_vector_passes =
          workspace.recycle_capture_vector_passes();
      result.recycle_capture_cycle_attempts =
          workspace.recycle_capture_cycle_attempts();
      result.recycle_capture_reduction_calls =
          workspace.recycle_capture_reduction_calls();
      result.recycle_capture_blocking_operations =
          workspace.recycle_capture_blocking_operations();
    }
    return published;
  };

  if (workspace.recycle_projection_pending()) {
    status = apply_recycle_projection(x, v0, result.final_true_residual);
    if (!status) {
      return finish_failure(
          result, status,
          status.detail == kLinearSolveNonFinite
              ? LinearTermination::non_finite
              : LinearTermination::operator_failure,
          resources, reductions, initial_calls);
    }
    if (result.recycle_projection_accepted &&
        result.final_true_residual <= tolerance) {
      bool audit_accepted = false;
      status = audit_convergence(invocation, as_const(x), as_const(v0),
                                 reductions, result, audit_accepted);
      if (!status) {
        return finish_failure(
            result, status, LinearTermination::convergence_audit_failure,
            resources, reductions, initial_calls);
      }
      if (audit_accepted) {
        return finish_success(result, as_const(x), invocation, resources,
                              reductions, initial_calls);
      }
      if (result.final_true_residual == 0.0) {
        return finish_failure(
            result,
            {StatusCode::rejected_step, kLinearSolveConvergenceAudit},
            LinearTermination::convergence_audit_failure, resources,
            reductions, initial_calls);
      }
      convergence_audit_deferred = true;
    }
  }

  if (workspace.recycle_initial_guess_guard_only()) {
    status = reductions.consensus(initial_guess_selection_status);
    initial_guess_selection_status = {};
    if (!status) {
      return finish_failure(result, status, LinearTermination::invalid_plan,
                            resources, reductions, initial_calls);
    }
  }

  const std::size_t rows = static_cast<std::size_t>(restart) + 1U;
  const std::size_t h_size = rows * static_cast<std::size_t>(restart);
  Span<double> h = workspace.scalars(0U, h_size);
  Span<double> cosine = workspace.scalars(h_size, restart);
  Span<double> sine = workspace.scalars(h_size + restart, restart);
  Span<double> g = workspace.scalars(h_size + 2U * restart, rows);
  Span<double> y = workspace.scalars(h_size + 2U * restart + rows,
                                     restart);
  Span<double> scratch = workspace.scalars(
      h_size + 3U * restart + rows, rows);
  if (h.data == nullptr || cosine.data == nullptr || sine.data == nullptr ||
      g.data == nullptr || y.data == nullptr || scratch.data == nullptr) {
    return finish_failure(
        result, {StatusCode::invalid_plan, kLinearSolveWorkspace},
        LinearTermination::invalid_plan, resources, reductions, initial_calls);
  }

  while (result.iterations < invocation.control.maximum_iterations) {
    if (workspace.recycle_capture_active()) {
      status = workspace.recycle_capture_cycle_start(
          as_const(x), reductions, initial_guess_selection_status);
      initial_guess_selection_status = {};
      if (!status) {
        return finish_failure(
            result, status,
            status.detail == kLinearSolveNonFinite
                ? LinearTermination::non_finite
                : LinearTermination::invalid_plan,
            resources, reductions, initial_calls);
      }
    }
    const double beta = result.final_true_residual;
    status = revise(workspace, v_begin, v0,
                    scale_copy(v0, as_const(v0), 1.0 / beta));
    status = reductions.consensus(status);
    if (!status) {
      return finish_failure(result, status, LinearTermination::non_finite,
                            resources, reductions, initial_calls);
    }
    for (std::size_t index = 0U; index < rows; ++index) {
      g.data[index] = 0.0;
    }
    g.data[0] = beta;
    bool restarted = false;
    // These fixed arrays are bound once per Arnoldi cycle and reused by the
    // two orthogonalization updates.  Only [0, dot_count) is read; leaving
    // the remaining capacity untouched avoids a full-capacity stack clear in
    // every column while retaining the validated uint8_t upper bound.
    std::array<ConstFieldView, kMaximumFgmresBasisUpdateCount> basis_views;
    std::array<double, kMaximumFgmresBasisUpdateCount> basis_scales;

    for (std::uint32_t column = 0U;
         column < restart &&
         result.iterations < invocation.control.maximum_iterations;
         ++column) {
      FieldView v = workspace.vector(
          static_cast<std::uint8_t>(v_begin + column), shape);
      const std::uint8_t z_slot =
          static_cast<std::uint8_t>(z_begin + column);
      FieldView z = workspace.vector(z_slot, shape);
      Status callback = apply_preconditioner(
          preconditioner, as_const(v), z, z_slot, result.iterations,
          workspace, result, prepared_batch ? &batch_ticket : nullptr);
      const Status preconditioner_consensus =
          preconditioner_status_scope ==
                  LinearPreconditionerStatusScope::collective
              ? callback
              : reductions.consensus(callback);
      if (!preconditioner_consensus) {
        return finish_failure(result, preconditioner_consensus,
                              LinearTermination::preconditioner_failure,
                              resources, reductions, initial_calls);
      }
      if (recovery_observation != nullptr)
        ++recovery_observation->arnoldi_applies;
      const OperatorApplyStatus operator_apply = apply_operator(
          linear_operator, z, ax, ax_slot, workspace, result);
      if (operator_apply.collective_failure) {
        return finish_failure(result, operator_apply.status,
                              LinearTermination::operator_failure, resources,
                              reductions, initial_calls);
      }
      callback = merge_status(
          operator_apply.status,
          revise(workspace, ax_slot, ax,
                 add_scaled(ax, -kSingleReductionFgmresShift,
                            as_const(v))));
      const std::size_t dot_count = static_cast<std::size_t>(column) + 1U;
      Status arithmetic{};
      {
        detail::LocalElapsedTimer timer(result.arnoldi_dot_nanoseconds);
        for (std::uint32_t row = 0U; row <= column; ++row)
          basis_views[row] = as_const(workspace.vector(
              static_cast<std::uint8_t>(v_begin + row), shape));
        arithmetic = local_multidot(basis_views.data(), dot_count, as_const(ax),
                                    scratch.data);
      }
      callback = merge_status(callback, arithmetic);
      double* const column_h =
          h.data + static_cast<std::size_t>(column) * rows;
      Status reduced;
      {
        detail::LocalElapsedTimer timer(result.arnoldi_reduce_nanoseconds);
        reduced = reductions.checked_sum(
            {scratch.data, dot_count + 1U},
            {column_h, dot_count + 1U}, callback);
      }
      if (!reduced) {
        return finish_failure(
            result, reduced,
            reduced.detail == kLinearSolveNonFinite
                ? LinearTermination::non_finite
                : LinearTermination::operator_failure,
            resources, reductions, initial_calls);
      }
      const double bar_norm = column_h[dot_count];
      double t = 0.0;
      double next_norm = 0.0;
      for (std::uint32_t row = 0U; row <= column; ++row) {
        const FieldView basis = workspace.vector(
            static_cast<std::uint8_t>(v_begin + row), shape);
        basis_views[row] = as_const(basis);
        basis_scales[row] = -column_h[row];
      }
      status = single_reduction_fgmres_norm(
          column_h, dot_count, bar_norm, t, next_norm);
      const bool unsafe_recurrence =
          !status && status.detail == kLinearSolveBreakdown;
      if (!status && !unsafe_recurrence) {
        return finish_failure(result, status, LinearTermination::non_finite,
                              resources, reductions, initial_calls);
      }

      if (recovery_observation != nullptr && unsafe_recurrence)
        ++recovery_observation->unsafe_norms;

      if (unsafe_recurrence && column != 0U) {
        if (recovery_observation != nullptr)
          ++recovery_observation->discarded_columns;
        ++result.iterations;
        const std::size_t valid_basis_count =
            static_cast<std::size_t>(column);
        for (std::size_t reverse = valid_basis_count; reverse > 0U;
             --reverse) {
          const std::size_t row = reverse - 1U;
          double value = g.data[row];
          for (std::size_t upper = row + 1U; upper < valid_basis_count;
               ++upper) {
            value -= h.data[upper * rows + row] * y.data[upper];
          }
          const double divisor = h.data[row * rows + row];
          if (divisor == 0.0 || !std::isfinite(divisor)) {
            return finish_failure(
                result, {StatusCode::numerical_failure, kLinearSolveBreakdown},
                LinearTermination::breakdown, resources, reductions,
                initial_calls);
          }
          y.data[row] = value / divisor;
          if (!std::isfinite(y.data[row])) {
            return finish_failure(
                result, {StatusCode::numerical_failure, kLinearSolveNonFinite},
                LinearTermination::non_finite, resources, reductions,
                initial_calls);
          }
        }
        status = {};
        for (std::size_t basis = 0U; basis < valid_basis_count; ++basis) {
          FieldView prior_z = workspace.vector(
              static_cast<std::uint8_t>(z_begin + basis), shape);
          status = merge_status(
              status, add_scaled(x, y.data[basis], as_const(prior_z)));
        }
        status = revise(workspace, x_slot, x, status);
        v0 = workspace.vector(v_begin, shape);
        ax = workspace.vector(ax_slot, shape);
        if (recovery_observation != nullptr)
          ++recovery_observation->unsafe_residual_applies;
        status = compute_true_residual(
            linear_operator, invocation.rhs, x, v0, v_begin, ax, ax_slot,
            workspace, reductions, result, result.final_true_residual);
        if (!status) {
          return finish_failure(result, status,
                                LinearTermination::operator_failure,
                                resources, reductions, initial_calls);
        }
        status = publish_recycle_cycle(as_const(x));
        if (!status) {
          return finish_failure(
              result, status,
              status.detail == kLinearSolveNonFinite
                  ? LinearTermination::non_finite
                  : LinearTermination::invalid_plan,
              resources, reductions, initial_calls);
        }
        result.recursive_residual = result.final_true_residual;
        if (result.final_true_residual <= tolerance) {
          bool audit_accepted = false;
          status = audit_convergence(invocation, as_const(x), as_const(v0),
                                     reductions, result, audit_accepted);
          if (!status) {
            return finish_failure(
                result, status,
                LinearTermination::convergence_audit_failure, resources,
                reductions, initial_calls);
          }
          if (audit_accepted) {
            return finish_success(result, as_const(x), invocation, resources,
                                  reductions, initial_calls);
          }
          if (result.final_true_residual == 0.0) {
            return finish_failure(
                result,
                {StatusCode::rejected_step, kLinearSolveConvergenceAudit},
                LinearTermination::convergence_audit_failure, resources,
                reductions, initial_calls);
          }
          convergence_audit_deferred = true;
        }
        if (result.iterations == invocation.control.maximum_iterations) {
          return finish_failure(
              result, {StatusCode::rejected_step, kLinearSolveBreakdown},
              LinearTermination::maximum_iterations, resources, reductions,
              initial_calls);
        }
        if (result.norm_breakdown_restarts ==
            std::numeric_limits<std::uint64_t>::max()) {
          return finish_failure(
              result, {StatusCode::invalid_plan, kLinearSolveWorkspace},
              LinearTermination::invalid_plan, resources, reductions,
              initial_calls);
        }
        ++result.norm_breakdown_restarts;
        if (recovery_observation != nullptr)
          ++recovery_observation->unsafe_restarts;
        std::fill(h.data, h.data + h_size, 0.0);
        std::fill(cosine.data, cosine.data + restart, 0.0);
        std::fill(sine.data, sine.data + restart, 0.0);
        std::fill(g.data, g.data + rows, 0.0);
        std::fill(y.data, y.data + restart, 0.0);
        restarted = true;
        break;
      }

      bool explicitly_orthogonalized = false;
      if (unsafe_recurrence || next_norm == 0.0) {
        if (recovery_observation != nullptr)
          ++recovery_observation->explicit_reorthogonalizations;
        // The rearranged squared norm can become non-positive through
        // cancellation even when the Arnoldi residual is nonzero.  Form that
        // residual from the current operator vector and projections, apply a
        // second batched orthogonalization pass, then measure it stably
        // without repeating A/M application.
        Status recovery = add_scaled_basis(
            ax, basis_views.data(), basis_scales.data(), dot_count);
        recovery = revise(workspace, ax_slot, ax, recovery);
        Status correction_arithmetic{};
        for (std::uint32_t row = 0U; row <= column; ++row) {
          correction_arithmetic = merge_status(
              correction_arithmetic,
              local_dot(basis_views[row], as_const(ax), scratch.data[row]));
        }
        recovery = reductions.checked_sum(
            {scratch.data, dot_count}, {y.data, dot_count},
            merge_status(recovery, correction_arithmetic));
        if (!recovery) {
          return finish_failure(
              result, recovery,
              recovery.detail == kLinearSolveNonFinite
                  ? LinearTermination::non_finite
                  : LinearTermination::invalid_plan,
              resources, reductions, initial_calls);
        }
        Status correction_update{};
        for (std::uint32_t row = 0U; row <= column; ++row) {
          column_h[row] += y.data[row];
          if (!std::isfinite(column_h[row])) {
            correction_update = merge_status(
                correction_update,
                {StatusCode::numerical_failure, kLinearSolveNonFinite});
          }
          basis_scales[row] = -y.data[row];
        }
        correction_update = merge_status(
            correction_update,
            add_scaled_basis(ax, basis_views.data(), basis_scales.data(),
                             dot_count));
        recovery = revise(workspace, ax_slot, ax, correction_update);
        double explicit_norm = 0.0;
        recovery = global_norm(reductions, as_const(ax), recovery,
                               explicit_norm);
        if (!recovery) {
          return finish_failure(
              result, recovery,
              recovery.detail == kLinearSolveNonFinite
                  ? LinearTermination::non_finite
                  : LinearTermination::invalid_plan,
              resources, reductions, initial_calls);
        }
        next_norm = explicit_norm;
        explicitly_orthogonalized = true;
      }
      column_h[column] += kSingleReductionFgmresShift;
      if (!std::isfinite(column_h[column])) {
        return finish_failure(
            result, {StatusCode::numerical_failure, kLinearSolveNonFinite},
            LinearTermination::non_finite, resources, reductions,
            initial_calls);
      }
      column_h[column + 1U] = next_norm;

      for (std::uint32_t row = 0U; row < column; ++row) {
        double& upper =
            h.data[static_cast<std::size_t>(column) * rows + row];
        double& lower =
            h.data[static_cast<std::size_t>(column) * rows + row + 1U];
        const double rotated = cosine.data[row] * upper +
                               sine.data[row] * lower;
        lower = -sine.data[row] * upper + cosine.data[row] * lower;
        upper = rotated;
      }
      double& diagonal =
          h.data[static_cast<std::size_t>(column) * rows + column];
      double& subdiagonal =
          h.data[static_cast<std::size_t>(column) * rows + column + 1U];
      const double rotation_norm = std::hypot(diagonal, subdiagonal);
      if (!(rotation_norm > 0.0) || !std::isfinite(rotation_norm)) {
        return finish_failure(
            result, {StatusCode::numerical_failure, kLinearSolveBreakdown},
            LinearTermination::breakdown, resources, reductions,
            initial_calls);
      }
      cosine.data[column] = diagonal / rotation_norm;
      sine.data[column] = subdiagonal / rotation_norm;
      diagonal = rotation_norm;
      subdiagonal = 0.0;
      g.data[column + 1U] = -sine.data[column] * g.data[column];
      g.data[column] = cosine.data[column] * g.data[column];
      result.recursive_residual = std::abs(g.data[column + 1U]);
      ++result.iterations;

      const bool happy_breakdown = next_norm == 0.0;
      const bool cycle_end = happy_breakdown ||
                             column + 1U == restart ||
                             result.iterations ==
                                 invocation.control.maximum_iterations;
      const bool verify = happy_breakdown ||
                          (!convergence_audit_deferred &&
                           result.recursive_residual <= tolerance) ||
                          result.iterations %
                                  invocation.control.true_residual_interval ==
                              0U ||
                          cycle_end;
      if (!cycle_end) {
        Status basis_update_status{};
        if (!explicitly_orthogonalized) {
          detail::LocalElapsedTimer timer(result.arnoldi_update_nanoseconds);
          basis_update_status = add_scaled_basis(
              ax, basis_views.data(), basis_scales.data(), dot_count);
          basis_update_status =
              revise(workspace, ax_slot, ax, basis_update_status);
        }
        FieldView next = workspace.vector(
            static_cast<std::uint8_t>(v_begin + column + 1U), shape);
        status = revise(workspace,
                        static_cast<std::uint8_t>(v_begin + column + 1U), next,
                        scale_copy(next, as_const(ax), 1.0 / next_norm));
        status = merge_status(status, basis_update_status);
        status = reductions.consensus(status);
        if (!status) {
          return finish_failure(result, status, LinearTermination::non_finite,
                                resources, reductions, initial_calls);
        }
      }
      if (!verify) {
        continue;
      }

      const std::size_t basis_count = static_cast<std::size_t>(column) + 1U;
      for (std::size_t reverse = basis_count; reverse > 0U; --reverse) {
        const std::size_t row = reverse - 1U;
        double value = g.data[row];
        for (std::size_t upper = row + 1U; upper < basis_count; ++upper) {
          value -= h.data[upper * rows + row] * y.data[upper];
        }
        const double divisor = h.data[row * rows + row];
        if (divisor == 0.0 || !std::isfinite(divisor)) {
          return finish_failure(
              result, {StatusCode::numerical_failure, kLinearSolveBreakdown},
              LinearTermination::breakdown, resources, reductions,
              initial_calls);
        }
        y.data[row] = value / divisor;
        if (!std::isfinite(y.data[row])) {
          return finish_failure(
              result, {StatusCode::numerical_failure, kLinearSolveNonFinite},
              LinearTermination::non_finite, resources, reductions,
              initial_calls);
        }
      }
      if (!cycle_end) {
        // A true-residual audit must not silently shorten the configured
        // Arnoldi cycle.  The final basis slot is still unused before the
        // cycle end, so form and audit the candidate there while preserving
        // x, V, and Z for the next column.
        const std::uint8_t trial_slot =
            static_cast<std::uint8_t>(v_begin + restart);
        FieldView trial = workspace.vector(trial_slot, shape);
        status = copy_field(as_const(x), trial);
        for (std::size_t basis = 0U; basis < basis_count; ++basis) {
          FieldView z = workspace.vector(
              static_cast<std::uint8_t>(z_begin + basis), shape);
          basis_views[basis] = as_const(z);
          basis_scales[basis] = y.data[basis];
        }
        status = merge_status(
            status,
            add_scaled_basis(trial, basis_views.data(), basis_scales.data(),
                             basis_count));
        status = revise(workspace, trial_slot, trial, status);
        ax = workspace.vector(ax_slot, shape);
        double audited_residual = 0.0;
        if (recovery_observation != nullptr)
          ++recovery_observation->interior_residual_applies;
        status = compute_true_residual_norm_in_place(
            linear_operator, invocation.rhs, trial, ax, ax_slot, workspace,
            reductions, result, audited_residual);
        if (!status) {
          return finish_failure(result, status,
                                LinearTermination::operator_failure,
                                resources, reductions, initial_calls);
        }
        result.final_true_residual = audited_residual;
        if (audited_residual <= tolerance) {
          bool audit_accepted = false;
          status = audit_convergence(invocation, as_const(trial),
                                     as_const(ax), reductions, result,
                                     audit_accepted);
          if (!status) {
            return finish_failure(
                result, status,
                LinearTermination::convergence_audit_failure, resources,
                reductions, initial_calls);
          }
          if (audit_accepted) {
            status = publish_recycle_cycle(as_const(trial));
            if (!status) {
              return finish_failure(
                  result, status,
                  status.detail == kLinearSolveNonFinite
                      ? LinearTermination::non_finite
                      : LinearTermination::invalid_plan,
                  resources, reductions, initial_calls);
            }
            return finish_success(result, as_const(trial), invocation,
                                  resources, reductions, initial_calls);
          }
          if (audited_residual == 0.0) {
            return finish_failure(
                result,
                {StatusCode::rejected_step, kLinearSolveConvergenceAudit},
                LinearTermination::convergence_audit_failure, resources,
                reductions, initial_calls);
          }
          convergence_audit_deferred = true;
        }
        continue;
      }

      status = {};
      for (std::size_t basis = 0U; basis < basis_count; ++basis) {
        FieldView z = workspace.vector(
            static_cast<std::uint8_t>(z_begin + basis), shape);
        basis_views[basis] = as_const(z);
        basis_scales[basis] = y.data[basis];
      }
      status = add_scaled_basis(x, basis_views.data(), basis_scales.data(),
                                basis_count);
      status = revise(workspace, x_slot, x, status);
      v0 = workspace.vector(v_begin, shape);
      ax = workspace.vector(ax_slot, shape);
      if (recovery_observation != nullptr)
        ++recovery_observation->cycle_residual_applies;
      status = compute_true_residual(
          linear_operator, invocation.rhs, x, v0, v_begin, ax, ax_slot,
          workspace, reductions, result, result.final_true_residual);
      if (!status) {
        return finish_failure(result, status,
                              LinearTermination::operator_failure, resources,
                              reductions, initial_calls);
      }
      status = publish_recycle_cycle(as_const(x));
      if (!status) {
        return finish_failure(
            result, status,
            status.detail == kLinearSolveNonFinite
                ? LinearTermination::non_finite
                : LinearTermination::invalid_plan,
            resources, reductions, initial_calls);
      }
      result.recursive_residual = result.final_true_residual;
      if (result.final_true_residual <= tolerance) {
        bool audit_accepted = false;
        status = audit_convergence(invocation, as_const(x), as_const(v0),
                                   reductions, result, audit_accepted);
        if (!status) {
          return finish_failure(
              result, status,
              LinearTermination::convergence_audit_failure, resources,
              reductions, initial_calls);
        }
        if (audit_accepted) {
          return finish_success(result, as_const(x), invocation, resources,
                                reductions, initial_calls);
        }
        if (result.final_true_residual == 0.0) {
          return finish_failure(
              result,
              {StatusCode::rejected_step, kLinearSolveConvergenceAudit},
              LinearTermination::convergence_audit_failure, resources,
              reductions, initial_calls);
        }
        convergence_audit_deferred = true;
      }
      if (result.iterations == invocation.control.maximum_iterations) {
        return finish_failure(
            result, {StatusCode::rejected_step, kLinearSolveBreakdown},
            LinearTermination::maximum_iterations, resources, reductions,
            initial_calls);
      }
      if (happy_breakdown) {
        const double progress_guard =
            64.0 * std::numeric_limits<double>::epsilon() *
            std::max(beta, tolerance);
        if (!(result.final_true_residual + progress_guard < beta)) {
          return finish_failure(
              result, {StatusCode::numerical_failure, kLinearSolveBreakdown},
              LinearTermination::breakdown, resources, reductions,
              initial_calls);
        }
        if (result.norm_breakdown_restarts ==
            std::numeric_limits<std::uint64_t>::max()) {
          return finish_failure(
              result, {StatusCode::invalid_plan, kLinearSolveWorkspace},
              LinearTermination::invalid_plan, resources, reductions,
              initial_calls);
        }
        ++result.norm_breakdown_restarts;
        if (recovery_observation != nullptr)
          ++recovery_observation->happy_restarts;
      } else if (recovery_observation != nullptr) {
        ++recovery_observation->length_restarts;
      }
      restarted = true;
      break;
    }
    if (!restarted) {
      break;
    }
  }
  return finish_failure(result,
                        {StatusCode::rejected_step, kLinearSolveBreakdown},
                        LinearTermination::maximum_iterations, resources,
                        reductions, initial_calls);
}

}  // namespace hundun
