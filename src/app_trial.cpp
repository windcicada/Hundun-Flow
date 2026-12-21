// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow_trial_detail.hpp"
#include "app_advance_detail.hpp"

namespace hundun {

using plan_detail::convective_cfl_acceptance_status;
using plan_detail::development_options;
using plan_detail::kProductBinding;
using plan_detail::kProductConvectiveCfl;
using plan_detail::kProductInput;
using plan_detail::product_collective_status;

namespace plan_detail {

Status convective_cfl_acceptance_status(TimeControlKind control,
                                        double outward_max,
                                        double limit) noexcept {
  if (!std::isfinite(outward_max) || outward_max < 0.0 ||
      !std::isfinite(limit) || !(limit > 0.0) ||
      (control != TimeControlKind::fixed &&
       control != TimeControlKind::adaptive_flow &&
       control != TimeControlKind::adaptive_acoustic))
    return {StatusCode::invalid_plan, kProductConvectiveCfl};
  constexpr double kCflRoundoffSlack =
      64.0 * std::numeric_limits<double>::epsilon();
  if (outward_max <= limit * (1.0 + kCflRoundoffSlack)) return {};
  return control == TimeControlKind::fixed
             ? Status{StatusCode::invalid_case, kProductConvectiveCfl}
             : Status{StatusCode::rejected_step, kProductConvectiveCfl};
}

}  // namespace plan_detail

Status ProductDriver::Impl::try_step(
    const StepTime& step, PisoAttemptReport& report,
    PreparedAttemptFinish& prepared) noexcept {
  // Only the original early exits stop the sequence. Other failures still
  // visit their collective gates before the attempt is reviewed.
  Trial trial{*this, step, report, prepared};
  if (!trial.begin_fields()) return trial.status;
  if (!trial.prepare_sources()) return trial.status;
  trial.advance_fields();
  trial.predict_thermo();
  if (!trial.refresh_thermo()) return trial.status;
  trial.predict_momentum();
  trial.prepare_coupling();
  if (trial.cold_method) return trial.advance_cn();
  trial.correct_pressure();
  return trial.finish_pressure();
}

namespace {
DriverResourceReport resource_difference(DriverResourceReport after,
                                         DriverResourceReport before) noexcept {
  DriverResourceReport result;
  const auto difference = [](std::uint64_t newer,
                             std::uint64_t older) noexcept {
    return newer >= older ? newer - older : UINT64_MAX;
  };
  result.structured_exchanges = difference(
      after.structured_exchanges, before.structured_exchanges);
  result.structured_control_collectives =
      difference(after.structured_control_collectives,
                 before.structured_control_collectives);
  result.structured_wait_nanoseconds = difference(after.structured_wait_nanoseconds, before.structured_wait_nanoseconds);
  result.structured_control_nanoseconds = difference(after.structured_control_nanoseconds, before.structured_control_nanoseconds);
  result.ibm_control_collectives =
      difference(after.ibm_control_collectives, before.ibm_control_collectives);
  result.structured_messages = difference(
      after.structured_messages, before.structured_messages);
  result.structured_bytes =
      difference(after.structured_bytes, before.structured_bytes);
  result.ibm_exchanges = difference(after.ibm_exchanges, before.ibm_exchanges);
  result.ibm_messages = difference(after.ibm_messages, before.ibm_messages);
  result.ibm_bytes = difference(after.ibm_bytes, before.ibm_bytes);
  result.reduction_collectives = difference(
      after.reduction_collectives, before.reduction_collectives);
  result.reduction_nanoseconds = difference(
      after.reduction_nanoseconds, before.reduction_nanoseconds);
  result.reduction_logical_bytes = difference(
      after.reduction_logical_bytes, before.reduction_logical_bytes);
  result.reduction_tree_messages = difference(
      after.reduction_tree_messages, before.reduction_tree_messages);
  result.mg_blocking_collectives = difference(
      after.mg_blocking_collectives, before.mg_blocking_collectives);
  result.mg_collective_logical_bytes = difference(
      after.mg_collective_logical_bytes,
      before.mg_collective_logical_bytes);
  result.linear_iterations =
      difference(after.linear_iterations, before.linear_iterations);
  result.exact_numeric_refills = difference(
      after.exact_numeric_refills, before.exact_numeric_refills);
  result.hierarchy_rebuilds = difference(
      after.hierarchy_rebuilds, before.hierarchy_rebuilds);
  result.preconditioner_applications = difference(
      after.preconditioner_applications,
      before.preconditioner_applications);
  return result;
}
}  // namespace

Status ProductDriver::constrain_convective_time_limit(
    LocalTimeLimits& limits) noexcept {
  if (implementation_ == nullptr || !implementation_->initialized ||
      implementation_->time.has_active_proposal()) {
    return {StatusCode::invalid_plan, kProductInput};
  }
  // The caller's limits remain additional upper bounds.  For adaptive runs,
  // derive the convective bound from the last committed rho/phi, using the
  // same outward-mass-flow definition as the provisional and final audits.
  // Fixed-dt scientific cases do not enter this scan or change their dt.
  CompiledCasePlan::Impl& product = *implementation_->plan.implementation_;
  if (product.time.spec().control != TimeControlKind::fixed) {
    ConstFieldView density;
    ConstFaceFluxView flux;
    const StateLayers& layers = product.layers;
    Status local =
        layers.view(StateRole::accepted_n, product.fields.rho, density);
    if (local)
      local = implementation_->final_flux_writer.committed(product.final_flux,
                                                           flux);
    const auto region = product.topology.has_value()
                            ? product.topology->region()
                            : Span<const std::uint8_t>{};
    const Int3 cells = product.patch.cells;
    const auto wx = product.geometry.x().widths();
    const auto wy = product.geometry.y().widths();
    const auto wz = product.geometry.z().widths();
    double maximum_rate = 0.0;
    std::size_t flat = 0U;
    constexpr std::array<std::uint8_t, 6U> active{{1U, 1U, 1U, 1U, 1U, 1U}};
    for (std::int32_t z = 0; z < cells.z && local; ++z)
      for (std::int32_t y = 0; y < cells.y && local; ++y)
        for (std::int32_t x = 0; x < cells.x; ++x, ++flat) {
          if (region.data != nullptr &&
              region.data[flat] == static_cast<std::uint8_t>(RegionFlag::solid))
            continue;
          const Int3 cell{x, y, z};
          const double volume = wx.data[product.patch.begin.x + x] *
                                wy.data[product.patch.begin.y + y] *
                                wz.data[product.patch.begin.z + z];
          const std::array<double, 6U> faces{
              {flux.x.unchecked(cell), flux.x.unchecked({x + 1, y, z}),
               flux.y.unchecked(cell), flux.y.unchecked({x, y + 1, z}),
               flux.z.unchecked(cell), flux.z.unchecked({x, y, z + 1})}};
          detail::CellConvectiveCflResult cfl;
          if (detail::evaluate_cell_convective_cfl(
                  density.unchecked(cell, 0U), volume, faces, active, 1.0,
                  cfl) != detail::CellConvectiveCflStatus::success) {
            local = {StatusCode::numerical_failure, kProductConvectiveCfl};
            break;
          }
          maximum_rate = std::max(maximum_rate, selected_cfl(
              product.time.spec().convective_cfl_definition,cfl.out,cfl.directional_max));
        }
    local = product.reductions.consensus(local);
    if (!local) return local;
    // Each rank returns dt/target inside the configured deadband, or 1/rate
    // outside it. The global minimum therefore retains dt exactly when the
    // global maximum CFL lies in the band, including nonuniform rank loads.
    if (maximum_rate > 0.0)
      limits.convective = std::min(limits.convective,
          product.time.convective_scale(maximum_rate,
              implementation_->time.last_accepted_dt()));
  }
  return {};
}

Status ProductDriver::advance(LocalTimeLimits limits,
                              DriverStepReport& report,
                              DriverAttemptObserver observer) noexcept {
  report = {};
  if (implementation_ == nullptr || !implementation_->initialized ||
      implementation_->time.has_active_proposal()) {
    const Status status{StatusCode::invalid_plan, kProductInput};
    report.failure = status;
    report.completion.outcome = report.completion.stop_reason = status;
    return status;
  }
  DriverStepReport candidate;
  if (implementation_->coupled_schur.has_value())
    candidate.pressure_energy_performance.owned_payload_bytes =
        implementation_->coupled_schur->owned_payload_bytes();
  if (implementation_->pressure_direction_history)
    candidate.pressure_energy_performance.owned_payload_bytes +=
        implementation_->pressure_direction_history->owned_payload_bytes();
  implementation_->cell_trace.count = implementation_->cell_trace.dropped = 0U;
  candidate.accepted_step = implementation_->time.accepted_step();
  candidate.accepted_time = implementation_->time.time();
  std::uint64_t predictor_blocking_collectives = 0U;
  const DriverResourceReport resources_before =
      implementation_->resource_snapshot();
  StepTime proposal;
  // Library callers can change the environment between accepted steps.
  // Reject drift collectively before a solver reads a changed kernel flag.
  Status status = product_collective_status(implementation_->communicator,
      implementation_->plan.implementation_->development_mask == development_options() &&
      implementation_->plan.implementation_->pdf_start_step == detail::pdf_start_step()
          ? Status{} : Status{StatusCode::invalid_plan, kProductInput});
  if (status)
    status = implementation_->time.propose(implementation_->communicator, limits,
                                            proposal, &candidate.initial_time_proposal);
  if (!status) {
    // No numerical attempt took place. Publish the rejected proposal outcome
    // instead of leaving a reused report describing the previous success.
    candidate.failure = status;
    candidate.completion.outcome = candidate.completion.stop_reason = status;
    candidate.resources = resource_difference(
        implementation_->resource_snapshot(), resources_before);
    report = candidate;
    return status;
  }
  Status last_attempt_status;
  StepAttemptFailure previous_observed_failure;
  std::uint32_t scalar_sweep = 0U;
  while (status) {
    if (scalar_sweep == 0U) ++candidate.attempts;
    implementation_->scalar_coupling_sweep = ++scalar_sweep;
    candidate.proposal = proposal;
    if (observer.notify)
      observer.notify(observer.context,
          {proposal, candidate.attempts, scalar_sweep, previous_observed_failure});
    PisoAttemptReport attempt_report;
    PreparedAttemptFinish prepared_attempt;
    const Status attempt_status =
        implementation_->try_step(proposal, attempt_report, prepared_attempt);
    implementation_->accumulate_stage_timings(candidate);
    last_attempt_status = attempt_status;
    if (!attempt_status)
      previous_observed_failure = {attempt_status, implementation_->attempt_stage,
                                   candidate.attempts, proposal.dt};
    candidate.effective_bdf = implementation_->effective_bdf;
    candidate.thermophysical_predictor_calls =
        implementation_->thermophysical_predictor_calls;
    candidate.temporal_method_fallback =
        implementation_->temporal_method_fallback;
    candidate.piso = attempt_report;
    candidate.thermophysical_predictor =
        implementation_->predictor_diagnostics;
    candidate.pressure_energy_globalization =
        implementation_->pressure_energy_globalization;
    const auto& remap_work = implementation_->scalar_remap_report;
    detail::record_work(candidate, attempt_status, scalar_sweep,
        {remap_work.target_species_evaluated, remap_work.provisional_target_species,
         remap_work.accelerated_coupling_guess, remap_work.initial_species_residual,
         remap_work.iterations}, implementation_->final_audit_nanoseconds);
    candidate.momentum_predictor_limiter =
        implementation_->momentum_predictor_limiter;
    candidate.momentum_predictor_solve =
        implementation_->momentum_predictor_solve;
    candidate.terminal_equations = implementation_->terminal_equations;
    if (implementation_->trace_window.count != 0U)
      candidate.cell_trace = implementation_->cell_trace;
    candidate.conservation = implementation_->conservation;
    if (implementation_->scalar_remap.has_value()) {
      auto& scalar = candidate.scalar_transport;
      const auto& remap = implementation_->scalar_remap_report;
      scalar.active = true;
      scalar.owned_payload_bytes =
          implementation_->scalar_remap->owned_payload_bytes();
      ++scalar.coupling_sweeps;
      if (remap.provisional_target_species)
        ++scalar.provisional_coupling_sweeps;
      scalar.remap_iterations += remap.iterations;
      scalar.remap_nanoseconds += implementation_->scalar_remap_nanoseconds;
      scalar.final_species_residual = remap.initial_species_residual;
      scalar.final_remap_residual = remap.residual;
      scalar.final_remap_convergence_residual = remap.convergence_residual;
      scalar.mass_pairing_residual = remap.mass_pairing_residual;
    }
    const std::uint64_t predictor_calls =
        implementation_->predictor_diagnostics.blocking_collectives;
    predictor_blocking_collectives =
        predictor_calls > UINT64_MAX - predictor_blocking_collectives
            ? UINT64_MAX
            : predictor_blocking_collectives + predictor_calls;
    if (attempt_status.code == StatusCode::rejected_step &&
        attempt_status.detail == detail::ScalarMassRemap::kRecouple &&
        prepared_attempt.valid() &&
        prepared_attempt.decision() == AttemptFinishDecision::reject &&
        scalar_sweep < detail::ScalarMassRemap::maximum_coupling_sweeps) {
      if (implementation_->pressure_direction_history)
        implementation_->pressure_direction_history->observe_coupling_residual(
            implementation_->scalar_remap_report.initial_species_residual);
      implementation_->species_coupling_forcing.observe(
          implementation_->scalar_remap_report.initial_species_residual);
      implementation_->discard_step(prepared_attempt);
      continue;
    }
    if (!attempt_status) {
      candidate.failed_stage = implementation_->attempt_stage;
      candidate.failure = attempt_status;
      const StepAttemptFailure failure{attempt_status,
                                       implementation_->attempt_stage,
                                       candidate.attempts, proposal.dt};
      if (candidate.completion.first_failure.attempt == 0U)
        candidate.completion.first_failure = failure;
      candidate.completion.last_failure = failure;
      if (!candidate.numerical_failure.valid &&
          implementation_->numerical_failure.valid) {
        candidate.numerical_failure = implementation_->numerical_failure;
      }
    }
    if (!prepared_attempt.valid()) {
      candidate.completion.outcome = candidate.completion.stop_reason =
          attempt_status;
      candidate.resources = resource_difference(
          implementation_->resource_snapshot(), resources_before);
      candidate.resources.predictor_blocking_collectives =
          predictor_blocking_collectives;
      report = candidate;
      return attempt_status;
    }
    StepTime next;
    PreparedTimeFinish prepared_time;
    const auto review = detail::review_step(implementation_->communicator,
        implementation_->time, proposal, attempt_status, prepared_attempt, prepared_time);
    const Status time_prepare = review.status;
    if (!time_prepare) {
      implementation_->discard_step(prepared_attempt);
      candidate.resources = resource_difference(
          implementation_->resource_snapshot(), resources_before);
      candidate.resources.predictor_blocking_collectives =
          predictor_blocking_collectives;
      candidate.completion.stop_reason = time_prepare;
      candidate.completion.outcome =
          time_prepare.code == StatusCode::rejected_step && !last_attempt_status
              ? last_attempt_status
              : time_prepare;
      report = candidate;
      return candidate.completion.outcome;
    }

    if (review.action == detail::StepAction::accept) {
      implementation_->commit_step(prepared_attempt, prepared_time);
      candidate.piso = attempt_report;
      candidate.accepted_step = implementation_->time.accepted_step();
      candidate.accepted_time = implementation_->time.time();
      candidate.resources = resource_difference(
          implementation_->resource_snapshot(), resources_before);
      candidate.resources.predictor_blocking_collectives =
          predictor_blocking_collectives;
      candidate.accepted = true;
      report = candidate;
      return {};
    }

    implementation_->discard_step(prepared_attempt);
    if (review.action == detail::StepAction::fatal) {
      const Status finish = prepared_time.outcome();
      // The attempt transaction and every attempt-local side cache have
      // already been rolled back.  Retire the fatal time proposal as the
      // final no-fail cleanup step so a later advance starts a fresh BE
      // recovery proposal instead of remaining permanently active.
      implementation_->time.commit_fatal(prepared_time);
      candidate.resources = resource_difference(
          implementation_->resource_snapshot(), resources_before);
      candidate.resources.predictor_blocking_collectives =
          predictor_blocking_collectives;
      candidate.completion.stop_reason = finish;
      candidate.completion.outcome =
          finish.code == StatusCode::rejected_step && !last_attempt_status
              ? last_attempt_status
              : finish;
      report = candidate;
      return candidate.completion.outcome;
    }

    assert(review.action == detail::StepAction::retry);
    if (review.action != detail::StepAction::retry) {
      candidate.completion.outcome = candidate.completion.stop_reason =
          Status{StatusCode::invalid_plan, kProductBinding};
      report = candidate;
      return candidate.completion.outcome;
    }
    implementation_->time.commit_retry(prepared_time, next);
    if (candidate.numerical_failure.valid) {
      candidate.numerical_failure.retry_proposed = true;
      candidate.numerical_failure.dt_after = next.dt;
      candidate.numerical_failure.method_after = next.bdf;
      candidate.numerical_failure.origin_after = next.origin;
    }
    proposal = next;
    scalar_sweep = 0U;
  }
  candidate.completion.outcome = candidate.completion.stop_reason = status;
  report = candidate;
  return status;
}

}  // namespace hundun
