// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "core_step_detail.hpp"

namespace hundun::v04::detail {

Status review_attempt(MPI_Comm communicator, AttemptTransaction& transaction,
                      Status local, PreparedAttemptFinish& attempt) noexcept {
  const Status status = transaction.collective_prepare(communicator, local, attempt);
  return status ? attempt.outcome() : status;
}

StepReview review_step(MPI_Comm communicator, TimeControllerState& time,
                       const StepTime& proposal, Status outcome,
                       const PreparedAttemptFinish& attempt,
                       PreparedTimeFinish& clock) noexcept {
  const Status status = time.prepare_finish(communicator, proposal, outcome, clock);
  if (!status) return {status, StepAction::fatal};
  switch (clock.decision()) {
    case TimeFinishDecision::accept:
      if (outcome && attempt.decision() == AttemptFinishDecision::accept)
        return {{}, StepAction::accept};
      break;
    case TimeFinishDecision::retry:
      if (!outcome && attempt.decision() == AttemptFinishDecision::reject)
        return {{}, StepAction::retry};
      break;
    case TimeFinishDecision::fatal:
      return {{}, StepAction::fatal};
  }
  return {{}, StepAction::conflict};
}

void record_work(DriverStepReport& candidate, Status attempt_status,
                 std::uint32_t scalar_sweep, const SweepWork& sweep,
                 const std::array<std::uint64_t, 3U>& audit_ns) noexcept {
  auto& perf = candidate.pressure_energy_performance;
  const auto& observed = candidate.pressure_energy_globalization;
  const auto& work = observed.work;
  perf.candidate.baseline_evaluations += work.baseline_evaluations;
  perf.candidate.extrapolation_evaluations += work.extrapolation_evaluations;
  perf.candidate.ladder_evaluations += work.ladder_evaluations;
  perf.candidate.incomplete_evaluations += work.incomplete_evaluations;
  perf.candidate.rejected_extrapolations += work.rejected_extrapolations;
  perf.candidate.local_evaluation_nanoseconds += work.local_evaluation_nanoseconds;
  for (std::size_t i = 0U; i < work.local_phase_nanoseconds.size(); ++i)
    perf.candidate.local_phase_nanoseconds[i] += work.local_phase_nanoseconds[i];
  for (std::size_t i = 0U; i < 3U; ++i)
    perf.solve_nanoseconds[i] += observed.local_solve_nanoseconds[i];
  for (std::size_t i = 0U; i < observed.solve_observation_count; ++i) {
    const auto& solve = observed.solve_observations[i];
    const auto kind = static_cast<std::size_t>(solve.kind);
    perf.calls_by_kind[kind] += solve.invoked ? 1U : 0U;
    for (std::size_t phase = 0U; phase < 3U; ++phase)
      perf.nanoseconds_by_kind[kind][phase] += solve.local_nanoseconds[phase];
    if (perf.loop_count == perf.loops.size()) { ++perf.dropped_loops; continue; }
    auto& loop = perf.loops[perf.loop_count++];
    loop.attempt = candidate.attempts;
    loop.scalar_coupling_sweep = scalar_sweep;
    loop.target_species_evaluated = sweep.target_species_evaluated;
    loop.provisional_species_guess =
        sweep.provisional_target_species;
    loop.accelerated_species_guess =
        sweep.accelerated_coupling_guess;
    loop.initial_species_residual = sweep.initial_species_residual;
    loop.scalar_remap_iterations = sweep.iterations;
    loop.dt = candidate.proposal.dt;
    loop.attempt_status = attempt_status;
    loop.solve = solve;
    if (solve.refinement == 0U && solve.corrector >= 1U && solve.corrector <= candidate.piso.pressure_solve_calls)
      loop.linear = candidate.piso.pressure[solve.corrector - 1U];
    for (std::size_t j = 0U; j < candidate.piso.pressure_energy_refinement_solve_calls; ++j)
      if (candidate.piso.pressure_energy_refinement[j].ordinal == solve.refinement && solve.refinement != 0U)
        loop.linear = candidate.piso.pressure_energy_refinement[j].solve;
    for (std::size_t j = 0U; j < observed.trajectory_count; ++j)
      if (observed.trajectory[j].corrector == solve.corrector &&
          observed.trajectory[j].refinement_iteration == solve.refinement)
        loop.globalization = observed.trajectory[j];
  }
  for (std::size_t i = 0U; i < 3U; ++i)
    perf.final_audit_nanoseconds[i] += audit_ns[i];
  const auto add_krylov = [&](const LinearSolveResult& solve) {
    const std::array<std::uint64_t, 5U> ns{solve.operator_nanoseconds,
        solve.preconditioner_nanoseconds, solve.arnoldi_dot_nanoseconds,
        solve.arnoldi_reduce_nanoseconds, solve.arnoldi_update_nanoseconds};
    for (std::size_t i = 0U; i < ns.size(); ++i) perf.krylov_nanoseconds[i] += ns[i];
  };
  for (std::size_t i = 0U; i < candidate.piso.pressure_solve_calls; ++i)
    add_krylov(candidate.piso.pressure[i]);
  for (std::size_t i = 0U; i < candidate.piso.pressure_energy_refinement_solve_calls; ++i)
    add_krylov(candidate.piso.pressure_energy_refinement[i].solve);
}

}  // namespace hundun::v04::detail
