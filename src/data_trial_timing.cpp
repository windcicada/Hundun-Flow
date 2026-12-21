// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "data_driver_detail.hpp"

namespace hundun {

using plan_detail::kProductCommunication;
using plan_detail::kProductInput;

void ProductDriver::Impl::reset_stage_timings(StageId stage) noexcept {
  attempt_timings = {};
  cn_phase_nanoseconds = {};
  physics_nanoseconds = {};
  attempt_timing_count = 0U;
  timed_stage = stage;
  timed_stage_begin = std::chrono::steady_clock::now();
}

void ProductDriver::Impl::begin_timed_stage(StageId stage) noexcept {
  const auto now = std::chrono::steady_clock::now();
  if (timed_stage != 0U &&
      attempt_timing_count < attempt_timings.size()) {
    attempt_timings[attempt_timing_count++] = {
        timed_stage,
        static_cast<std::uint64_t>(
            std::chrono::duration_cast<std::chrono::nanoseconds>(
                now - timed_stage_begin)
                .count())};
  }
  timed_stage = stage;
  timed_stage_begin = now;
}

void ProductDriver::Impl::finish_stage_timings() noexcept {
  if (timed_stage == 0U) return;
  begin_timed_stage(0U);
}

void ProductDriver::Impl::accumulate_stage_timings(
    DriverStepReport& report) const noexcept {
  for (std::size_t i = 0; i < cn_phase_nanoseconds.size(); ++i) {
    auto& total = report.cn_phase_nanoseconds[i];
    const auto value = cn_phase_nanoseconds[i];
    total = value > UINT64_MAX - total ? UINT64_MAX : total + value;
  }
  for (std::size_t i = 0; i < physics_nanoseconds.size(); ++i) {
    auto& total = report.physics_nanoseconds[i];
    const auto value = physics_nanoseconds[i];
    total = value > UINT64_MAX - total ? UINT64_MAX : total + value;
  }
  for (std::size_t source = 0U; source < attempt_timing_count; ++source) {
    const DriverStageTiming timing = attempt_timings[source];
    std::size_t target = 0U;
    while (target < report.stage_timing_count &&
           report.stage_timings[target].stage != timing.stage)
      ++target;
    if (target == report.stage_timing_count) {
      if (target == report.stage_timings.size()) continue;
      report.stage_timings[target].stage = timing.stage;
      ++report.stage_timing_count;
    }
    std::uint64_t& accumulated = report.stage_timings[target].nanoseconds;
    accumulated = timing.nanoseconds > UINT64_MAX - accumulated
                      ? UINT64_MAX
                      : accumulated + timing.nanoseconds;
  }
}

DriverResourceReport ProductDriver::Impl::resource_snapshot() const noexcept {
  DriverResourceReport result;
  const auto add = [](std::uint64_t& target, std::uint64_t value) {
    target = value > UINT64_MAX - target ? UINT64_MAX : target + value;
  };
  const auto halo = [&](const HaloEngine& engine) {
    const HaloRuntimeCounters counters = engine.runtime_counters();
    add(result.structured_control_collectives,
        counters.control_consensus_calls);
    add(result.structured_wait_nanoseconds, counters.wait_nanoseconds);
    add(result.structured_control_nanoseconds, counters.control_nanoseconds);
    add(result.structured_exchanges, counters.begin_calls);
    add(result.structured_messages, counters.messages_started);
    add(result.structured_bytes, counters.bytes_packed);
    add(result.structured_bytes, counters.bytes_unpacked);
  };
  const CompiledCasePlan::Impl& product = *plan.implementation_;
  for (const HaloEngine& engine : product.stage_halos) halo(engine);
  if (scalar_remap.has_value()) halo(scalar_remap->halo());
  if (coupled_schur.has_value()) halo(coupled_schur->halo);
  halo(product.predictor_donor_halo);
  halo(product.final_velocity_halo);
  halo(product.coupled_state_halo);
  halo(product.candidate_state_halo);
  halo(product.coupled_thermal_halo);
  halo(product.candidate_thermal_halo);
  halo(product.candidate_finalizer_state_halo);
  halo(product.correction_halo);
  halo(product.candidate_correction_halo);
  halo(product.pressure_energy_enthalpy_halo);
  halo(product.momentum_limiter_halo);
  halo(product.krylov_halo);
  halo(product.esf_transport_halo);
  if (product.use_flux_iteration_halo) halo(product.flux_iteration_halo);
  halo(product.mg_halo);
  for (const HaloEngine& engine : product.coarse_halos) halo(engine);
  const auto donor = [&](const std::optional<RemoteDonorExchangePlan>& plan) {
    if (!plan.has_value()) return;
    const RemoteDonorExchangeCounters counters = plan->runtime_counters();
    add(result.ibm_control_collectives, counters.control_consensus_calls);
    add(result.ibm_exchanges, counters.exchange_calls);
    add(result.ibm_messages, counters.peer_messages);
    add(result.ibm_bytes, counters.bytes);
  };
  donor(product.ibm_pressure_donors);
  donor(product.ibm_candidate_pressure_donors);
  donor(product.ibm_candidate_velocity_donors);
  donor(product.ibm_candidate_rate_donors);
  donor(product.ibm_gradient_donors);
  donor(product.ibm_momentum_donors);
  donor(product.ibm_rate_donors);
  donor(product.ibm_force_donors);
  const auto esf_donors = product.esf.immersed_counters();
  add(result.ibm_control_collectives, esf_donors.control_consensus_calls);
  add(result.ibm_exchanges, esf_donors.exchange_calls);
  add(result.ibm_messages, esf_donors.peer_messages);
  add(result.ibm_bytes, esf_donors.bytes);
  const LinearReductionCounters reduction = product.reductions.counters();
  result.reduction_collectives = reduction.blocking_operations;
  result.reduction_nanoseconds = reduction.wall_nanoseconds;
  result.reduction_logical_bytes = reduction.logical_bytes;
  result.reduction_tree_messages = reduction.tree_messages;
  result.linear_iterations = resources.linear_iterations;
  const MgPlanCounters mg = pressure_mg.counters();
  add(result.structured_messages, mg.point_to_point_messages);
  add(result.structured_bytes, mg.point_to_point_bytes);
  result.mg_blocking_collectives = mg.blocking_collectives;
  result.mg_collective_logical_bytes = mg.collective_logical_bytes;
  result.exact_numeric_refills = mg.numeric_refreshes;
  result.hierarchy_rebuilds = mg.hierarchy_rebuilds;
  result.preconditioner_applications = mg.applications;
  add(result.preconditioner_applications, temporal_preconditioner_applications);
  return result;
}

Status ProductDriver::set_pressure_mg_profiling(bool enabled) noexcept {
  if (implementation_ == nullptr || implementation_->time.has_active_proposal())
    return {StatusCode::invalid_plan, kProductInput};
  if (implementation_->pressure_mg_initialized) {
    const Status status = implementation_->pressure_mg.set_apply_profiling(enabled);
    if (!status) return status;
  }
  implementation_->pressure_mg_profiling = enabled;
  return {};
}

Status ProductDriver::set_pressure_recovery_observation(bool enabled) noexcept {
  if (implementation_ == nullptr || implementation_->time.has_active_proposal())
    return {StatusCode::invalid_plan, kProductInput};
  implementation_->pressure_recovery_observation = enabled;
  return {};
}

DriverPressureMgProfileView ProductDriver::pressure_mg_profile() const noexcept {
  if (implementation_ == nullptr) return {};
  const auto& runtime = *implementation_;
  return {runtime.pressure_mg_profiling, runtime.pressure_mg_initialized,
          runtime.plan.implementation_->mg_workspace.level_count(),
          runtime.pressure_mg_initialized ? &runtime.pressure_mg.apply_profile()
                                          : nullptr};
}

Status ProductDriver::pressure_mg_level(std::size_t index, MgLevelView& out) const noexcept {
  if (implementation_ == nullptr) return {StatusCode::invalid_plan, kProductInput};
  const auto* required =
      implementation_->plan.implementation_->mg_workspace.level_requirements(index);
  if (required == nullptr) return {StatusCode::invalid_plan, kProductInput};
  out = {required->global_shape, required->patch.cells, required->coarsening,
         required->line_axis_mask};
  return {};
}

Status ProductDriver::set_cell_trace_window(const DriverCellTraceWindow& window) noexcept {
  if (implementation_ == nullptr) return {StatusCode::invalid_plan, kProductInput};
  auto& product = *implementation_->plan.implementation_;
  const Int3 n = product.geometry.global_cells();
  bool valid = window.count <= window.cells.size() &&
      !implementation_->time.has_active_proposal();
  if (window.count != 0U)
    valid = valid && window.first_step != 0U && window.last_step >= window.first_step;
  std::uint64_t hash = detail::product_mix(window.first_step, window.last_step);
  hash = detail::product_mix(hash, window.count);
  for (std::size_t k = 0U; k < window.count && k < window.cells.size(); ++k) {
    const Int3 c = window.cells[k];
    valid = valid && c.x >= 0 && c.x < n.x && c.y >= 0 && c.y < n.y && c.z >= 0 && c.z < n.z;
    hash = detail::product_mix(hash, std::uint32_t(c.x));
    hash = detail::product_mix(hash, std::uint32_t(c.y));
    hash = detail::product_mix(hash, std::uint32_t(c.z));
    if (k != 0U) valid = valid && !(c.x == window.cells[0].x &&
        c.y == window.cells[0].y && c.z == window.cells[0].z);
  }
  Status status = product.reductions.consensus(valid ? Status{} : Status{StatusCode::invalid_plan, kProductInput});
  if (!status) return status;
  std::uint64_t minimum = 0U, maximum = 0U;
  if (MPI_Allreduce(&hash, &minimum, 1, MPI_UINT64_T, MPI_MIN, implementation_->communicator) != MPI_SUCCESS ||
      MPI_Allreduce(&hash, &maximum, 1, MPI_UINT64_T, MPI_MAX, implementation_->communicator) != MPI_SUCCESS)
    return {StatusCode::mpi_failure, kProductCommunication};
  if (minimum != maximum) return {StatusCode::invalid_plan, kProductInput};
  implementation_->trace_window = window;
  return {};
}

void ProductDriver::Impl::trace_state(const StepTime& step, StageId stage) noexcept {
  if (trace_window.count == 0U || step.accepted_step + 1U < trace_window.first_step ||
      step.accepted_step + 1U > trace_window.last_step) return;
  auto& product = *plan.implementation_;
  const FieldId ids[]{product.fields.rho, product.fields.enthalpy,
      product.fields.temperature, product.fields.pressure,
      product.fields.enthalpy_nonadvective_rate};
  std::array<ConstFieldView, 5U> trial;
  std::array<ConstFieldView, 2U> accepted, previous;
  for (std::size_t k = 0U; k < 5U; ++k)
    if (!product.layers.view(StateRole::trial, ids[k], trial[k])) {
      ++cell_trace.dropped;
      return;
    }
  for (std::size_t k = 0U; k < 2U; ++k)
    if (!product.layers.view(StateRole::accepted_n, ids[k], accepted[k]) ||
        !product.layers.view(StateRole::accepted_n_minus_one, ids[k], previous[k])) {
      ++cell_trace.dropped;
      return;
    }
  for (std::size_t k = 0U; k < trace_window.count; ++k) {
    const Int3 global = trace_window.cells[k];
    const Int3 c{global.x - product.patch.begin.x, global.y - product.patch.begin.y,
                 global.z - product.patch.begin.z};
    const Int3 n = product.patch.cells;
    if (c.x < 0 || c.y < 0 || c.z < 0 || c.x >= n.x || c.y >= n.y || c.z >= n.z) continue;
    if (cell_trace.count == cell_trace.samples.size()) { ++cell_trace.dropped; continue; }
    const std::size_t flat = std::size_t(c.x) + std::size_t(n.x) * (c.y + std::size_t(n.y) * c.z);
    auto& sample = cell_trace.samples[cell_trace.count++];
    // CSV/report attempts are one-based, matching loop performance records.
    sample = {global, step.accepted_step + 1U, step.attempt + 1U,
        scalar_coupling_sweep, stage,
        product.topology.has_value() ? product.topology->region().data[flat] : std::uint8_t{1U},
        trial[0].unchecked(c, 0U), trial[1].unchecked(c, 0U), trial[2].unchecked(c, 0U),
        trial[3].unchecked(c, 0U), trial[4].unchecked(c, 0U),
        accepted[0].unchecked(c, 0U), previous[0].unchecked(c, 0U),
        accepted[1].unchecked(c, 0U), previous[1].unchecked(c, 0U)};
  }
}

}  // namespace hundun
