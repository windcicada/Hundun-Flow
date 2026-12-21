// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "linsys_mg_plan_detail.hpp"

namespace hundun::mg {

template <class Implementation>
Status consensus(Implementation& implementation, Status local) noexcept {
  const int inherited_collective_failure = implementation.lowest;
  const Status result = implementation.services.reductions->consensus(local);
  const int reduced =
      implementation.services.reductions->lowest_failing_rank();
  // HaloEngine and other inner collective authorities already return the
  // same Status on every rank.  Re-consensus of that Status would select
  // rank zero and destroy their true source.  A successful consensus clears
  // provenance; a failed one preserves an inherited collective source.
  implementation.lowest =
      !result && inherited_collective_failure >= 0
          ? inherited_collective_failure
          : reduced;
  return result;
}

template <class Implementation>
Status project_constant(Implementation& implementation, std::size_t level,
                        FieldView field) noexcept {
  const detail::MgLevelStorage& selected = implementation.levels[level];
  const double* const volumes = detail::block(
      implementation.hierarchy_storage.data(), selected.volume_offset);
  const Int3 cells = selected.view.local_shape;
  double local_weighted = 0.0;
  double local_volume = 0.0;
  for (std::int32_t k = 0; k < field.interior.z; ++k) {
    for (std::int32_t j = 0; j < field.interior.y; ++j) {
      for (std::int32_t i = 0; i < field.interior.x; ++i) {
        const std::size_t index = static_cast<std::size_t>(i) +
                                  static_cast<std::size_t>(cells.x) *
                                      (static_cast<std::size_t>(j) +
                                       static_cast<std::size_t>(cells.y) *
                                           static_cast<std::size_t>(k));
        const double volume = volumes[index];
        local_weighted += volume * field.unchecked({i, j, k}, 0U);
        local_volume += volume;
      }
    }
  }
  double local[2]{local_weighted, local_volume};
  double total[2]{};
  Status status = implementation.services.reductions->checked_sum(
      {local, 2U}, {total, 2U});
  implementation.lowest =
      implementation.services.reductions->lowest_failing_rank();
  if (!status || !(total[1] > 0.0) || !std::isfinite(total[0]) ||
      !std::isfinite(total[1])) {
    return status ? Status{StatusCode::numerical_failure, kMgApply} : status;
  }
  const double mean = total[0] / total[1];
  for (std::int32_t k = 0; k < field.interior.z; ++k)
    for (std::int32_t j = 0; j < field.interior.y; ++j)
      for (std::int32_t i = 0; i < field.interior.x; ++i) {
        const auto index = std::size_t(i) + std::size_t(cells.x) *
            (std::size_t(j) + std::size_t(cells.y) * k);
        field.unchecked({i, j, k}, 0U) = volumes[index] > 0.0
            ? field.unchecked({i, j, k}, 0U) - mean : 0.0;
      }
  return {};
}

template <class Implementation>
HaloEngine* halo_for(Implementation& implementation,
                     std::size_t level) noexcept {
  return level == 0U ? implementation.services.finest_halo
                     : implementation.services.level_halos.data[level - 1U];
}

template <class Implementation>
Status exchange_level_slot(Implementation& implementation, std::size_t level,
                           MgWorkspaceSlot slot, FieldView& field,
                           StageId stage) noexcept {
  Status local = implementation.services.workspace->revise_level(level, slot);
  field = implementation.services.workspace->level(level, slot);
  if (!local) return local;
  HaloTicket ticket;
  std::array<FieldView, 1U> views{field};
  HaloEngine* const halo = halo_for(implementation, level);
  local = implementation.prepared_halo_epoch
              ? halo->begin_prepared(stage, {views.data(), views.size()},
                                     implementation.prepared_halo_deferred,
                                     ticket)
              : halo->begin(stage, {views.data(), views.size()}, ticket);
  if (local) {
    local = implementation.prepared_halo_epoch
                ? halo->finish_prepared(
                      ticket, {views.data(), views.size()},
                      implementation.prepared_halo_deferred)
                : halo->finish(ticket, {views.data(), views.size()});
    field = views[0U];
  }
  if (!local) implementation.lowest = halo->lowest_failing_rank();
  return local;
}

template <class Implementation>
Status exchange_solution(Implementation& implementation, std::size_t level,
                         FieldView& solution, StageId stage) noexcept {
  return exchange_level_slot(implementation, level, MgWorkspaceSlot::solution,
                             solution, stage);
}

template <class Implementation>
Status finish_residual(Implementation& implementation,
                       std::size_t level_index) noexcept {
  FieldView rhs = implementation.services.workspace->level(
      level_index, MgWorkspaceSlot::rhs);
  FieldView residual = implementation.services.workspace->level(
      level_index, MgWorkspaceSlot::residual);
  const Int3 cells = residual.interior;
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  ++implementation.matrix_work.residual_finish_actions;
#endif
  for (std::int32_t k = 0; k < cells.z; ++k)
    for (std::int32_t j = 0; j < cells.y; ++j)
      for (std::int32_t i = 0; i < cells.x; ++i) {
        const Int3 cell{i, j, k};
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
        ++implementation.matrix_work.residual_finish_cell_visits;
#endif
        residual.unchecked(cell, 0U) = rhs.unchecked(cell, 0U) -
                                       residual.unchecked(cell, 0U);
      }
  return implementation.services.workspace->revise_level(
      level_index, MgWorkspaceSlot::residual);
}

template <class Implementation>
Status compute_residual(Implementation& implementation,
                        std::size_t level_index, StageId& stage) noexcept {
  FieldView x = implementation.services.workspace->level(
      level_index, MgWorkspaceSlot::solution);
  FieldView residual = implementation.services.workspace->level(
      level_index, MgWorkspaceSlot::residual);
  Status status = exchange_solution(implementation, level_index, x, stage++);
  if (!status) return status;
  apply_level_matrix(implementation, level_index, as_const(x), residual);
  return finish_residual(implementation, level_index);
}

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
template <class Implementation>
Status inject_cycle_failure(
    Implementation& implementation, detail::MgCycleFailurePhase phase,
    std::size_t level, Status& deferred) noexcept {
  if (implementation.cycle_failure_consumed ||
      implementation.cycle_failure_phase != phase ||
      implementation.cycle_failure_level != level) {
    return {};
  }
  implementation.cycle_failure_consumed = true;
  const Status local = implementation.rank == implementation.cycle_failure_rank
                           ? Status{implementation.cycle_failure_deferred
                                        ? StatusCode::numerical_failure
                                        : StatusCode::invalid_plan,
                                    kMgApply}
                           : Status{};
  if (implementation.cycle_failure_deferred) {
    if (!local && deferred) deferred = local;
    return {};
  }
  return consensus(implementation, local);
}
#endif

template <class Implementation>
Status mg_cycle(Implementation& implementation, std::size_t level,
                std::uint8_t cycle_counter, StageId& stage,
                Status& deferred) noexcept {
  if ((cycle_counter != 1U && cycle_counter != 2U) ||
      level >= implementation.levels.size()) {
    return {StatusCode::invalid_plan, kMgApply};
  }
  if (implementation.apply_profile.enabled)
    profile_add(implementation.apply_profile,
                implementation.apply_profile.levels[level].visits, 1U);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  ++implementation.matrix_work.cycle_level_calls[level];
  Status injected = inject_cycle_failure(
      implementation, detail::MgCycleFailurePhase::pre_smooth, level,
      deferred);
  if (!injected) return injected;
#endif
  const bool coarse = level + 1U == implementation.levels.size();
  if (coarse) {
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
    injected = inject_cycle_failure(
        implementation, detail::MgCycleFailurePhase::terminal, level,
        deferred);
    if (!injected) return injected;
#endif
    return observe_mg_phase(implementation, level,
                            &MgLevelApplyProfile::terminal, [&]() noexcept {
      if (replicated_coarse_route_enabled(implementation)) {
        return replicated_coarse_solve(
            implementation, level, implementation.spec.policy.coarse_sweeps,
            false, stage, deferred);
      }
      return smooth(implementation, level,
                    implementation.spec.policy.coarse_sweeps, false, false,
                    stage, deferred);
    });
  }
  Status status = observe_mg_phase(implementation, level,
                                  &MgLevelApplyProfile::pre_smooth,
                                  [&]() noexcept {
    return smooth(implementation, level,
                  implementation.spec.policy.pre_sweeps, false, true,
                  stage, deferred);
  });
  if (status) {
    if (implementation.levels[level].view.line_axis_mask == 0U) {
      // Every production point path writes rhs - A*x in its retained final
      // stencil action.  The test-only legacy reference retains A*x and
      // exercises this conversion pass for the oracle.
      // Chebyshev's retained action is already a defect on both routes; the
      // legacy conversion is only for the red/black matrix oracle.
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
      const bool chebyshev =
          implementation.levels[level].point_smoother ==
          MgPointSmootherKind::chebyshev_jacobi;
#else
      constexpr bool chebyshev = false;
#endif
      if (!point_retained_defect_enabled(implementation) && !chebyshev) {
        status = observe_mg_phase(implementation, level,
                                  &MgLevelApplyProfile::residual,
                                  [&]() noexcept {
          return finish_residual(implementation, level);
        });
      }
    } else {
      status = observe_mg_phase(implementation, level,
                                &MgLevelApplyProfile::residual,
                                [&]() noexcept {
        return compute_residual(implementation, level, stage);
      });
    }
  }
  if (status) {
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
    status = inject_cycle_failure(
        implementation, detail::MgCycleFailurePhase::restriction, level,
        deferred);
#endif
    if (status)
      status = observe_mg_phase(implementation, level,
                                &MgLevelApplyProfile::restriction,
                                [&]() noexcept {
        return restrict_residual(implementation, level, stage);
      });
  }
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  if (status) ++implementation.matrix_work.cycle_restrictions;
#endif
  if (status) {
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
    status = inject_cycle_failure(
        implementation, detail::MgCycleFailurePhase::first_coarse, level,
        deferred);
#endif
  }
  if (status) {
    status = mg_cycle(implementation, level + 1U, cycle_counter, stage,
                      deferred);
  }
  if (status && cycle_counter > 1U) {
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
    status = inject_cycle_failure(
        implementation, detail::MgCycleFailurePhase::second_coarse, level,
        deferred);
#endif
  }
  if (status && cycle_counter > 1U) {
    status = mg_cycle(implementation, level + 1U,
                      static_cast<std::uint8_t>(cycle_counter - 1U), stage,
                      deferred);
  }
  if (!status) return status;
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  status = inject_cycle_failure(
      implementation, detail::MgCycleFailurePhase::prolongation, level,
      deferred);
  if (!status) return status;
#endif
  status = observe_mg_phase(implementation, level,
                            &MgLevelApplyProfile::prolongation,
                            [&]() noexcept {
    return prolongate_add(implementation, level, stage, deferred);
  });
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  if (status) ++implementation.matrix_work.cycle_prolongations;
#endif
  if (status) status = implementation.services.workspace->revise_level(
      level, MgWorkspaceSlot::solution);
  if (status) {
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
    status = inject_cycle_failure(
        implementation, detail::MgCycleFailurePhase::post_smooth, level,
        deferred);
#endif
  }
  if (status) {
    status = observe_mg_phase(implementation, level,
                              &MgLevelApplyProfile::post_smooth,
                              [&]() noexcept {
      return smooth(implementation, level,
                    implementation.spec.policy.post_sweeps, true, false,
                    stage, deferred);
    });
  }
  return status;
}

template Status consensus(NativeCartesianMgPlan::Impl& implementation, Status local) noexcept;
template Status project_constant(NativeCartesianMgPlan::Impl& implementation, std::size_t level,
                        FieldView field) noexcept;
template HaloEngine* halo_for(NativeCartesianMgPlan::Impl& implementation,
                     std::size_t level) noexcept;
template Status exchange_level_slot(NativeCartesianMgPlan::Impl& implementation, std::size_t level,
                           MgWorkspaceSlot slot, FieldView& field,
                           StageId stage) noexcept;
template Status exchange_solution(NativeCartesianMgPlan::Impl& implementation, std::size_t level,
                         FieldView& solution, StageId stage) noexcept;
template Status compute_residual(NativeCartesianMgPlan::Impl& implementation,
                        std::size_t level_index, StageId& stage) noexcept;
template Status mg_cycle(NativeCartesianMgPlan::Impl& implementation, std::size_t level,
                std::uint8_t cycle_counter, StageId& stage,
                Status& deferred) noexcept;

}  // namespace hundun::mg
