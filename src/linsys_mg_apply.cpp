// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "linsys_mg_plan_detail.hpp"

namespace hundun::mg {

void profile_add(MgApplyProfile& profile, std::uint64_t& total,
                 std::uint64_t value) noexcept {
  if (value > UINT64_MAX - total) {
    total = UINT64_MAX;
    profile.complete = false;
  } else {
    total += value;
  }
}

template <class Implementation>
const HaloEngine* profile_halo(const Implementation& implementation,
                               std::size_t level) noexcept {
  const HaloEngine* halo = implementation.finest_halo_object;
  std::uintptr_t identity = implementation.finest_halo_identity;
  if (level != 0U) {
    if (level > implementation.level_halo_table.size() ||
        level > implementation.level_halo_identities.size()) return nullptr;
    halo = implementation.level_halo_table[level - 1U];
    identity = implementation.level_halo_identities[level - 1U];
  }
  // Objects must still outlive the plan. A moved/rebound (but live) object
  // cannot provide counters for the frozen plan. A poisoned Halo retaining
  // the same identity can still report the cost of the failed application.
  return halo != nullptr && identity != 0U &&
                 halo->instance_identity() == identity
             ? halo : nullptr;
}

template <class Implementation>
bool profile_reduction_valid(const Implementation& implementation) noexcept {
  return implementation.reductions_object != nullptr &&
         implementation.reductions_identity != 0U &&
         implementation.services.reductions == implementation.reductions_object &&
         implementation.reductions_object->instance_identity() ==
             implementation.reductions_identity;
}

void profile_delta(MgApplyProfile& profile, std::uint64_t& total,
                   std::uint64_t before, std::uint64_t after) noexcept {
  if (after < before || before == UINT64_MAX || after == UINT64_MAX) {
    profile.complete = false;
    return;
  }
  profile_add(profile, total, after - before);
}

template <class Implementation, class Work>
Status observe_mg_apply(Implementation* implementation, Work&& work) noexcept {
  if (implementation == nullptr || !implementation->apply_profile.enabled)
    return work();
  auto& profile = implementation->apply_profile;
  MgProfileElapsedTimer elapsed(profile, profile.apply_nanoseconds);
  profile_add(profile, profile.attempts, 1U);
  const std::size_t levels =
      std::min(implementation->levels.size(), profile.levels.size());
  if (levels != profile.level_count) profile.complete = false;
  std::array<HaloRuntimeCounters, kMgMaximumLevels> halo_before{};
  std::array<const HaloEngine*, kMgMaximumLevels> halos{};
  for (std::size_t level = 0U; level < levels; ++level) {
    if (implementation->profile_halo_slots[level])
      halos[level] = profile_halo(*implementation, level);
    if (halos[level] != nullptr) {
      halo_before[level] = halos[level]->runtime_counters();
    } else {
      profile.complete = false;
    }
  }
  const bool reduction_valid = profile_reduction_valid(*implementation);
  const std::uint64_t reduction_before =
      reduction_valid
          ? implementation->reductions_object->counters().wall_nanoseconds : 0U;
  const Status status = work();
  for (std::size_t level = 0U; level < levels; ++level) {
    if (halos[level] == nullptr ||
        profile_halo(*implementation, level) != halos[level]) {
      profile.complete = false;
      continue;
    }
    const auto after = halos[level]->runtime_counters();
    const auto& before = halo_before[level];
    auto& target = profile.levels[level];
    profile_delta(profile, target.halo_wait_nanoseconds,
                  before.wait_nanoseconds, after.wait_nanoseconds);
    profile_delta(profile, target.halo_control_nanoseconds,
                  before.control_nanoseconds, after.control_nanoseconds);
    profile_delta(profile, target.halo_control_calls,
                  before.control_consensus_calls, after.control_consensus_calls);
  }
  if (reduction_valid && profile_reduction_valid(*implementation)) {
    profile_delta(profile, profile.reduction_nanoseconds, reduction_before,
                  implementation->reductions_object->counters().wall_nanoseconds);
  } else {
    profile.complete = false;
  }
  profile_add(profile, status ? profile.successes : profile.failures, 1U);
  return status;
}

template <class Implementation>
Status validate_borrowed_services(const Implementation& implementation) noexcept {
  // These are borrowed object addresses. The objects themselves must outlive
  // the plan; this check detects move/rebind while each object is still alive.
  if (implementation.services.finest_halo != implementation.finest_halo_object ||
      implementation.services.reductions != implementation.reductions_object ||
      implementation.services.workspace != implementation.workspace_object ||
      implementation.services.finest_halo == nullptr ||
      implementation.services.reductions == nullptr ||
      implementation.services.workspace == nullptr ||
      !implementation.services.finest_halo->ready() ||
      implementation.services.finest_halo->instance_identity() !=
          implementation.finest_halo_identity ||
      implementation.services.reductions->instance_identity() !=
          implementation.reductions_identity ||
      implementation.services.workspace->binding_identity() !=
          implementation.workspace_binding_identity ||
      implementation.services.workspace->fingerprint() !=
          implementation.workspace_fingerprint ||
      implementation.services.workspace->collective_fingerprint() !=
          implementation.workspace_collective_fingerprint ||
      implementation.services.workspace->storage_address() !=
          implementation.workspace_storage ||
      implementation.services.workspace->storage_doubles() !=
          implementation.workspace_storage_doubles ||
      implementation.level_halo_table.size() !=
          implementation.level_halo_identities.size()) {
    return {StatusCode::invalid_plan, kMgPlan};
  }
  for (std::size_t level = 0U;
       level < implementation.level_halo_table.size(); ++level) {
    const HaloEngine* const halo = implementation.level_halo_table[level];
    if (halo == nullptr || !halo->ready() ||
        halo->instance_identity() != implementation.level_halo_identities[level]) {
      return {StatusCode::invalid_plan, kMgPlan};
    }
  }
  return {};
}

template <class Implementation>
Status validate_prepared_batch(
    const Implementation& implementation,
    const LinearPreconditionerBatchDescriptor& descriptor) noexcept {
  const SolverWorkspace* const workspace = descriptor.workspace;
  const Int3 shape = implementation.spec.patch.cells;
  const Status borrowed = validate_borrowed_services(implementation);
  if (!borrowed) {
    return borrowed;
  }
  if (workspace == nullptr || workspace->fingerprint() == 0U ||
      (workspace->requirements().algorithm != LinearAlgorithm::fgmres &&
       workspace->requirements().algorithm != LinearAlgorithm::bicgstab) ||
      descriptor.slot_count == 0U || descriptor.maximum_applications == 0U ||
      !same_shape(descriptor.shape, shape) ||
      descriptor.input_slot_begin >= workspace->requirements().vector_slots ||
      descriptor.output_slot_begin >= workspace->requirements().vector_slots) {
    return {StatusCode::invalid_plan, kMgApply};
  }
  if (workspace->requirements().algorithm == LinearAlgorithm::bicgstab &&
      (descriptor.input_slot_begin != 3U ||
       descriptor.output_slot_begin != 5U || descriptor.slot_count != 2U ||
       descriptor.maximum_applications % 2U != 0U)) {
    return {StatusCode::invalid_plan, kMgApply};
  }
  const std::size_t input_end =
      static_cast<std::size_t>(descriptor.input_slot_begin) +
      static_cast<std::size_t>(descriptor.slot_count);
  const std::size_t output_end =
      static_cast<std::size_t>(descriptor.output_slot_begin) +
      static_cast<std::size_t>(descriptor.slot_count);
  if (input_end > workspace->requirements().vector_slots ||
      output_end > workspace->requirements().vector_slots ||
      implementation.runtime_counters.applications >
          std::numeric_limits<std::uint64_t>::max() -
              descriptor.maximum_applications) {
    return {StatusCode::invalid_plan, kMgCounter};
  }
  for (std::size_t index = 0U; index < descriptor.slot_count; ++index) {
    const std::uint8_t input_slot = static_cast<std::uint8_t>(
        static_cast<std::size_t>(descriptor.input_slot_begin) + index);
    const std::uint8_t output_slot = static_cast<std::uint8_t>(
        static_cast<std::size_t>(descriptor.output_slot_begin) + index);
    const FieldView input = workspace->vector(input_slot, descriptor.shape);
    const FieldView output = workspace->vector(output_slot, descriptor.shape);
    if (!valid_field(as_const(input), shape) ||
        !valid_field(as_const(output), shape) ||
        detail::field_views_overlap(input, output) ||
        implementation.services.workspace->overlaps_storage(as_const(input)) ||
        implementation.services.workspace->overlaps_storage(as_const(output))) {
      return {StatusCode::invalid_plan, kMgApply};
    }
  }
  const MgWorkspaceRequirements& requirements =
      implementation.services.workspace->requirements();
  if (requirements.level_count == 0U ||
      requirements.level_count > detail::kMgMaximumLevels) {
    return {StatusCode::invalid_plan, kMgApply};
  }
  for (std::size_t level = 0U; level < requirements.level_count; ++level) {
    const Int3 level_shape = requirements.levels[level].patch.cells;
    for (std::uint8_t slot = 0U; slot < 4U; ++slot) {
      const MgWorkspaceSlot mg_slot =
          static_cast<MgWorkspaceSlot>(slot);
      const FieldView field = implementation.services.workspace->level(
          level, mg_slot);
      if (!valid_field(as_const(field), level_shape) ||
          workspace->overlaps_storage(as_const(field))) {
        return {StatusCode::invalid_plan, kMgApply};
      }
    }
  }
  return {};
}

template <class Implementation>
Status enter_prepared_halo_epoch(Implementation& implementation) noexcept {
  Status local{};
  const auto enter = [&](HaloEngine* halo) noexcept {
    if (halo == nullptr) {
      if (local) local = {StatusCode::invalid_plan, kMgPlan};
      return;
    }
    const Status entered = halo->enter_prepared_epoch();
    if (local && !entered) local = entered;
  };
  enter(implementation.services.finest_halo);
  for (HaloEngine* halo : implementation.level_halo_table) {
    enter(halo);
  }
  implementation.prepared_halo_epoch = static_cast<bool>(local);
  implementation.prepared_halo_deferred = {};
  return local;
}

template <class Implementation>
void close_prepared_halo_epoch(Implementation& implementation, bool publish,
                               int lowest_failing_rank) noexcept {
  if (implementation.services.finest_halo != nullptr) {
    implementation.services.finest_halo->close_prepared_epoch(
        publish, lowest_failing_rank);
  }
  for (HaloEngine* halo : implementation.level_halo_table) {
    if (halo != nullptr) {
      halo->close_prepared_epoch(publish, lowest_failing_rank);
    }
  }
  implementation.prepared_halo_epoch = false;
  implementation.prepared_halo_deferred = {};
}

template Status validate_borrowed_services(const NativeCartesianMgPlan::Impl& implementation) noexcept;

}  // namespace hundun::mg

namespace hundun {

using namespace mg;

Status NativeCartesianMgPlan::apply_impl(ConstFieldView residual,
                                          FieldView correction,
                                          bool prepared) noexcept {
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kMgApply};
  }
  Impl& implementation = *implementation_;
  Status local =
      prepared ? Status{} : validate_borrowed_services(implementation);
  Status agreed{};
  if (!prepared) {
    agreed = implementation.services.reductions->consensus(local);
    implementation.lowest =
        implementation.services.reductions->lowest_failing_rank();
    if (!agreed) {
      return agreed;
    }
  }
  if (!prepared) {
    local = !valid_field(residual, implementation.spec.patch.cells) ||
                    !valid_field(as_const(correction),
                                 implementation.spec.patch.cells) ||
                    detail::field_views_overlap(residual, correction) ||
                    implementation.services.workspace->overlaps_storage(
                        residual) ||
                    implementation.services.workspace->overlaps_storage(
                        correction)
                ? Status{StatusCode::invalid_plan, kMgApply}
                : Status{};
    agreed = consensus(implementation, local);
    if (!agreed) {
      return agreed;
    }
  }
  const Int3 cells = residual.interior;
  FieldView candidate =
      implementation.services.workspace->level(0U, MgWorkspaceSlot::solution);
  FieldView recursive = implementation.services.workspace->level(
      0U, MgWorkspaceSlot::residual);
  FieldView rhs = implementation.services.workspace->level(
      0U, MgWorkspaceSlot::rhs);
  FieldView temporary = implementation.services.workspace->level(
      0U, MgWorkspaceSlot::temporary);
  if (!prepared) {
    local = candidate.base == nullptr || recursive.base == nullptr ||
                    rhs.base == nullptr || temporary.base == nullptr
                ? Status{StatusCode::invalid_plan, kMgApply}
                : Status{};
    agreed = consensus(implementation, local);
    if (!agreed) {
      return agreed;
    }
  }
  for (std::int32_t k = 0; k < cells.z; ++k) {
    for (std::int32_t j = 0; j < cells.y; ++j) {
      for (std::int32_t i = 0; i < cells.x; ++i) {
        const std::size_t index = flat(cells, {i, j, k});
        const bool active = implementation.spec.activity.cells.size == 0U ||
                            implementation.spec.activity.cells.data[index] !=
                                0U;
        candidate.unchecked({i, j, k}, 0U) = 0.0;
        rhs.unchecked({i, j, k}, 0U) =
            active ? residual.unchecked({i, j, k}, 0U) : 0.0;
      }
    }
  }
  local = implementation.services.workspace->revise_level(
      0U, MgWorkspaceSlot::solution);
  local = local ? implementation.services.workspace->revise_level(
                      0U, MgWorkspaceSlot::rhs)
                : local;
  candidate = implementation.services.workspace->level(
      0U, MgWorkspaceSlot::solution);
  rhs = implementation.services.workspace->level(0U, MgWorkspaceSlot::rhs);
  if (!prepared) {
    agreed = consensus(implementation, local);
    if (!agreed) {
      return agreed;
    }
  } else if (!local) {
    // Every level/slot and the maximum application count were certified by
    // prepare_batch().  Preserve the fixed communication schedule if a
    // revision counter is nevertheless found out of contract.
    implementation.prepared_halo_deferred = local;
    local = {};
  }
  if (implementation.spec.null_space == MgNullSpace::constant) {
    local = project_constant(implementation, 0U, rhs);
    if (prepared && !local) {
      close_prepared_halo_epoch(implementation, false,
                                implementation.lowest);
      return local;
    }
    if (local) {
      local = implementation.services.workspace->revise_level(
          0U, MgWorkspaceSlot::rhs);
      rhs = implementation.services.workspace->level(
          0U, MgWorkspaceSlot::rhs);
    }
    if (!prepared) {
      agreed = consensus(implementation, local);
      if (!agreed) return agreed;
    } else if (!local) {
      implementation.prepared_halo_deferred = local;
      local = {};
    }
  }
  StageId stage = 700U;
  Status deferred{};
  implementation.replicated_solution_revision = 0U;
  const std::uint8_t cycle_counter =
      implementation.spec.policy.cycle == MgCycleKind::f_cycle ? 2U : 1U;
  if (implementation.diagonal_shortcut) {
    const double* diagonal = detail::block(implementation.hierarchy_storage.data(),
                                           implementation.levels[0U].diagonal_offset);
    for (std::int32_t k = 0; k < cells.z; ++k)
      for (std::int32_t j = 0; j < cells.y; ++j)
        for (std::int32_t i = 0; i < cells.x; ++i) {
          const Int3 cell{i, j, k};
          candidate.unchecked(cell, 0U) =
              rhs.unchecked(cell, 0U) / diagonal[flat(cells, cell)];
        }
    local = implementation.services.workspace->revise_level(
        0U, MgWorkspaceSlot::solution);
  } else {
    local = mg_cycle(implementation, 0U, cycle_counter, stage, deferred);
  }
  if (!prepared) {
    if (local && !deferred) {
      local = deferred;
    }
    agreed = consensus(implementation, local);
    if (!agreed) return agreed;
  } else if (!local) {
    close_prepared_halo_epoch(implementation, false,
                              implementation.lowest);
    return local;
  }
  candidate = implementation.services.workspace->level(
      0U, MgWorkspaceSlot::solution);
  if (implementation.spec.null_space == MgNullSpace::constant) {
    local = project_constant(implementation, 0U, candidate);
    if (prepared && !local) {
      close_prepared_halo_epoch(implementation, false,
                                implementation.lowest);
      return local;
    }
    if (local) {
      local = implementation.services.workspace->revise_level(
          0U, MgWorkspaceSlot::solution);
    }
    candidate = implementation.services.workspace->level(
        0U, MgWorkspaceSlot::solution);
    if (!prepared) {
      agreed = consensus(implementation, local);
      if (!agreed) {
        return agreed;
      }
    } else if (!local) {
      implementation.prepared_halo_deferred = local;
      local = {};
    }
  }
  local = compute_residual(implementation, 0U, stage);
  if (!prepared) {
    agreed = consensus(implementation, local);
    if (!agreed) return agreed;
  } else if (!local) {
    close_prepared_halo_epoch(implementation, false,
                              implementation.lowest);
    return local;
  }
  recursive = implementation.services.workspace->level(
      0U, MgWorkspaceSlot::residual);
  double local_projection[3]{};
  for (std::int32_t k = 0; k < cells.z; ++k) {
    for (std::int32_t j = 0; j < cells.y; ++j) {
      for (std::int32_t i = 0; i < cells.x; ++i) {
        const Int3 cell{i, j, k};
        const std::size_t index = flat(cells, cell);
        const bool active = implementation.spec.activity.cells.size == 0U ||
                            implementation.spec.activity.cells.data[index] !=
                                0U;
        const double r = active ? residual.unchecked(cell, 0U) : 0.0;
        const double az = r - recursive.unchecked(cell, 0U);
        local_projection[0] += r * r;
        local_projection[1] += r * az;
        local_projection[2] += az * az;
      }
    }
  }
  std::uint64_t next_applications = 0U;
  Status reduction_prerequisite =
      increment(implementation.runtime_counters.applications,
                next_applications)
          ? Status{}
          : Status{StatusCode::invalid_plan, kMgCounter};
  if (prepared && reduction_prerequisite && !deferred) {
    reduction_prerequisite = deferred;
  }
  if (prepared && reduction_prerequisite &&
      !implementation.prepared_halo_deferred) {
    reduction_prerequisite = implementation.prepared_halo_deferred;
  }
  double projection[3]{};
  local = implementation.services.reductions->checked_sum(
      {local_projection, 3U}, {projection, 3U}, reduction_prerequisite);
  implementation.lowest =
      implementation.services.reductions->lowest_failing_rank();
  if (!local) {
    if (prepared) {
      close_prepared_halo_epoch(implementation, false,
                                implementation.lowest);
    }
    return local;
  }
  const bool finite_projection = std::isfinite(projection[0]) &&
                                 std::isfinite(projection[1]) &&
                                 std::isfinite(projection[2]) &&
                                 projection[0] >= 0.0 &&
                                 projection[2] >= 0.0;
  if (!finite_projection) {
    if (prepared) {
      implementation.lowest = 0;
      close_prepared_halo_epoch(implementation, false, 0);
    }
    return {StatusCode::numerical_failure, kMgApply};
  }
  // Both squared norms carry the residual scale, including FV cell volume.
  // A fixed absolute floor would erase valid small Krylov directions.
  const double tiny = std::numeric_limits<double>::epsilon() * projection[0];
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  const bool skip_final_projection = implementation.spec.correction_scaling ==
                                         MgCorrectionScaling::unit_linear ||
                                     implementation.skip_final_projection;
#else
  const bool skip_final_projection = implementation.spec.correction_scaling ==
                                     MgCorrectionScaling::unit_linear;
#endif
  // A flexible cycle may point against the residual. The scalar minimum
  // then uses a negative scale; zeroing it destroys a Krylov direction.
  const double alpha = skip_final_projection
                           ? 1.0
                           : (projection[2] > tiny
                                  ? projection[1] / projection[2]
                                  : 0.0);
  const bool unit_linear = implementation.spec.correction_scaling ==
                           MgCorrectionScaling::unit_linear;
  const double final_squared =
      unit_linear
          ? std::max(0.0, projection[0] - 2.0 * projection[1] + projection[2])
          : (skip_final_projection
                 ? projection[2]
                 : (alpha == 0.0
                        ? projection[0]
                        : std::max(0.0, projection[0] - projection[1] *
                                                            projection[1] /
                                                            projection[2])));
  implementation.last_initial = std::sqrt(projection[0]);
  implementation.last_final = std::sqrt(final_squared);
  if (!std::isfinite(alpha) || !std::isfinite(implementation.last_initial) ||
      !std::isfinite(implementation.last_final)) {
    if (prepared) {
      implementation.lowest = 0;
      close_prepared_halo_epoch(implementation, false, 0);
    }
    return {StatusCode::numerical_failure, kMgApply};
  }
  for (std::int32_t k = 0; k < cells.z; ++k) {
    for (std::int32_t j = 0; j < cells.y; ++j) {
      for (std::int32_t i = 0; i < cells.x; ++i) {
        const Int3 cell{i, j, k};
        const std::size_t index = flat(cells, cell);
        const bool active = implementation.spec.activity.cells.size == 0U ||
                            implementation.spec.activity.cells.data[index] !=
                                0U;
        candidate.unchecked(cell, 0U) =
            active ? candidate.unchecked(cell, 0U) * alpha : 0.0;
        const double r = active ? residual.unchecked(cell, 0U) : 0.0;
        recursive.unchecked(cell, 0U) =
            r - alpha * (r - recursive.unchecked(cell, 0U));
      }
    }
  }
  if (!prepared) {
    agreed = consensus(implementation, {});
    if (!agreed) {
      return agreed;
    }
  } else {
    // The checked projection reduction above is the final collective in a
    // prepared application.  It carries every rank-local Halo/workspace/
    // counter failure.  Everything after it depends only on the identical
    // global projection, so publishing the prepared epoch needs no second
    // success-only consensus.
    close_prepared_halo_epoch(implementation, true, -1);
  }
  for (std::int32_t k = 0; k < cells.z; ++k) {
    for (std::int32_t j = 0; j < cells.y; ++j) {
      for (std::int32_t i = 0; i < cells.x; ++i) {
        correction.unchecked({i, j, k}, 0U) =
            candidate.unchecked({i, j, k}, 0U);
      }
    }
  }
  implementation.runtime_counters.applications = next_applications;
  implementation.lowest = -1;
  return {};
}

Status NativeCartesianMgPlan::apply(ConstFieldView residual,
                                    FieldView correction,
                                    std::uint32_t iteration) noexcept {
  (void)iteration;
  return observe_mg_apply(implementation_, [&]() noexcept {
    return apply_impl(residual, correction, false);
  });
}

Status NativeCartesianMgPlan::prepare_batch(
    const LinearPreconditionerBatchDescriptor& descriptor,
    LinearPreconditionerBatchTicket& ticket) noexcept {
  ticket = {};
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kMgApply};
  }
  Impl& implementation = *implementation_;
  const Status valid = validate_prepared_batch(implementation, descriptor);
  if (!valid) {
    return valid;
  }
  const PlanFingerprint preconditioner_fingerprint =
      make_collective_preconditioner_fingerprint(
          implementation.symbolic, implementation.generation,
          implementation.runtime_counters.numeric_refreshes);
  issue_batch_ticket(ticket, this, descriptor, preconditioner_fingerprint,
                     implementation.generation);
  ticket.preconditioner_application_base =
      implementation.runtime_counters.applications;
  return {};
}

Status NativeCartesianMgPlan::apply_prepared(
    ConstFieldView residual, FieldView correction, std::uint32_t iteration,
    const LinearPreconditionerBatchTicket& ticket) noexcept {
  return observe_mg_apply(implementation_, [&]() noexcept -> Status {
    if (implementation_ == nullptr) {
      return {StatusCode::invalid_plan, kMgApply};
    }
    Impl& implementation = *implementation_;
    const std::uintptr_t owner = reinterpret_cast<std::uintptr_t>(
        static_cast<const LinearPreconditioner*>(this));
    const bool valid_ticket =
        ticket.owner == owner && ticket.workspace != nullptr &&
        ticket.workspace->fingerprint() != 0U && ticket.slot_count != 0U &&
        ticket.maximum_applications != 0U &&
        ticket.preconditioner_fingerprint ==
            make_collective_preconditioner_fingerprint(
                implementation.symbolic, implementation.generation,
                implementation.runtime_counters.numeric_refreshes) &&
        ticket.preconditioner_generation == implementation.generation &&
        ticket.preconditioner_application_base <=
            implementation.runtime_counters.applications &&
        ticket.preconditioner_application_base <=
            std::numeric_limits<std::uint64_t>::max() -
                ticket.maximum_applications &&
        implementation.runtime_counters.applications <
            ticket.preconditioner_application_base +
                ticket.maximum_applications &&
        iteration < ticket.maximum_applications;
    // prepare_batch() already cold-certified every borrowed service identity;
    // the ticket binds that proof to the exact plan generation and application
    // budget.  Do not rescan the hierarchy on every Krylov application.
    Status local = valid_ticket
                       ? Status{}
                       : Status{StatusCode::invalid_plan, kMgApply};
    if (local) {
      local = !valid_field(residual, implementation.spec.patch.cells) ||
                      !valid_field(as_const(correction),
                                   implementation.spec.patch.cells) ||
                      detail::field_views_overlap(residual, correction) ||
                      implementation.services.workspace->overlaps_storage(
                          residual) ||
                      implementation.services.workspace->overlaps_storage(
                          correction)
                  ? Status{StatusCode::invalid_plan, kMgApply}
                  : Status{};
    }
    const Status epoch = enter_prepared_halo_epoch(implementation);
    if (local && !epoch) local = epoch;
    implementation.lowest = -1;
    const Status agreed = consensus(implementation, local);
    if (!agreed) {
      close_prepared_halo_epoch(implementation, false,
                                implementation.lowest);
      return agreed;
    }
    return apply_impl(residual, correction, true);
  });
}

Status NativeCartesianMgPlan::set_apply_profiling(bool enabled) noexcept {
  if (implementation_ == nullptr) return {StatusCode::invalid_plan, kMgPlan};
  implementation_->apply_profile = {};
  implementation_->apply_profile.enabled = enabled;
  implementation_->apply_profile.level_count = implementation_->levels.size();
  implementation_->profile_halo_slots = {};
  if (enabled) {
    // Qualify attribution once at the cold opt-in boundary. Duplicate borrowed
    // halos cannot be charged to two levels, even if a future solver accepts
    // that service layout. This affects telemetry only, never solver validity.
    const std::size_t levels = std::min(implementation_->levels.size(),
                                        implementation_->profile_halo_slots.size());
    for (std::size_t level = 0U; level < levels; ++level) {
      const auto* halo = profile_halo(*implementation_, level);
      implementation_->profile_halo_slots[level] = halo != nullptr;
      if (halo == nullptr) implementation_->apply_profile.complete = false;
      for (std::size_t previous = 0U; halo != nullptr && previous < level;
           ++previous) {
        if (halo == profile_halo(*implementation_, previous)) {
          implementation_->profile_halo_slots[previous] = false;
          implementation_->profile_halo_slots[level] = false;
          implementation_->apply_profile.complete = false;
        }
      }
    }
  }
  return {};
}

const MgApplyProfile& NativeCartesianMgPlan::apply_profile() const noexcept {
  static const MgApplyProfile empty{};
  return implementation_ == nullptr ? empty : implementation_->apply_profile;
}

}  // namespace hundun
