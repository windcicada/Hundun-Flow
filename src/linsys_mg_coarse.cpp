// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "linsys_mg_plan_detail.hpp"

namespace hundun::mg {

bool add_counter(std::uint64_t current, std::uint64_t amount,
                 std::uint64_t& next) noexcept {
  if (amount > std::numeric_limits<std::uint64_t>::max() - current) {
    return false;
  }
  next = current + amount;
  return true;
}

template <class Implementation>
Status record_replicated_collective(Implementation& implementation,
                                    std::size_t logical_bytes) noexcept {
  std::uint64_t next_calls = 0U;
  std::uint64_t next_bytes = 0U;
  if (!increment(implementation.runtime_counters.blocking_collectives,
                 next_calls) ||
      !add_counter(implementation.runtime_counters.collective_logical_bytes,
                   static_cast<std::uint64_t>(logical_bytes), next_bytes)) {
    return {StatusCode::invalid_plan, kMgCounter};
  }
  implementation.runtime_counters.blocking_collectives = next_calls;
  implementation.runtime_counters.collective_logical_bytes = next_bytes;
  return {};
}

template <class Implementation>
Status initialize_replicated_coarse(Implementation& implementation,
                                    MgPlanCounters* external,
                                    std::uint64_t& external_collectives,
                                    std::uint64_t& external_bytes) noexcept {
  if (implementation.size <= 1 || implementation.levels.empty()) {
    return {};
  }
  const detail::MgLevelStorage& coarse = implementation.levels.back();
  const std::size_t global_cells = cell_count(coarse.view.global_shape);
  const std::size_t local_cells = coarse.cells;
  if (coarse.view.line_axis_mask != 0U || global_cells == 0U ||
      global_cells > kReplicatedCoarseCellLimit || local_cells == 0U ||
      local_cells > static_cast<std::size_t>(std::numeric_limits<int>::max()) ||
      global_cells > static_cast<std::size_t>(std::numeric_limits<int>::max()) ||
      global_cells > std::numeric_limits<std::size_t>::max() /
                          kReplicatedOperatorWidth) {
    return {};
  }

  const std::size_t rank_count = static_cast<std::size_t>(implementation.size);
  Status local{};
  try {
    implementation.replicated_global_shape = coarse.view.global_shape;
    implementation.replicated_global_cells = global_cells;
    implementation.replicated_descriptors.assign(rank_count * 6U, 0);
    implementation.replicated_rhs_counts.assign(rank_count, 0);
    implementation.replicated_rhs_displacements.assign(rank_count, 0);
    implementation.replicated_operator_counts.assign(rank_count, 0);
    implementation.replicated_operator_displacements.assign(rank_count, 0);
  } catch (const std::bad_alloc&) {
    local = {StatusCode::allocation_failure, 0U};
  } catch (...) {
    local = {StatusCode::invalid_plan, kMgPlan};
  }
  Status agreed = consensus(implementation, local);
  if (!agreed) return agreed;

  const std::array<std::int32_t, 6U> descriptor{
      coarse.patch.begin.x, coarse.patch.begin.y, coarse.patch.begin.z,
      coarse.patch.cells.x, coarse.patch.cells.y, coarse.patch.cells.z};
  const std::size_t descriptor_bytes = rank_count * 6U * sizeof(std::int32_t);
  std::uint64_t descriptor_collectives = external_collectives;
  std::uint64_t descriptor_bytes_total = external_bytes;
  local = external == nullptr ||
                  (add_counter(external_collectives, 1U,
                               descriptor_collectives) &&
                   add_counter(external_bytes,
                               static_cast<std::uint64_t>(descriptor_bytes),
                               descriptor_bytes_total))
              ? Status{}
              : Status{StatusCode::invalid_plan, kMgCounter};
  if (local && external != nullptr) {
    external_collectives = descriptor_collectives;
    external_bytes = descriptor_bytes_total;
  }
  agreed = consensus(implementation, local);
  if (!agreed) return agreed;
  local = record_replicated_collective(implementation, descriptor_bytes);
  agreed = consensus(implementation, local);
  if (!agreed) return agreed;
  const int mpi_status = MPI_Allgather(
      descriptor.data(), static_cast<int>(descriptor.size()), MPI_INT32_T,
      implementation.replicated_descriptors.data(),
      static_cast<int>(descriptor.size()), MPI_INT32_T,
      implementation.communicator);
  agreed = consensus(
      implementation,
      mpi_status == MPI_SUCCESS
          ? Status{}
          : Status{StatusCode::mpi_failure, kMgCollective});
  if (!agreed) return agreed;

  const Int3 global = coarse.view.global_shape;
  std::vector<int> owners;
  std::vector<std::size_t> owner_local;
  std::vector<std::size_t> owner_order;
  std::vector<std::uint8_t> owner_parity;
  try {
    owners.assign(global_cells, -1);
    owner_local.assign(global_cells, 0U);
    owner_order.assign(global_cells, 0U);
    owner_parity.assign(global_cells, 0U);
  } catch (const std::bad_alloc&) {
    local = {StatusCode::allocation_failure, 0U};
  } catch (...) {
    local = {StatusCode::invalid_plan, kMgPlan};
  }
  agreed = consensus(implementation, local);
  if (!agreed) return agreed;

  bool exact_cover = true;
  int rhs_displacement = 0;
  int operator_displacement = 0;
  for (int rank = 0; rank < implementation.size && exact_cover; ++rank) {
    const std::size_t offset = static_cast<std::size_t>(rank) * 6U;
    const Int3 begin{implementation.replicated_descriptors[offset + 0U],
                     implementation.replicated_descriptors[offset + 1U],
                     implementation.replicated_descriptors[offset + 2U]};
    const Int3 cells{implementation.replicated_descriptors[offset + 3U],
                     implementation.replicated_descriptors[offset + 4U],
                     implementation.replicated_descriptors[offset + 5U]};
    const std::size_t owned_cells = cell_count(cells);
    if (owned_cells == 0U || begin.x < 0 || begin.y < 0 || begin.z < 0 ||
        begin.x > global.x || begin.y > global.y || begin.z > global.z ||
        cells.x > global.x - begin.x || cells.y > global.y - begin.y ||
        cells.z > global.z - begin.z ||
        owned_cells > static_cast<std::size_t>(std::numeric_limits<int>::max()) ||
        owned_cells >
            (static_cast<std::size_t>(std::numeric_limits<int>::max()) /
             kReplicatedOperatorWidth) ||
        rhs_displacement > std::numeric_limits<int>::max() -
                               static_cast<int>(owned_cells) ||
        operator_displacement >
            std::numeric_limits<int>::max() -
                static_cast<int>(owned_cells * kReplicatedOperatorWidth)) {
      exact_cover = false;
      break;
    }
    implementation.replicated_rhs_counts[rank] = static_cast<int>(owned_cells);
    implementation.replicated_rhs_displacements[rank] = rhs_displacement;
    implementation.replicated_operator_counts[rank] =
        static_cast<int>(owned_cells * kReplicatedOperatorWidth);
    implementation.replicated_operator_displacements[rank] =
        operator_displacement;
    rhs_displacement += static_cast<int>(owned_cells);
    operator_displacement += static_cast<int>(owned_cells *
                                               kReplicatedOperatorWidth);
    for (std::int32_t k = 0; k < cells.z; ++k) {
      for (std::int32_t j = 0; j < cells.y; ++j) {
        for (std::int32_t i = 0; i < cells.x; ++i) {
          const Int3 global_cell{begin.x + i, begin.y + j, begin.z + k};
          const std::size_t global_index = flat(global, global_cell);
          if (global_index >= owners.size() || owners[global_index] != -1) {
            exact_cover = false;
            break;
          }
          owners[global_index] = rank;
          const std::size_t local_index = flat(cells, {i, j, k});
          owner_local[global_index] = local_index;
          owner_order[static_cast<std::size_t>(
              implementation.replicated_rhs_displacements[rank]) +
                      local_index] = global_index;
          owner_parity[global_index] =
              static_cast<std::uint8_t>((i + j + k) & 1);
        }
        if (!exact_cover) break;
      }
      if (!exact_cover) break;
    }
  }
  if (exact_cover) {
    exact_cover = std::all_of(
        owners.begin(), owners.end(), [](int owner) noexcept { return owner >= 0; });
  }
  if (!exact_cover || rhs_displacement != static_cast<int>(global_cells) ||
      operator_displacement !=
          static_cast<int>(global_cells * kReplicatedOperatorWidth)) {
    // Descriptor mismatch is an ordinary eligibility failure.  The existing
    // distributed route remains the complete plan and no replicated state is
    // published.
    implementation.replicated_descriptors.clear();
    implementation.replicated_rhs_counts.clear();
    implementation.replicated_rhs_displacements.clear();
    implementation.replicated_operator_counts.clear();
    implementation.replicated_operator_displacements.clear();
    return {};
  }

  const std::size_t operator_bytes =
      global_cells * kReplicatedOperatorWidth * sizeof(double);
  std::uint64_t operator_collectives = external_collectives;
  std::uint64_t operator_bytes_total = external_bytes;
  local = external == nullptr ||
                  (add_counter(external_collectives, 1U,
                               operator_collectives) &&
                   add_counter(external_bytes,
                               static_cast<std::uint64_t>(operator_bytes),
                               operator_bytes_total))
              ? Status{}
              : Status{StatusCode::invalid_plan, kMgCounter};
  if (local && external != nullptr) {
    external_collectives = operator_collectives;
    external_bytes = operator_bytes_total;
  }
  agreed = consensus(implementation, local);
  if (!agreed) return agreed;

  try {
    implementation.replicated_owner = std::move(owners);
    implementation.replicated_owner_local = std::move(owner_local);
    implementation.replicated_owner_order = std::move(owner_order);
    implementation.replicated_owner_parity = std::move(owner_parity);
    implementation.replicated_neighbors.assign(global_cells * 6U,
                                               global_cells);
    implementation.replicated_rhs_local.assign(local_cells, 0.0);
    implementation.replicated_rhs_gather.assign(global_cells, 0.0);
    implementation.replicated_rhs_global.assign(global_cells, 0.0);
    implementation.replicated_solution.assign(global_cells, 0.0);
    implementation.replicated_snapshot.assign(global_cells + 1U, 0.0);
    implementation.replicated_action.assign(global_cells, 0.0);
    implementation.replicated_operator_local.assign(
        local_cells * kReplicatedOperatorWidth, 0.0);
    implementation.replicated_operator_gather.assign(
        global_cells * kReplicatedOperatorWidth, 0.0);
    implementation.replicated_operator_active.assign(
        global_cells * kReplicatedOperatorWidth, 0.0);
    implementation.replicated_operator_inactive.assign(
        global_cells * kReplicatedOperatorWidth, 0.0);
  } catch (const std::bad_alloc&) {
    local = {StatusCode::allocation_failure, 0U};
  } catch (...) {
    local = {StatusCode::invalid_plan, kMgPlan};
  }
  agreed = consensus(implementation, local);
  if (!agreed) return agreed;
  const auto neighbor_index = [&](Int3 cell, CartesianAxis axis,
                                  int direction) noexcept -> std::size_t {
    Int3 selected = cell;
    std::int32_t* coordinate = axis == CartesianAxis::x
                                   ? &selected.x
                                   : (axis == CartesianAxis::y ? &selected.y
                                                               : &selected.z);
    const std::int32_t extent = axis == CartesianAxis::x
                                    ? global.x
                                    : (axis == CartesianAxis::y ? global.y
                                                                : global.z);
    *coordinate += direction;
    if (*coordinate >= 0 && *coordinate < extent) {
      return flat(global, selected);
    }
    const MgBoundaryKind minimum =
        axis == CartesianAxis::x
            ? implementation.spec.boundaries.x_min
            : (axis == CartesianAxis::y ? implementation.spec.boundaries.y_min
                                        : implementation.spec.boundaries.z_min);
    const MgBoundaryKind maximum =
        axis == CartesianAxis::x
            ? implementation.spec.boundaries.x_max
            : (axis == CartesianAxis::y ? implementation.spec.boundaries.y_max
                                        : implementation.spec.boundaries.z_max);
    const MgBoundaryKind selected_boundary =
        direction < 0 ? minimum : maximum;
    if (selected_boundary == MgBoundaryKind::periodic) {
      *coordinate = direction < 0 ? extent - 1 : 0;
      return flat(global, selected);
    }
    if (selected_boundary == MgBoundaryKind::neumann) {
      *coordinate = direction < 0 ? 0 : extent - 1;
      return flat(global, selected);
    }
    return global_cells;
  };
  for (std::int32_t k = 0; k < global.z; ++k) {
    for (std::int32_t j = 0; j < global.y; ++j) {
      for (std::int32_t i = 0; i < global.x; ++i) {
        const Int3 cell{i, j, k};
        const std::size_t index = flat(global, cell) * 6U;
        implementation.replicated_neighbors[index + 0U] =
            neighbor_index(cell, CartesianAxis::x, -1);
        implementation.replicated_neighbors[index + 1U] =
            neighbor_index(cell, CartesianAxis::x, 1);
        implementation.replicated_neighbors[index + 2U] =
            neighbor_index(cell, CartesianAxis::y, -1);
        implementation.replicated_neighbors[index + 3U] =
            neighbor_index(cell, CartesianAxis::y, 1);
        implementation.replicated_neighbors[index + 4U] =
            neighbor_index(cell, CartesianAxis::z, -1);
        implementation.replicated_neighbors[index + 5U] =
            neighbor_index(cell, CartesianAxis::z, 1);
      }
    }
  }
  implementation.replicated_coarse = true;
  return {};
}

template <class Implementation>
Status build_replicated_operator(Implementation& implementation,
                                  const double* base,
                                  std::vector<double>& target) noexcept {
  if (!implementation.replicated_coarse || base == nullptr ||
      implementation.levels.empty()) {
    return {};
  }
  const detail::MgLevelStorage& coarse = implementation.levels.back();
  const Int3 cells = coarse.view.local_shape;
  const Int3 x_extents{cells.x + 1, cells.y, cells.z};
  const Int3 y_extents{cells.x, cells.y + 1, cells.z};
  const Int3 z_extents{cells.x, cells.y, cells.z + 1};
  const double* const diagonal = detail::block(base, coarse.diagonal_offset);
  const double* const x = detail::block(base, coarse.x_offset);
  const double* const y = detail::block(base, coarse.y_offset);
  const double* const z = detail::block(base, coarse.z_offset);
  Status local = coarse.cells == implementation.replicated_rhs_counts[
                                    implementation.rank] &&
                         target.size() == implementation.replicated_global_cells *
                                              kReplicatedOperatorWidth
                     ? Status{}
                     : Status{StatusCode::invalid_plan, kMgPlan};
  Status agreed = consensus(implementation, local);
  if (!agreed) return agreed;
  for (std::int32_t k = 0; k < cells.z; ++k) {
    for (std::int32_t j = 0; j < cells.y; ++j) {
      for (std::int32_t i = 0; i < cells.x; ++i) {
        const Int3 cell{i, j, k};
        const std::size_t local_index = flat(cells, cell);
        const std::size_t row = local_index * kReplicatedOperatorWidth;
        implementation.replicated_operator_local[row + 0U] =
            diagonal[local_index];
        implementation.replicated_operator_local[row + 1U] =
            x[face_flat(x_extents, cell)];
        implementation.replicated_operator_local[row + 2U] =
            x[face_flat(x_extents, {i + 1, j, k})];
        implementation.replicated_operator_local[row + 3U] =
            y[face_flat(y_extents, cell)];
        implementation.replicated_operator_local[row + 4U] =
            y[face_flat(y_extents, {i, j + 1, k})];
        implementation.replicated_operator_local[row + 5U] =
            z[face_flat(z_extents, cell)];
        implementation.replicated_operator_local[row + 6U] =
            z[face_flat(z_extents, {i, j, k + 1})];
      }
    }
  }
  local = record_replicated_collective(
      implementation,
      implementation.replicated_global_cells * kReplicatedOperatorWidth *
          sizeof(double));
  agreed = consensus(implementation, local);
  if (!agreed) return agreed;
  const int mpi_status = MPI_Allgatherv(
      implementation.replicated_operator_local.data(),
      implementation.replicated_operator_counts[implementation.rank],
      MPI_DOUBLE, implementation.replicated_operator_gather.data(),
      implementation.replicated_operator_counts.data(),
      implementation.replicated_operator_displacements.data(), MPI_DOUBLE,
      implementation.communicator);
  agreed = consensus(
      implementation,
      mpi_status == MPI_SUCCESS
          ? Status{}
          : Status{StatusCode::mpi_failure, kMgCollective});
  if (!agreed) return agreed;

  std::fill(target.begin(), target.end(), 0.0);
  for (std::size_t global_index = 0U;
       global_index < implementation.replicated_global_cells;
       ++global_index) {
    const int owner = implementation.replicated_owner[global_index];
    const std::size_t local_index =
        implementation.replicated_owner_local[global_index];
    const std::size_t source =
        static_cast<std::size_t>(implementation.replicated_operator_displacements[
            owner]) +
        local_index * kReplicatedOperatorWidth;
    const std::size_t destination = global_index * kReplicatedOperatorWidth;
    for (std::size_t coefficient = 0U;
         coefficient < kReplicatedOperatorWidth; ++coefficient) {
      const double value =
          implementation.replicated_operator_gather[source + coefficient];
      if (!std::isfinite(value) || value < 0.0 ||
          (coefficient == 0U && !(value > 0.0))) {
        local = {StatusCode::numerical_failure, kMgCoefficient};
      }
      target[destination + coefficient] = value;
    }
  }
  agreed = consensus(implementation, local);
  return agreed;
}

template <class Implementation>
Status replicated_coarse_solve(Implementation& implementation,
                               std::size_t level_index,
                               std::uint32_t sweeps, bool reverse,
                               StageId& stage, Status& deferred) noexcept {
  if (!implementation.replicated_coarse ||
      level_index + 1U != implementation.levels.size()) {
    return {StatusCode::invalid_plan, kMgPlan};
  }
  const detail::MgLevelStorage& coarse = implementation.levels[level_index];
  const Int3 local_cells = coarse.view.local_shape;
  FieldView rhs = implementation.services.workspace->level(
      level_index, MgWorkspaceSlot::rhs);
  FieldView solution = implementation.services.workspace->level(
      level_index, MgWorkspaceSlot::solution);
  Status local = rhs.base == nullptr || solution.base == nullptr ||
                         rhs.interior.x != local_cells.x ||
                         rhs.interior.y != local_cells.y ||
                         rhs.interior.z != local_cells.z
                     ? Status{StatusCode::invalid_plan, kMgApply}
                     : Status{};
  if (!local && deferred) deferred = local;
  const bool valid_workspace = static_cast<bool>(local);
  const bool continue_solution =
      valid_workspace && implementation.replicated_solution_revision != 0U &&
      solution.revision == implementation.replicated_solution_revision;

  for (std::int32_t k = 0; k < local_cells.z; ++k) {
    for (std::int32_t j = 0; j < local_cells.y; ++j) {
      for (std::int32_t i = 0; i < local_cells.x; ++i) {
        const std::size_t local_index = flat(local_cells, {i, j, k});
        implementation.replicated_rhs_local[local_index] =
            valid_workspace ? rhs.unchecked({i, j, k}, 0U) : 0.0;
      }
    }
  }
  local = record_replicated_collective(
      implementation,
      implementation.replicated_global_cells * sizeof(double));
  if (!local && deferred) deferred = local;
  const int mpi_status = observe_mg_phase(
      implementation, level_index, &MgLevelApplyProfile::direct_mpi, [&]() noexcept {
        return MPI_Allgatherv(
            implementation.replicated_rhs_local.data(),
            implementation.replicated_rhs_counts[implementation.rank], MPI_DOUBLE,
            implementation.replicated_rhs_gather.data(),
            implementation.replicated_rhs_counts.data(),
            implementation.replicated_rhs_displacements.data(), MPI_DOUBLE,
            implementation.communicator);
      });
  if (mpi_status != MPI_SUCCESS && deferred) {
    deferred = {StatusCode::mpi_failure, kMgCollective};
  }

  for (std::size_t global_index = 0U;
       global_index < implementation.replicated_global_cells;
       ++global_index) {
    const int owner = implementation.replicated_owner[global_index];
    const std::size_t local_index =
        implementation.replicated_owner_local[global_index];
    implementation.replicated_rhs_global[global_index] =
        mpi_status == MPI_SUCCESS
            ? implementation.replicated_rhs_gather[
                  static_cast<std::size_t>(
                      implementation.replicated_rhs_displacements[owner]) +
                  local_index]
            : 0.0;
    if (!continue_solution) {
      implementation.replicated_solution[global_index] = 0.0;
    }
  }

  const Int3 global = implementation.replicated_global_shape;
  const auto matrix_value = [&](std::size_t index,
                                const double* input) noexcept -> double {
    const double* const row = implementation.replicated_operator_active.data() +
                              index * kReplicatedOperatorWidth;
    const std::size_t* const neighbors =
        implementation.replicated_neighbors.data() + index * 6U;
    double value = row[0U] * input[index];
    value -= row[1U] * input[neighbors[0U]];
    value -= row[2U] * input[neighbors[1U]];
    value -= row[3U] * input[neighbors[2U]];
    value -= row[4U] * input[neighbors[3U]];
    value -= row[5U] * input[neighbors[4U]];
    value -= row[6U] * input[neighbors[5U]];
    return value;
  };

  local = {};
  for (std::uint32_t sweep = 0U; sweep < sweeps; ++sweep) {
    for (int pass = 0; pass < 2; ++pass) {
      const int color = (reverse ? 1 : 0) ^ (pass & 1);
      std::copy(implementation.replicated_solution.begin(),
                implementation.replicated_solution.end(),
                implementation.replicated_snapshot.begin());
      for (std::size_t order = 0U;
           order < implementation.replicated_global_cells; ++order) {
        const std::size_t global_index =
            implementation.replicated_owner_order[order];
        if (implementation.replicated_owner_parity[global_index] != color) {
          continue;
        }
        const double* const row =
            implementation.replicated_operator_active.data() +
            global_index * kReplicatedOperatorWidth;
        const double action = matrix_value(
            global_index, implementation.replicated_snapshot.data());
        implementation.replicated_action[global_index] = action;
        const double update =
            0.72 *
            (implementation.replicated_rhs_global[global_index] - action) /
            row[0U];
        implementation.replicated_solution[global_index] += update;
      }
    }
  }
  // Keep the same stage namespace as the reference coarse point smoother:
  // one initial exchange plus one exchange after every non-final color.
  const std::uint64_t exchanges =
      sweeps == 0U ? 1U : 1U + 2U * static_cast<std::uint64_t>(sweeps) - 1U;
  if (exchanges > std::numeric_limits<StageId>::max() - stage) {
    local = {StatusCode::invalid_plan, kMgApply};
  } else {
    stage = static_cast<StageId>(stage + exchanges);
  }
  if (!local && deferred) deferred = local;

  for (std::int32_t k = 0; k < local_cells.z && deferred; ++k) {
    for (std::int32_t j = 0; j < local_cells.y; ++j) {
      for (std::int32_t i = 0; i < local_cells.x; ++i) {
        const std::size_t local_index = flat(local_cells, {i, j, k});
        const std::size_t global_index = flat(
            global, {coarse.patch.begin.x + i, coarse.patch.begin.y + j,
                     coarse.patch.begin.z + k});
        if (valid_workspace) {
          solution.unchecked({i, j, k}, 0U) =
              implementation.replicated_solution[global_index];
        }
      }
    }
  }
  if (deferred && valid_workspace) {
    local = implementation.services.workspace->revise_level(
        level_index, MgWorkspaceSlot::solution);
    if (!local && deferred) {
      deferred = local;
    } else if (local) {
      solution = implementation.services.workspace->level(
          level_index, MgWorkspaceSlot::solution);
      implementation.replicated_solution_revision = solution.revision;
    }
  }
  if (!deferred || !valid_workspace) {
    implementation.replicated_solution_revision = 0U;
  }
  return {};
}

template <class Implementation>
bool replicated_coarse_route_enabled(
    const Implementation& implementation) noexcept {
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  if (implementation.reference_replicated_coarse) return false;
  if (implementation.request_replicated_coarse) {
    return implementation.replicated_coarse;
  }
#endif
  return implementation.replicated_coarse;
}

template Status initialize_replicated_coarse(NativeCartesianMgPlan::Impl& implementation,
                                    MgPlanCounters* external,
                                    std::uint64_t& external_collectives,
                                    std::uint64_t& external_bytes) noexcept;
template Status build_replicated_operator(NativeCartesianMgPlan::Impl& implementation,
                                  const double* base,
                                  std::vector<double>& target) noexcept;
template Status replicated_coarse_solve(NativeCartesianMgPlan::Impl& implementation,
                               std::size_t level_index,
                               std::uint32_t sweeps, bool reverse,
                               StageId& stage, Status& deferred) noexcept;
template bool replicated_coarse_route_enabled(
    const NativeCartesianMgPlan::Impl& implementation) noexcept;

}  // namespace hundun::mg
