// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "linsys_mg_plan_detail.hpp"

namespace hundun::mg {

bool mpi_live() noexcept {
  int initialized = 0;
  int finalized = 0;
  (void)MPI_Initialized(&initialized);
  if (initialized != 0) {
    (void)MPI_Finalized(&finalized);
  }
  return initialized != 0 && finalized == 0;
}

template <class Implementation>
void destroy(Implementation* implementation) noexcept {
  if (implementation == nullptr) {
    return;
  }
  if (mpi_live() && implementation->communicator != MPI_COMM_NULL) {
    (void)MPI_Comm_free(&implementation->communicator);
  }
  delete implementation;
}

detail::MgPointBoundaryMode cold_point_boundary_mode(
    const MeshPatch& patch, Int3 global, CartesianAxis axis, bool minimum,
    MgBoundaryKind boundary) noexcept {
  const std::int32_t begin = axis == CartesianAxis::x
                                 ? patch.begin.x
                                 : (axis == CartesianAxis::y ? patch.begin.y
                                                             : patch.begin.z);
  const std::int32_t count = axis == CartesianAxis::x
                                 ? patch.cells.x
                                 : (axis == CartesianAxis::y ? patch.cells.y
                                                             : patch.cells.z);
  const std::int32_t extent = axis == CartesianAxis::x
                                  ? global.x
                                  : (axis == CartesianAxis::y
                                         ? global.y
                                         : global.z);
  // A local rank interface, and a periodic global face, are both populated
  // by the reserved one-cell halo.  Only a physical non-periodic face needs
  // a self/zero mode in the point row.
  const bool at_global = minimum ? begin == 0 : begin + count == extent;
  if (!at_global || boundary == MgBoundaryKind::periodic) {
    return detail::MgPointBoundaryMode::padded_ghost;
  }
  return boundary == MgBoundaryKind::neumann
             ? detail::MgPointBoundaryMode::self
             : detail::MgPointBoundaryMode::zero;
}

template <class Implementation>
Status build_levels(Implementation& implementation) {
  const MgWorkspaceRequirements& requirements =
      implementation.services.workspace->requirements();
  if (requirements.level_count < 2U ||
      requirements.level_count > detail::kMgMaximumLevels) {
    return {StatusCode::invalid_plan, kMgPlan};
  }
  std::size_t total_hierarchy = 0U;
  for (std::size_t level = 0U; level < requirements.level_count; ++level) {
    const MgWorkspaceLevelRequirements& required = requirements.levels[level];
    const Int3 local = required.patch.cells;
    const std::size_t cells = cell_count(local);
    if (cells == 0U || cells >
                           (std::numeric_limits<std::size_t>::max() -
                            total_hierarchy) /
                               4U) {
      return {StatusCode::invalid_plan, kMgPlan};
    }
    detail::MgLevelStorage storage;
    storage.view = {required.global_shape, local, required.coarsening,
                    required.line_axis_mask};
    storage.patch = required.patch;
    storage.coarsen_mask = required.coarsen_axis_mask;
    storage.cells = cells;
    storage.diagonal_offset = total_hierarchy;
    storage.x_faces = cell_count({local.x + 1, local.y, local.z});
    storage.y_faces = cell_count({local.x, local.y + 1, local.z});
    storage.z_faces = cell_count({local.x, local.y, local.z + 1});
    storage.x_offset = storage.diagonal_offset + cells;
    storage.y_offset = storage.x_offset + storage.x_faces;
    storage.z_offset = storage.y_offset + storage.y_faces;
    storage.volume_offset = storage.z_offset + storage.z_faces;
    storage.point_boundary_modes = {
        cold_point_boundary_mode(required.patch, required.global_shape,
                                 CartesianAxis::x, true,
                                 implementation.spec.boundaries.x_min),
        cold_point_boundary_mode(required.patch, required.global_shape,
                                 CartesianAxis::x, false,
                                 implementation.spec.boundaries.x_max),
        cold_point_boundary_mode(required.patch, required.global_shape,
                                 CartesianAxis::y, true,
                                 implementation.spec.boundaries.y_min),
        cold_point_boundary_mode(required.patch, required.global_shape,
                                 CartesianAxis::y, false,
                                 implementation.spec.boundaries.y_max),
        cold_point_boundary_mode(required.patch, required.global_shape,
                                 CartesianAxis::z, true,
                                 implementation.spec.boundaries.z_min),
        cold_point_boundary_mode(required.patch, required.global_shape,
                                 CartesianAxis::z, false,
                                 implementation.spec.boundaries.z_max)};
    implementation.levels.push_back(storage);
    total_hierarchy = storage.volume_offset + cells;
  }
  const MgWorkspaceLevelRequirements& finest = requirements.levels[0U];
  if (!same_shape(finest.global_shape,
                  implementation.spec.geometry->global_cells()) ||
      !same_shape(finest.patch.cells, implementation.spec.patch.cells) ||
      !same_shape(finest.patch.begin, implementation.spec.patch.begin)) {
    return {StatusCode::invalid_plan, kMgPlan};
  }
  implementation.strategy.coarsening = finest.coarsening;
  implementation.strategy.coarsen_mask = finest.coarsen_axis_mask;
  implementation.strategy.line_mask = finest.line_axis_mask;
  for (std::size_t level = 0U; level < implementation.levels.size();
       ++level) {
    detail::MgLevelStorage& selected = implementation.levels[level];
    selected.point_smoother =
        level + 1U < implementation.levels.size() &&
                selected.view.line_axis_mask == 0U &&
                implementation.spec.policy.point_smoother ==
                    MgPointSmootherKind::chebyshev_jacobi
            ? MgPointSmootherKind::chebyshev_jacobi
            : MgPointSmootherKind::red_black;
    selected.chebyshev_lower_spectrum_fraction =
        selected.point_smoother == MgPointSmootherKind::chebyshev_jacobi
            ? implementation.spec.policy.chebyshev_lower_spectrum_fraction
            : 0.0;
  }
  implementation.hierarchy_storage.assign(total_hierarchy, 0.0);
  implementation.inactive_hierarchy_storage.assign(total_hierarchy, 0.0);
  std::size_t maximum_values = 0U;
  std::size_t maximum_x = 0U;
  std::size_t maximum_plane = 0U;
  std::size_t maximum_extension_plane = 0U;
  for (const detail::MgLevelStorage& level : implementation.levels) {
    maximum_values = std::max(
        {maximum_values, level.cells, level.x_faces, level.y_faces,
         level.z_faces});
    const Int3 cells = level.view.local_shape;
    maximum_x = std::max(maximum_x, static_cast<std::size_t>(cells.x));
    const std::size_t nx = static_cast<std::size_t>(cells.x) + 1U;
    const std::size_t ny = static_cast<std::size_t>(cells.y) + 1U;
    const std::size_t nz = static_cast<std::size_t>(cells.z) + 1U;
    maximum_plane =
        std::max({maximum_plane, nx * ny, nx * nz, ny * nz});
    const std::size_t cx = static_cast<std::size_t>(cells.x);
    const std::size_t cy = static_cast<std::size_t>(cells.y);
    const std::size_t cz = static_cast<std::size_t>(cells.z);
    maximum_extension_plane = std::max(
        {maximum_extension_plane, cy * cz, (cx + 2U) * cz,
         (cx + 2U) * (cy + 2U)});
  }
  if (maximum_values == 0U || maximum_x == 0U || maximum_plane == 0U ||
      maximum_extension_plane == 0U ||
      maximum_values >
          (std::numeric_limits<std::size_t>::max() - 2U * maximum_plane) /
              2U) {
    return {StatusCode::invalid_plan, kMgPlan};
  }
  implementation.coefficient_tensor_values = maximum_values;
  implementation.coefficient_tensor_plane = maximum_plane;
  implementation.point_boundary_zero_storage.assign(maximum_x, 0.0);
  implementation.coefficient_tensor_storage.assign(
      2U * maximum_values + 2U * maximum_plane, 0.0);
  implementation.prolongation_extension_send.assign(
      2U * maximum_extension_plane, 0.0);
  implementation.prolongation_extension_receive.assign(
      2U * maximum_extension_plane, 0.0);
  return {};
}

template void destroy(NativeCartesianMgPlan::Impl* implementation) noexcept;

}  // namespace hundun::mg

namespace hundun {

using namespace mg;

NativeCartesianMgPlan::~NativeCartesianMgPlan() noexcept { release(); }

NativeCartesianMgPlan::NativeCartesianMgPlan(
    NativeCartesianMgPlan&& other) noexcept
    : implementation_(std::exchange(other.implementation_, nullptr)) {}

NativeCartesianMgPlan& NativeCartesianMgPlan::operator=(
    NativeCartesianMgPlan&& other) noexcept {
  if (this != &other) {
    release();
    implementation_ = std::exchange(other.implementation_, nullptr);
  }
  return *this;
}

void NativeCartesianMgPlan::release() noexcept {
  destroy(std::exchange(implementation_, nullptr));
}

Status NativeCartesianMgPlan::compile(const NativeCartesianMgSpec& spec,
                                      MgRuntimeServices services,
                                      MgCoefficientViews coefficients,
                                      NativeCartesianMgPlan& out,
                                      MgPlanCounters* counters) noexcept {
  Strategy strategy{};
  Status local = validate_compile(spec, services, coefficients, strategy);
  if (local) {
    local = validate_runtime_communicators(spec, services);
  }
  int raw_lowest = -1;
  Status agreed = raw_consensus(spec.communicator, local, &raw_lowest);
  if (!agreed) {
    if (out.implementation_ != nullptr) {
      out.implementation_->lowest = raw_lowest;
    }
    return agreed;
  }
  agreed = services.reductions->consensus(local);
  if (!agreed) {
    if (out.implementation_ != nullptr) {
      out.implementation_->lowest =
          services.reductions->lowest_failing_rank();
    }
    return agreed;
  }
  if (local) {
    const MgWorkspaceRequirements& required =
        services.workspace->requirements();
    local = services.level_halos.size + 1U != required.level_count
                ? Status{StatusCode::invalid_plan, kMgPlan}
                : Status{};
    if (local) {
      for (std::size_t level = 0U; level < services.level_halos.size;
           ++level) {
        if (services.level_halos.data[level] == nullptr ||
            !services.level_halos.data[level]->ready()) {
          local = {StatusCode::invalid_plan, kMgPlan};
          break;
        }
      }
    }
    if (local) {
      const MgWorkspaceRequirements& required =
          services.workspace->requirements();
      local = required.execution_revision == 0U ||
                      required.collective_fingerprint == 0U ||
                      required.fingerprint == 0U
                  ? Status{StatusCode::invalid_plan, kMgPlan}
                  : Status{};
    }
  }
  agreed = services.reductions->consensus(local);
  if (!agreed) {
    return agreed;
  }
  const MgWorkspaceLevelRequirements& required_finest =
      services.workspace->requirements().levels[0U];
  strategy.coarsening = required_finest.coarsening;
  strategy.coarsen_mask = required_finest.coarsen_axis_mask;
  strategy.line_mask = required_finest.line_axis_mask;
  const PlanFingerprint structural = structural_contract(spec, strategy);
  agreed = services.reductions->consensus_contract(structural);
  if (!agreed) {
    if (out.implementation_ != nullptr) {
      out.implementation_->lowest =
          services.reductions->lowest_failing_rank();
    }
    return agreed;
  }
  std::uint64_t next_symbolic = 0U;
  std::uint64_t next_rebuild = 0U;
  local = counters != nullptr &&
                  (!increment(counters->symbolic_builds, next_symbolic) ||
                   !increment(counters->hierarchy_rebuilds, next_rebuild))
              ? Status{StatusCode::invalid_plan, kMgCounter}
              : Status{};
  agreed = services.reductions->consensus(local);
  if (!agreed) {
    return agreed;
  }
  Impl* candidate = new (std::nothrow) Impl;
  local = candidate == nullptr ? Status{StatusCode::allocation_failure, 0U}
                               : Status{};
  agreed = services.reductions->consensus(local);
  if (!agreed) {
    delete candidate;
    return agreed;
  }
  candidate->spec = spec;
  candidate->services = services;
  candidate->coefficients = coefficients;
  candidate->strategy = strategy;
  candidate->rank = 0;
  candidate->size = 1;
  try {
    candidate->level_halo_table.assign(
        services.level_halos.data,
        services.level_halos.data + services.level_halos.size);
    candidate->level_halo_identities.reserve(
        candidate->level_halo_table.size());
    for (const HaloEngine* halo : candidate->level_halo_table) {
      candidate->level_halo_identities.push_back(
          halo == nullptr ? 0U : halo->instance_identity());
    }
    if (spec.activity.cells.size != 0U) {
      candidate->activity_cells.assign(
          spec.activity.cells.data,
          spec.activity.cells.data + spec.activity.cells.size);
      candidate->activity_x_faces.assign(
          spec.activity.x_faces.data,
          spec.activity.x_faces.data + spec.activity.x_faces.size);
      candidate->activity_y_faces.assign(
          spec.activity.y_faces.data,
          spec.activity.y_faces.data + spec.activity.y_faces.size);
      candidate->activity_z_faces.assign(
          spec.activity.z_faces.data,
          spec.activity.z_faces.data + spec.activity.z_faces.size);
      candidate->spec.activity = {
          {candidate->activity_cells.data(), candidate->activity_cells.size()},
          {candidate->activity_x_faces.data(),
           candidate->activity_x_faces.size()},
          {candidate->activity_y_faces.data(),
           candidate->activity_y_faces.size()},
          {candidate->activity_z_faces.data(),
           candidate->activity_z_faces.size()},
          spec.activity.local_fingerprint,
          spec.activity.collective_fingerprint};
    }
  } catch (const std::bad_alloc&) {
    local = {StatusCode::allocation_failure, 0U};
  } catch (...) {
    local = {StatusCode::invalid_plan, kMgPlan};
  }
  agreed = services.reductions->consensus(local);
  if (!agreed) {
    destroy(candidate);
    return agreed;
  }
  candidate->services.level_halos = {
      candidate->level_halo_table.data(), candidate->level_halo_table.size()};
  candidate->finest_halo_object = services.finest_halo;
  candidate->reductions_object = services.reductions;
  candidate->workspace_object = services.workspace;
  candidate->finest_halo_identity = services.finest_halo->instance_identity();
  candidate->reductions_identity = services.reductions->instance_identity();
  candidate->workspace_binding_identity =
      services.workspace->binding_identity();
  candidate->workspace_fingerprint = services.workspace->fingerprint();
  candidate->workspace_collective_fingerprint =
      services.workspace->collective_fingerprint();
  candidate->workspace_storage = services.workspace->storage_address();
  candidate->workspace_storage_doubles =
      services.workspace->storage_doubles();
  std::uint64_t next_external_collectives =
      counters == nullptr ? 0U : counters->blocking_collectives;
  std::uint64_t next_external_bytes =
      counters == nullptr ? 0U : counters->collective_logical_bytes;
  const int rank_status =
      MPI_Comm_rank(spec.communicator, &candidate->rank);
  const int size_status =
      MPI_Comm_size(spec.communicator, &candidate->size);
  const int duplicate_status =
      MPI_Comm_dup(spec.communicator, &candidate->communicator);
  const int error_handler_status =
      duplicate_status == MPI_SUCCESS
          ? MPI_Comm_set_errhandler(candidate->communicator, MPI_ERRORS_RETURN)
          : MPI_SUCCESS;
  local = rank_status == MPI_SUCCESS && size_status == MPI_SUCCESS &&
                  duplicate_status == MPI_SUCCESS &&
                  error_handler_status == MPI_SUCCESS
              ? Status{}
              : Status{StatusCode::mpi_failure, kMgCollective};
  agreed = services.reductions->consensus(local);
  if (!agreed) {
    destroy(candidate);
    return agreed;
  }
  try {
    local = build_levels(*candidate);
  } catch (const std::bad_alloc&) {
    local = {StatusCode::allocation_failure, 0U};
  } catch (...) {
    local = {StatusCode::invalid_plan, kMgPlan};
  }
  agreed = services.reductions->consensus(local);
  if (!agreed) {
    destroy(candidate);
    return agreed;
  }
  // Level construction is local and allocating.  No rank may enter the
  // replicated/coefficient collectives until every rank has completed it.
  local = initialize_replicated_coarse(
      *candidate, counters, next_external_collectives, next_external_bytes);
  if (local) {
    local = prepare_diagonal_shortcut(*candidate, candidate->hierarchy_storage.data(),
                                      candidate->diagonal_shortcut);
  }
  if (local && !candidate->diagonal_shortcut) {
    local = build_coarse_coefficients(*candidate,
                                      candidate->hierarchy_storage.data());
  }
  if (local && !candidate->diagonal_shortcut) {
    local = validate_certified_hierarchy(*candidate,
                                         candidate->hierarchy_storage.data());
  }
  agreed = consensus(*candidate, local);
  if (!agreed) {
    destroy(candidate);
    return agreed;
  }
  if (candidate->replicated_coarse && !candidate->diagonal_shortcut) {
    local = build_replicated_operator(*candidate,
                                      candidate->hierarchy_storage.data(),
                                      candidate->replicated_operator_active);
    if (!local) {
      destroy(candidate);
      return local;
    }
    std::copy(candidate->replicated_operator_active.begin(),
              candidate->replicated_operator_active.end(),
              candidate->replicated_operator_inactive.begin());
  }
  candidate->generation = 1U;
  candidate->symbolic = public_symbolic_fingerprint(spec, strategy);
  candidate->numeric = make_numeric_fingerprint(spec.coefficients,
                                                candidate->symbolic);
  candidate->hierarchy = make_hierarchy_fingerprint(
      candidate->symbolic, spec.coefficients, candidate->generation);
  candidate->runtime_counters.symbolic_builds = 1U;
  candidate->runtime_counters.hierarchy_rebuilds = 1U;
  candidate->lowest = -1;
  out.release();
  out.implementation_ = candidate;
  if (counters != nullptr) {
    counters->symbolic_builds = next_symbolic;
    counters->hierarchy_rebuilds = next_rebuild;
    counters->blocking_collectives = next_external_collectives;
    counters->collective_logical_bytes = next_external_bytes;
  }
  return {};
}

Status NativeCartesianMgPlan::update_coefficients(
    LinearIdentity next_identity, MgCoefficientIdentity identity,
    MgCoefficientViews coefficients,
    MgPlanCounters* counters) noexcept {
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kMgPlan};
  }
  Impl& implementation = *implementation_;
  detail::LocalElapsedTimer refill_timer(implementation.runtime_counters.refill_nanoseconds);
  Status local = validate_borrowed_services(implementation);
  Status agreed = implementation.services.reductions->consensus(local);
  implementation.lowest =
      implementation.services.reductions->lowest_failing_rank();
  if (!agreed) {
    return agreed;
  }
  const bool locally_unchanged =
      identity.revision == implementation.spec.coefficients.revision &&
      identity.fingerprint == implementation.spec.coefficients.fingerprint &&
      next_identity.fingerprint == implementation.spec.identity.fingerprint;
  std::uint64_t contract = UINT64_C(1469598103934665603);
  contract = mix(contract, next_identity.symbolic);
  contract = mix(contract, next_identity.hierarchy);
  // The workspace and composite identity are rank-local bindings: an odd or
  // otherwise non-divisible Cartesian decomposition legitimately gives
  // different local workspace shapes/fingerprints.  Their exact values are
  // validated below against each rank's compiled plan; the collective
  // contract can require presence, but must not require bitwise equality.
  contract = mix(contract, next_identity.workspace != 0U);
  contract = mix(contract, next_identity.fingerprint != 0U);
  contract = mix(contract, next_identity.numeric != 0U);
  contract = mix(contract, identity.revision != 0U);
  contract = mix(contract, identity.fingerprint != 0U);
  // Exact coefficient/storage identities are rank-local.  The collective
  // contract requires every rank to choose the same lifecycle branch while
  // local validation below retains exact identity matching.
  contract = mix(contract, locally_unchanged ? 1U : 0U);
  agreed = implementation.services.reductions->consensus_contract(
      finish(contract));
  implementation.lowest =
      implementation.services.reductions->lowest_failing_rank();
  if (!agreed) {
    return agreed;
  }
  double global_change = 0.0;
  double local_change = identity.maximum_relative_change;
  local = !valid_identity(next_identity) ||
                         next_identity.symbolic !=
                             implementation.spec.identity.symbolic ||
                         next_identity.workspace !=
                             implementation.spec.identity.workspace ||
                         identity.revision == 0U ||
                         identity.fingerprint == 0U ||
                         !std::isfinite(identity.maximum_relative_change) ||
                         identity.maximum_relative_change < 0.0
                     ? Status{StatusCode::numerical_failure, kMgCoefficient}
                     : Status{};
  agreed = implementation.services.reductions->checked_max(
      {&local_change, 1U}, {&global_change, 1U}, local);
  implementation.lowest =
      implementation.services.reductions->lowest_failing_rank();
  if (!agreed) {
    return agreed;
  }
  const bool unchanged = locally_unchanged;
  if (unchanged) {
    implementation.lowest = -1;
    return {};
  }
  local = valid_coefficients(coefficients, implementation.spec.patch.cells)
              ? Status{}
              : Status{StatusCode::numerical_failure, kMgCoefficient};
  agreed = consensus(implementation, local);
  if (!agreed) {
    return agreed;
  }
  std::uint64_t next_refresh = 0U;
  std::uint64_t next_rebuild = implementation.runtime_counters.hierarchy_rebuilds;
  RevisionToken next_generation = implementation.generation;
  const bool rebuild =
      global_change >
      implementation.spec.policy.coefficient_change_rebuild_ratio;
  local = !increment(implementation.runtime_counters.numeric_refreshes,
                     next_refresh) ||
                  (rebuild &&
                   (!increment(next_rebuild, next_rebuild) ||
                    !increment(implementation.generation, next_generation)))
              ? Status{StatusCode::invalid_plan, kMgCounter}
              : Status{};
  if (counters != nullptr && local) {
    std::uint64_t ignored = 0U;
    if (!increment(counters->numeric_refreshes, ignored) ||
        (rebuild &&
         !increment(counters->hierarchy_rebuilds, ignored))) {
      local = {StatusCode::invalid_plan, kMgCounter};
    }
  }
  agreed = consensus(implementation, local);
  if (!agreed) {
    return agreed;
  }
  const MgCoefficientViews previous_coefficients = implementation.coefficients;
  bool next_diagonal_shortcut = false;
  implementation.coefficients = coefficients;
  local = prepare_diagonal_shortcut(implementation,
      implementation.inactive_hierarchy_storage.data(), next_diagonal_shortcut);
  implementation.coefficients = previous_coefficients;
  if (!local) return local;
  std::uint64_t next_external_collectives =
      counters == nullptr ? 0U : counters->blocking_collectives;
  std::uint64_t next_external_bytes =
      counters == nullptr ? 0U : counters->collective_logical_bytes;
  if (implementation.replicated_coarse && !next_diagonal_shortcut) {
    const std::size_t logical_bytes =
        implementation.replicated_global_cells *
        kReplicatedOperatorWidth * sizeof(double);
    local = counters == nullptr ||
                (add_counter(counters->blocking_collectives, 1U,
                             next_external_collectives) &&
                 add_counter(counters->collective_logical_bytes,
                             static_cast<std::uint64_t>(logical_bytes),
                             next_external_bytes))
                ? Status{}
                : Status{StatusCode::invalid_plan, kMgCounter};
    agreed = consensus(implementation, local);
    if (!agreed) {
      return agreed;
    }
  }
  implementation.coefficients = coefficients;
  if (!next_diagonal_shortcut)
    local = build_coarse_coefficients(
        implementation, implementation.inactive_hierarchy_storage.data());
  implementation.coefficients = previous_coefficients;
  agreed = consensus(implementation, local);
  if (!agreed) {
    return agreed;
  }
  if (!next_diagonal_shortcut)
    local = validate_certified_hierarchy(
        implementation, implementation.inactive_hierarchy_storage.data());
  agreed = consensus(implementation, local);
  if (!agreed) {
    return agreed;
  }
  if (implementation.replicated_coarse && !next_diagonal_shortcut) {
    local = build_replicated_operator(
        implementation, implementation.inactive_hierarchy_storage.data(),
        implementation.replicated_operator_inactive);
    agreed = consensus(implementation, local);
    if (!agreed) {
      return agreed;
    }
  }
  {
  detail::LocalElapsedTimer copy_timer(implementation.runtime_counters.copy_nanoseconds);
  std::copy(implementation.inactive_hierarchy_storage.begin(),
            implementation.inactive_hierarchy_storage.end(),
            implementation.hierarchy_storage.begin());
  if (implementation.replicated_coarse && !next_diagonal_shortcut) {
    std::copy(implementation.replicated_operator_inactive.begin(),
              implementation.replicated_operator_inactive.end(),
              implementation.replicated_operator_active.begin());
  }
  }
  implementation.coefficients = coefficients;
  implementation.diagonal_shortcut = next_diagonal_shortcut;
  implementation.spec.identity = next_identity;
  implementation.spec.coefficients = identity;
  implementation.spec.coefficients.maximum_relative_change = global_change;
  implementation.numeric =
      make_numeric_fingerprint(identity, implementation.symbolic);
  implementation.runtime_counters.numeric_refreshes = next_refresh;
  if (rebuild) {
    implementation.generation = next_generation;
    implementation.hierarchy = make_hierarchy_fingerprint(
        implementation.symbolic, identity, implementation.generation);
    implementation.runtime_counters.hierarchy_rebuilds = next_rebuild;
  }
  if (counters != nullptr) {
    ++counters->numeric_refreshes;
    if (rebuild) {
      ++counters->hierarchy_rebuilds;
    }
    if (implementation.replicated_coarse) {
      counters->blocking_collectives = next_external_collectives;
      counters->collective_logical_bytes = next_external_bytes;
    }
  }
  implementation.lowest = -1;
  return {};
}

LinearPreconditionerCertificate NativeCartesianMgPlan::certificate()
    const noexcept {
  if (implementation_ == nullptr) {
    return {};
  }
  return {implementation_->spec.identity,
          make_collective_preconditioner_fingerprint(
              implementation_->symbolic, implementation_->generation,
              implementation_->runtime_counters.numeric_refreshes),
          implementation_->spec.correction_scaling ==
                  MgCorrectionScaling::unit_linear
              ? LinearPreconditionerClass::fixed_general
              : LinearPreconditionerClass::flexible,
          LinearPreconditionerStatusScope::collective,
          LinearPreconditionerApplyLifecycle::prepared_batch};
}

std::size_t NativeCartesianMgPlan::level_count() const noexcept {
  return implementation_ == nullptr ? 0U : implementation_->levels.size();
}

Status NativeCartesianMgPlan::level(std::size_t index,
                                    MgLevelView& out) const noexcept {
  if (implementation_ == nullptr || index >= implementation_->levels.size()) {
    return {StatusCode::invalid_plan, kMgPlan};
  }
  out = implementation_->levels[index].view;
  return {};
}

bool NativeCartesianMgPlan::uses_diagonal_preconditioner() const noexcept {
  return implementation_ != nullptr && implementation_->diagonal_shortcut;
}

CoarseningKind NativeCartesianMgPlan::finest_coarsening() const noexcept {
  return implementation_ == nullptr ? CoarseningKind::full_xyz
                                    : implementation_->strategy.coarsening;
}

std::uint8_t NativeCartesianMgPlan::line_axis_mask() const noexcept {
  return implementation_ == nullptr ? 0U : implementation_->strategy.line_mask;
}

PlanFingerprint NativeCartesianMgPlan::symbolic_fingerprint() const noexcept {
  return implementation_ == nullptr ? 0U : implementation_->symbolic;
}

PlanFingerprint NativeCartesianMgPlan::numeric_fingerprint() const noexcept {
  return implementation_ == nullptr ? 0U : implementation_->numeric;
}

PlanFingerprint NativeCartesianMgPlan::hierarchy_fingerprint() const noexcept {
  return implementation_ == nullptr ? 0U : implementation_->hierarchy;
}

RevisionToken NativeCartesianMgPlan::generation() const noexcept {
  return implementation_ == nullptr ? 0U : implementation_->generation;
}

std::uintptr_t NativeCartesianMgPlan::hierarchy_storage_address()
    const noexcept {
  return implementation_ == nullptr
             ? 0U
             : reinterpret_cast<std::uintptr_t>(
                   implementation_->hierarchy_storage.data());
}

std::uintptr_t NativeCartesianMgPlan::workspace_storage_address()
    const noexcept {
  return implementation_ == nullptr
             ? 0U
             : implementation_->services.workspace->storage_address();
}

std::size_t NativeCartesianMgPlan::workspace_doubles() const noexcept {
  return implementation_ == nullptr || implementation_->levels.empty()
             ? 0U
             : implementation_->services.workspace->storage_doubles();
}

double NativeCartesianMgPlan::last_cycle_initial_residual() const noexcept {
  return implementation_ == nullptr ? 0.0 : implementation_->last_initial;
}

double NativeCartesianMgPlan::last_cycle_final_residual() const noexcept {
  return implementation_ == nullptr ? 0.0 : implementation_->last_final;
}

MgPlanCounters NativeCartesianMgPlan::counters() const noexcept {
  return implementation_ == nullptr ? MgPlanCounters{}
                                    : implementation_->runtime_counters;
}

int NativeCartesianMgPlan::lowest_failing_rank() const noexcept {
  return implementation_ == nullptr ? -1 : implementation_->lowest;
}

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
namespace detail {

struct NativeMgTestAccess {
  static void set(NativeCartesianMgPlan& plan, MgPlanCounters counters,
                  RevisionToken generation) noexcept {
    if (plan.implementation_ != nullptr) {
      plan.implementation_->runtime_counters = counters;
      plan.implementation_->generation = generation;
    }
  }

  static void reference_point_actions(NativeCartesianMgPlan& plan,
                                      bool enabled) noexcept {
    if (plan.implementation_ != nullptr) {
      plan.implementation_->reference_point_actions = enabled;
      plan.implementation_->matrix_work = {};
    }
  }

  static void reference_chebyshev_lifecycle(NativeCartesianMgPlan& plan,
                                            bool enabled) noexcept {
    if (plan.implementation_ != nullptr) {
      plan.implementation_->reference_chebyshev_lifecycle = enabled;
      plan.implementation_->matrix_work = {};
    }
  }

  static void pre_sweeps(NativeCartesianMgPlan& plan,
                         std::uint8_t sweeps) noexcept {
    if (plan.implementation_ != nullptr) {
      plan.implementation_->spec.policy.pre_sweeps = sweeps;
    }
  }

  static void skip_final_projection(NativeCartesianMgPlan& plan,
                                    bool enabled) noexcept {
    if (plan.implementation_ != nullptr) {
      plan.implementation_->skip_final_projection = enabled;
    }
  }

  static void force_chebyshev_invalid(NativeCartesianMgPlan& plan,
                                      bool enabled) noexcept {
    if (plan.implementation_ != nullptr) {
      plan.implementation_->force_chebyshev_invalid = enabled;
    }
  }

  static void cycle_failure(NativeCartesianMgPlan& plan,
                            MgCycleFailurePhase phase, std::size_t level,
                            int failing_rank, bool deferred) noexcept {
    if (plan.implementation_ != nullptr) {
      plan.implementation_->cycle_failure_phase = phase;
      plan.implementation_->cycle_failure_level = level;
      plan.implementation_->cycle_failure_rank = failing_rank;
      plan.implementation_->cycle_failure_deferred = deferred;
      plan.implementation_->cycle_failure_consumed = false;
    }
  }

  static void replicated_coarse_mode(NativeCartesianMgPlan& plan,
                                     std::uint8_t mode) noexcept {
    if (plan.implementation_ != nullptr) {
      plan.implementation_->reference_replicated_coarse = mode == 1U;
      plan.implementation_->request_replicated_coarse = mode == 2U;
    }
  }

  static bool replicated_coarse_enabled(
      const NativeCartesianMgPlan& plan) noexcept {
    return plan.implementation_ != nullptr &&
           replicated_coarse_route_enabled(*plan.implementation_);
  }

  static MgMatrixWorkCounters matrix_work(
      const NativeCartesianMgPlan& plan) noexcept {
    return plan.implementation_ == nullptr
               ? MgMatrixWorkCounters{}
               : plan.implementation_->matrix_work;
  }

  static double level_diagonal(const NativeCartesianMgPlan& plan,
                               std::size_t level,
                               std::size_t cell) noexcept {
    if (plan.implementation_ == nullptr ||
        level >= plan.implementation_->levels.size()) {
      return std::numeric_limits<double>::quiet_NaN();
    }
    const MgLevelStorage& storage = plan.implementation_->levels[level];
    if (cell >= cell_count(storage.view.local_shape)) {
      return std::numeric_limits<double>::quiet_NaN();
    }
    return block(plan.implementation_->hierarchy_storage.data(),
                 storage.diagonal_offset)[cell];
  }

  static Status prolongate_add_for_test(NativeCartesianMgPlan& plan,
                                        std::size_t fine_level,
                                        StageId stage) noexcept {
    if (plan.implementation_ == nullptr ||
        fine_level + 1U >= plan.implementation_->levels.size()) {
      return {StatusCode::invalid_plan, kMgPlan};
    }
    Status deferred{};
    const Status status =
        prolongate_add(*plan.implementation_, fine_level, stage, deferred);
    return status && !deferred ? deferred : status;
  }
};

void set_mg_runtime_counters_for_test(
    NativeCartesianMgPlan& plan, MgPlanCounters counters,
    RevisionToken generation) noexcept {
  NativeMgTestAccess::set(plan, counters, generation);
}

void set_mg_reference_point_actions_for_test(
    NativeCartesianMgPlan& plan, bool enabled) noexcept {
  NativeMgTestAccess::reference_point_actions(plan, enabled);
}

void set_mg_reference_chebyshev_lifecycle_for_test(
    NativeCartesianMgPlan& plan, bool enabled) noexcept {
  NativeMgTestAccess::reference_chebyshev_lifecycle(plan, enabled);
}

void set_mg_pre_sweeps_for_test(NativeCartesianMgPlan& plan,
                                std::uint8_t sweeps) noexcept {
  NativeMgTestAccess::pre_sweeps(plan, sweeps);
}

void set_mg_skip_final_projection_for_test(NativeCartesianMgPlan& plan,
                                           bool enabled) noexcept {
  NativeMgTestAccess::skip_final_projection(plan, enabled);
}

void set_mg_force_chebyshev_invalid_for_test(
    NativeCartesianMgPlan& plan, bool enabled) noexcept {
  NativeMgTestAccess::force_chebyshev_invalid(plan, enabled);
}

void set_mg_cycle_failure_for_test(
    NativeCartesianMgPlan& plan, MgCycleFailurePhase phase,
    std::size_t level, int failing_rank, bool deferred) noexcept {
  NativeMgTestAccess::cycle_failure(plan, phase, level, failing_rank,
                                    deferred);
}

void set_mg_replicated_coarse_mode_for_test(
    NativeCartesianMgPlan& plan, std::uint8_t mode) noexcept {
  NativeMgTestAccess::replicated_coarse_mode(plan, mode);
}

bool mg_replicated_coarse_enabled_for_test(
    const NativeCartesianMgPlan& plan) noexcept {
  return NativeMgTestAccess::replicated_coarse_enabled(plan);
}

MgMatrixWorkCounters mg_matrix_work_counters_for_test(
    const NativeCartesianMgPlan& plan) noexcept {
  return NativeMgTestAccess::matrix_work(plan);
}

double mg_level_diagonal_for_test(const NativeCartesianMgPlan& plan,
                                  std::size_t level,
                                  std::size_t cell) noexcept {
  return NativeMgTestAccess::level_diagonal(plan, level, cell);
}

Status mg_prolongate_add_for_test(NativeCartesianMgPlan& plan,
                                  std::size_t fine_level,
                                  StageId stage) noexcept {
  return NativeMgTestAccess::prolongate_add_for_test(plan, fine_level, stage);
}

}  // namespace detail
#endif

}  // namespace hundun
