// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#pragma once

#include "linear.hpp"
#include "parallel.hpp"

#include "data_view_interval_detail.hpp"
#include "linsys_mg_detail.hpp"
#include "app_timing_detail.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <new>
#include <utility>
#include <vector>

namespace hundun::mg {

inline constexpr std::uint32_t kMgPlan = 7101U;
inline constexpr std::uint32_t kMgCoefficient = 7102U;
inline constexpr std::uint32_t kMgCollective = 7103U;
inline constexpr std::uint32_t kMgApply = 7104U;
inline constexpr std::uint32_t kMgCounter = 7105U;
inline constexpr std::size_t kReplicatedCoarseCellLimit = 4096U;
inline constexpr std::size_t kReplicatedOperatorWidth = 7U;
static_assert(kMgMaximumLevels == detail::kMgMaximumLevels,
              "MG observation and compiled hierarchy share the level bound");
struct Strategy {
  CoarseningKind coarsening{CoarseningKind::full_xyz};
  std::uint8_t coarsen_mask{detail::kMgAxisX | detail::kMgAxisY |
                            detail::kMgAxisZ};
  std::uint8_t line_mask{};
};

}  // namespace hundun::mg

namespace hundun {

struct NativeCartesianMgPlan::Impl {
  MPI_Comm communicator{MPI_COMM_NULL};
  NativeCartesianMgSpec spec{};
  MgRuntimeServices services{};
  // Service objects remain caller-owned and must outlive the plan. Only this
  // pointer table is copied, so the caller's Span backing storage may change.
  std::vector<HaloEngine*> level_halo_table;
  std::vector<std::uintptr_t> level_halo_identities;
  HaloEngine* finest_halo_object{};
  ReductionEngine* reductions_object{};
  MgWorkspace* workspace_object{};
  std::uintptr_t finest_halo_identity{};
  std::uintptr_t reductions_identity{};
  RevisionToken workspace_binding_identity{};
  PlanFingerprint workspace_fingerprint{};
  PlanFingerprint workspace_collective_fingerprint{};
  std::uintptr_t workspace_storage{};
  std::size_t workspace_storage_doubles{};
  MgCoefficientViews coefficients{};
  std::vector<detail::MgLevelStorage> levels;
  std::vector<double> hierarchy_storage;
  std::vector<double> inactive_hierarchy_storage;
  bool diagonal_shortcut{};
  // Cold-owned positive-zero row storage used by physical Dirichlet point
  // rows.  Its capacity covers every local x extent, so the hot kernel can
  // use a resolved pointer without a per-cell mode branch or a literal
  // reconstruction.
  std::vector<double> point_boundary_zero_storage;
  std::vector<std::uint8_t> activity_cells;
  std::vector<std::uint8_t> activity_x_faces;
  std::vector<std::uint8_t> activity_y_faces;
  std::vector<std::uint8_t> activity_z_faces;
  // Compile/update-only storage for conservative tensor aggregation.  The
  // first two blocks are ping-pong fields; the final two are MPI planes.
  // Keeping it on the plan makes numeric refresh allocation-free.
  std::vector<double> coefficient_tensor_storage;
  std::size_t coefficient_tensor_values{};
  std::size_t coefficient_tensor_plane{};
  // Trilinear prolongation extends face halos in fixed axis order.  Two send
  // and two receive planes cover both directions of one axis without hot
  // allocation or a global gather.
  std::vector<double> prolongation_extension_send;
  std::vector<double> prolongation_extension_receive;
  mg::Strategy strategy{};
  MgPlanCounters runtime_counters{};
  MgApplyProfile apply_profile{};
  std::array<bool, kMgMaximumLevels> profile_halo_slots{};
  // A small point-smoother coarse level may be replicated on every rank.
  // All descriptor maps, packed layouts, and numeric workspaces are cold-owned
  // here so that the eligible apply path has no ownership or allocation work.
  bool replicated_coarse{};
  Int3 replicated_global_shape{};
  std::size_t replicated_global_cells{};
  std::vector<std::int32_t> replicated_descriptors;
  std::vector<int> replicated_rhs_counts;
  std::vector<int> replicated_rhs_displacements;
  std::vector<int> replicated_operator_counts;
  std::vector<int> replicated_operator_displacements;
  std::vector<int> replicated_owner;
  std::vector<std::size_t> replicated_owner_local;
  std::vector<std::size_t> replicated_owner_order;
  std::vector<std::uint8_t> replicated_owner_parity;
  std::vector<std::size_t> replicated_neighbors;
  std::vector<double> replicated_rhs_local;
  std::vector<double> replicated_rhs_gather;
  std::vector<double> replicated_rhs_global;
  std::vector<double> replicated_solution;
  RevisionToken replicated_solution_revision{};
  std::vector<double> replicated_snapshot;
  std::vector<double> replicated_action;
  std::vector<double> replicated_operator_local;
  std::vector<double> replicated_operator_gather;
  std::vector<double> replicated_operator_active;
  std::vector<double> replicated_operator_inactive;
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  bool reference_point_actions{};
  bool reference_chebyshev_lifecycle{};
  bool reference_replicated_coarse{};
  bool request_replicated_coarse{};
  bool skip_final_projection{};
  bool force_chebyshev_invalid{};
  detail::MgCycleFailurePhase cycle_failure_phase{
      detail::MgCycleFailurePhase::none};
  std::size_t cycle_failure_level{};
  int cycle_failure_rank{-1};
  bool cycle_failure_deferred{};
  bool cycle_failure_consumed{};
  mutable detail::MgMatrixWorkCounters matrix_work{};
#endif
  PlanFingerprint symbolic{};
  PlanFingerprint numeric{};
  PlanFingerprint hierarchy{};
  RevisionToken generation{};
  double last_initial{};
  double last_final{};
  int rank{};
  int size{};
  int lowest{-1};
  bool prepared_halo_epoch{};
  Status prepared_halo_deferred{};
};

}  // namespace hundun

namespace hundun::mg {

std::uint64_t mix(std::uint64_t hash, std::uint64_t value) noexcept;
PlanFingerprint finish(std::uint64_t hash) noexcept;
bool same_shape(Int3 left, Int3 right) noexcept;
std::size_t cell_count(Int3 shape) noexcept;
bool valid_identity(LinearIdentity identity) noexcept;
bool valid_field(ConstFieldView field, Int3 shape) noexcept;
bool valid_coefficients(MgCoefficientViews coefficients,
                        Int3 cells) noexcept;
PlanFingerprint structural_contract(const NativeCartesianMgSpec& spec,
                                    Strategy strategy) noexcept;
PlanFingerprint public_symbolic_fingerprint(
    const NativeCartesianMgSpec& spec, Strategy strategy) noexcept;
PlanFingerprint make_numeric_fingerprint(MgCoefficientIdentity identity,
                                         PlanFingerprint symbolic) noexcept;
PlanFingerprint make_hierarchy_fingerprint(
    PlanFingerprint symbolic, MgCoefficientIdentity identity,
    RevisionToken generation) noexcept;
PlanFingerprint make_collective_preconditioner_fingerprint(
    PlanFingerprint symbolic, RevisionToken generation,
    std::uint64_t numeric_refreshes) noexcept;
Status validate_compile(const NativeCartesianMgSpec& spec,
                        MgRuntimeServices services,
                        MgCoefficientViews coefficients,
                        Strategy& strategy) noexcept;
bool increment(std::uint64_t current, std::uint64_t& next) noexcept;
Status raw_consensus(MPI_Comm communicator, Status local,
                     int* lowest = nullptr) noexcept;
Status validate_runtime_communicators(const NativeCartesianMgSpec& spec,
                                      MgRuntimeServices services) noexcept;
void profile_add(MgApplyProfile& profile, std::uint64_t& total,
                 std::uint64_t value) noexcept;
template <class Implementation>
Status validate_borrowed_services(const Implementation& implementation) noexcept;
template <class Implementation>
void destroy(Implementation* implementation) noexcept;
template <class Implementation>
Status consensus(Implementation& implementation, Status local) noexcept;
bool add_counter(std::uint64_t current, std::uint64_t amount,
                 std::uint64_t& next) noexcept;
template <class Implementation>
Status initialize_replicated_coarse(Implementation& implementation,
                                    MgPlanCounters* external,
                                    std::uint64_t& external_collectives,
                                    std::uint64_t& external_bytes) noexcept;
template <class Implementation>
Status project_constant(Implementation& implementation, std::size_t level,
                        FieldView field) noexcept;
std::size_t flat(Int3 shape, Int3 cell) noexcept;
std::size_t face_flat(Int3 extents, Int3 face) noexcept;
template <class Implementation>
Status build_coarse_coefficients(Implementation& implementation,
                                 double* base) noexcept;
template <class Implementation>
Status validate_certified_hierarchy(const Implementation& implementation,
                                    const double* base,
                                    bool finest_only = false) noexcept;
template <class Implementation>
Status prepare_diagonal_shortcut(Implementation& implementation,
                                 double* base, bool& selected) noexcept;
template <class Implementation>
Status build_replicated_operator(Implementation& implementation,
                                  const double* base,
                                  std::vector<double>& target) noexcept;
template <class Implementation>
HaloEngine* halo_for(Implementation& implementation,
                     std::size_t level) noexcept;
template <class Implementation>
Status exchange_level_slot(Implementation& implementation, std::size_t level,
                           MgWorkspaceSlot slot, FieldView& field,
                           StageId stage) noexcept;
template <class Implementation>
Status exchange_solution(Implementation& implementation, std::size_t level,
                         FieldView& solution, StageId stage) noexcept;
double level_neighbor(ConstFieldView field, const MeshPatch& patch,
                      Int3 global, Int3 cell, CartesianAxis axis,
                      int direction, MgBoundaryKind minimum,
                      MgBoundaryKind maximum) noexcept;
template <class Implementation>
void apply_level_matrix(const Implementation& implementation,
                        std::size_t level_index, ConstFieldView input,
                        FieldView output) noexcept;
template <class Implementation>
bool point_retained_defect_enabled(
    const Implementation& implementation) noexcept;
template <class Implementation>
Status point_smooth(Implementation& implementation, std::size_t level_index,
                    std::uint32_t sweeps, bool reverse,
                    bool retain_final_matrix_action,
                    StageId& stage,
                    Status& deferred) noexcept;
template <class Implementation>
Status smooth(Implementation& implementation, std::size_t level,
              std::uint32_t sweeps, bool reverse,
              bool retain_final_matrix_action, StageId& stage,
              Status& deferred) noexcept;
template <class Implementation>
Status compute_residual(Implementation& implementation,
                        std::size_t level_index, StageId& stage) noexcept;
template <class Implementation>
Status restrict_residual(Implementation& implementation,
                         std::size_t fine_index, StageId& stage) noexcept;
template <class Implementation>
Status prolongate_add(Implementation& implementation,
                      std::size_t fine_index, StageId& stage,
                      Status& deferred) noexcept;
template <class Implementation>
Status replicated_coarse_solve(Implementation& implementation,
                               std::size_t level_index,
                               std::uint32_t sweeps, bool reverse,
                               StageId& stage, Status& deferred) noexcept;
template <class Implementation>
bool replicated_coarse_route_enabled(
    const Implementation& implementation) noexcept;
template <class Implementation>
Status mg_cycle(Implementation& implementation, std::size_t level,
                std::uint8_t cycle_counter, StageId& stage,
                Status& deferred) noexcept;

class MgProfileElapsedTimer {
 public:
  MgProfileElapsedTimer(MgApplyProfile& profile, std::uint64_t& total) noexcept
      : profile_(profile), total_(total), begin_(Clock::now()) {}
  ~MgProfileElapsedTimer() noexcept {
    const auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(
        Clock::now() - begin_).count();
    if (elapsed < 0) {
      profile_.complete = false;
    } else {
      profile_add(profile_, total_, static_cast<std::uint64_t>(elapsed));
    }
  }
  MgProfileElapsedTimer(const MgProfileElapsedTimer&) = delete;
  MgProfileElapsedTimer& operator=(const MgProfileElapsedTimer&) = delete;

 private:
  using Clock = std::chrono::steady_clock;
  MgApplyProfile& profile_;
  std::uint64_t& total_;
  Clock::time_point begin_;
};

template <class Implementation, class Work>
auto observe_mg_phase(Implementation& implementation, std::size_t level,
                      MgPhaseProfile MgLevelApplyProfile::*member,
                      Work&& work) noexcept -> decltype(work()) {
  auto& profile = implementation.apply_profile;
  if (!profile.enabled) return work();
  auto& phase = profile.levels[level].*member;
  profile_add(profile, phase.calls, 1U);
  MgProfileElapsedTimer elapsed(profile, phase.nanoseconds);
  return work();
}

}  // namespace hundun::mg
