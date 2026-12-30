// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat:
// windcicada | Year.M: 2026.09

#pragma once

#include "mesh.hpp"
#include "portable.hpp"
#include "spray.hpp"
#include "spray_cells_detail.hpp"
#include "spray_sgs_detail.hpp"

#include <cstddef>
#include <cstdint>
#include <mpi.h>
#include <vector>

namespace hundun::spray::detail {

inline constexpr std::size_t kParcelMigrationWireLanes = 20U + kSgsHistoryLanes;

struct ParcelMigrationValue {
  SprayParcelState parcel{};
  double tab_deformation{};
  double tab_deformation_rate_per_s{};
  std::uint64_t breakup_ordinal{};
  PersistentSgsBreakupState sgs{};
  double remaining_s{}, next_step_s{}; // transient in transit, never persisted
};

enum class MigrationDetail : std::uint32_t {
  invalid_plan = 26100U,
  invalid_value,
  invalid_owner,
  capacity_exceeded,
  duplicate_id,
  communication_failure,
  allocation_failure,
  location_mismatch,
  stale_revision,
  location_unavailable
};

struct ParcelLocation {
  portable::Revision revision{};
  std::uint64_t global_cell{};
  int owner_rank{-1};
};

class ParcelLocationProvider {
public:
  virtual ~ParcelLocationProvider() = default;
  virtual Status locate(const Vector3 &position_m, portable::Revision revision,
                        ParcelLocation &candidate) const noexcept = 0;
};

// Uniform Cartesian value fixture. The domain is half-open in every axis;
// points on an outer upper face are outlet events, never clamped into a cell.
struct CartesianParcelLocationInput {
  portable::Revision revision{};
  Vector3 origin_m{};
  Vector3 cell_width_m{1.0, 1.0, 1.0};
  Int3 global_cells{};
  int rank_count{};
};
class CartesianParcelLocationProvider final : public ParcelLocationProvider {
public:
  explicit CartesianParcelLocationProvider(
      CartesianParcelLocationInput input) noexcept
      : input_(input) {}
  Status locate(const Vector3 &position_m, portable::Revision revision,
                ParcelLocation &candidate) const noexcept override;

private:
  CartesianParcelLocationInput input_{};
};

struct ParcelMigrationReport {
  std::string_view model_id{"parcel_candidate_migration_values_v3"};
  std::uint32_t value_wire_version{
      3U}; // 24 plain-value lanes; product records carry their own version
  Status status{StatusCode::invalid_plan,
                static_cast<std::uint32_t>(MigrationDetail::invalid_plan)};
  bool available{};
  int lowest_failing_rank{-1};
  std::uint64_t input_parcels{};
  std::uint64_t output_parcels{};
  std::uint64_t outgoing_parcels{};
  std::uint64_t incoming_parcels{};
  std::uint64_t global_parcels{};
};

// Variable-size ownership exchange, separate from fixed-field Halo. configure
// allocates every buffer; prepare performs no C++ allocation. The communicator
// is borrowed and must remain alive until the plan is no longer used.
// Candidates are borrowed until the next prepare/discard/configure. This class
// never changes a committed parcel container or publishes a gas source.
// owner_global_cell must already be resolved from the physical endpoint by the
// mesh/trajectory module. This exchange validates its Cartesian range/owner,
// not position-to-cell consistency; physical geometry is not an input here.
class ParcelMigrationPlan {
public:
  ParcelMigrationPlan() noexcept = default;
  ParcelMigrationPlan(const ParcelMigrationPlan &) = delete;
  ParcelMigrationPlan &operator=(const ParcelMigrationPlan &) = delete;
  ParcelMigrationPlan(ParcelMigrationPlan &&) = delete;
  ParcelMigrationPlan &operator=(ParcelMigrationPlan &&) = delete;

  Status configure(MPI_Comm communicator, Int3 global_cells, MeshPatch patch,
                   std::size_t maximum_local_parcels,
                   std::size_t maximum_ids_per_auditor) noexcept {
    return configure(communicator, ParcelCells(global_cells, patch),
                     maximum_local_parcels, maximum_ids_per_auditor);
  }
  Status configure(MPI_Comm communicator, const ParcelCells& cells,
                   std::size_t maximum_local_parcels,
                   std::size_t maximum_ids_per_auditor) noexcept;
  Status prepare(Span<const ParcelMigrationValue> trial,
                 ParcelMigrationReport &report) noexcept;
  // Portable composition uses this checked seam. A failed query, stale
  // geometry revision or position/cell/owner mismatch discards every candidate
  // collectively before any caller can publish. Provider is borrowed per call.
  Status prepare_checked(Span<const ParcelMigrationValue> trial,
                         const ParcelLocationProvider &location,
                         portable::Revision revision,
                         ParcelMigrationReport &report) noexcept;
  Span<const ParcelMigrationValue> candidates() const noexcept {
    return available_ ? Span<const ParcelMigrationValue>{candidates_.data(),
                                                         candidates_.size()}
                      : Span<const ParcelMigrationValue>{};
  }
  void discard() noexcept {
    available_ = false;
    candidates_.clear();
  }

private:
  int owner(std::uint64_t global_cell) const noexcept;
  int auditor(ParcelId id) const noexcept;
  Status consensus(Status local, int &failing_rank) const noexcept;
  Status counts(std::size_t receive_capacity, int lanes,
                std::size_t &receive_count, int &failing_rank) noexcept;

  MPI_Comm communicator_{MPI_COMM_NULL};
  ParcelCells cells_{};
  int rank_{};
  int ranks_{};
  std::size_t local_capacity_{};
  std::size_t audit_capacity_{};
  std::vector<int> send_counts_, receive_counts_, send_offsets_,
      receive_offsets_, cursor_;
  std::vector<int> destinations_;
  std::vector<std::uint64_t> send_wire_, receive_wire_, audit_wire_;
  std::vector<ParcelId> audit_ids_;
  std::vector<ParcelMigrationValue> candidates_;
  bool available_{};
};

} // namespace hundun::spray::detail
