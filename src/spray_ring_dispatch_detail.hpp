// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "spray_migration_detail.hpp"
#include "spray_parcel_detail.hpp"

#include <algorithm>
#include <utility>
#include <vector>

namespace hundun::spray::detail {

// Fixed grid only. Bind the same ID-ordered point list on every rank before
// the local solid mask is sealed, then call seal on every rank to check all
// receiving sites. Keep just the configured meter in history.
// Use this locator only for the first checked migration of an injection step.
// Subsequent particle motion must always use the live gas locator.
class RingDispatch final : public ParcelLocationProvider {
public:
  RingDispatch(const ParcelLocationProvider& grid, int rank, int ranks) noexcept
      : grid_(grid), rank_(rank), ranks_(ranks) {}

  Status bind(DeterministicInjector& meter, const InjectorSpec& spec,
              const std::vector<RingSample>& points, portable::Revision revision) {
    const Status invalid{StatusCode::invalid_case,
                         static_cast<std::uint32_t>(ParcelOperationDetail::invalid_injector)};
    if (sealed_ || meter.configured() || points.empty() || rank_ < 0 || rank_ >= ranks_) return invalid;
    std::vector<InjectionSite> sites;
    std::vector<Destination> remote, local;
    bool supplier = false;
    for (std::size_t i = 0; i < points.size(); ++i) {
      const auto& p = points[i];
      if (i && p.id <= points[i-1].id) return invalid;
      ParcelLocation cell;
      const auto status = grid_.locate(p.position_m, revision, cell);
      if (!status) return status;
      if (cell.revision != revision || cell.owner_rank < 0 || cell.owner_rank >= ranks_)
        return invalid;
      if (!i) {
        supplier = cell.owner_rank == rank_;
        if (supplier) sites.reserve(points.size());
      }
      if (cell.owner_rank == rank_) local.push_back({p.position_m, cell.global_cell, rank_});
      if (!supplier) continue;
      sites.push_back({p, cell.global_cell});
      if (cell.owner_rank != rank_)
        remote.push_back({p.position_m, cell.global_cell, cell.owner_rank});
    }
    local_.reserve(local_.size() + local.size());
    if (supplier) {
      remote_.reserve(remote_.size() + remote.size());
      const auto status = meter.configure_ring(spec, std::move(sites));
      if (!status) return status;
      remote_.insert(remote_.end(), remote.begin(), remote.end());
    }
    local_.insert(local_.end(), local.begin(), local.end());
    return {};
  }

  // The caller agrees the status across the communicator before any trial.
  Status seal(portable::Revision revision) {
    for (const auto& site : local_) {
      ParcelLocation cell;
      const auto status = grid_.locate(site.position_m, revision, cell);
      if (!status) return status;
      if (cell.revision != revision || cell.owner_rank != rank_ || cell.global_cell != site.global_cell)
        return {StatusCode::invalid_case, static_cast<std::uint32_t>(MigrationDetail::location_mismatch)};
    }
    std::vector<Destination>().swap(local_);
    std::sort(remote_.begin(), remote_.end(), [](const auto& a, const auto& b) {
      return a.position_m < b.position_m;
    });
    sealed_ = true;
    return {};
  }

  std::size_t owned_bytes() const noexcept {
    return (remote_.capacity() + local_.capacity())*sizeof(Destination);
  }

  Status locate(const Vector3& position, portable::Revision revision,
                ParcelLocation& result) const noexcept override {
    if (!sealed_) return {StatusCode::invalid_plan, static_cast<std::uint32_t>(MigrationDetail::invalid_plan)};
    // Exact coordinates are copied into each newborn. The receiver has no
    // forwarding entry for its own cells and checks the local fluid mask.
    const auto it = std::lower_bound(remote_.begin(), remote_.end(), position,
        [](const auto& site, const auto& x) { return site.position_m < x; });
    if (it != remote_.end() && it->position_m == position) {
      result = {revision, it->global_cell, it->rank};
      return {};
    }
    return grid_.locate(position, revision, result);
  }

private:
  struct Destination {
    Vector3 position_m;
    std::uint64_t global_cell;
    int rank;
  };
  const ParcelLocationProvider& grid_;
  int rank_, ranks_;
  std::vector<Destination> remote_, local_;
  bool sealed_{};
};
}  // namespace hundun::spray::detail
