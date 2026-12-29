// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "mesh_focus_detail.hpp"
#include "mesh_partition_detail.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <memory>
#include <mpi.h>
#include <utility>
#include <vector>

namespace hundun::spray::detail {

// The parcel, its gas exchange and its checkpoint must address the same cell.
// A Cartesian id is x-fastest on the global grid. A conforming block id is
// x-fastest among wet cells, in rank order, like the native gas records.
// No geometric information is inferred from consecutive wet ids.
class ParcelCells {
public:
  ParcelCells() = default;
  ParcelCells(Int3 global, MeshPatch patch) noexcept : global_(global), patch_(patch) {
    const int n[]{global.x, global.y, global.z};
    const int m[]{patch.cells.x, patch.cells.y, patch.cells.z};
    const int lo[]{patch.begin.x, patch.begin.y, patch.begin.z};
    std::size_t count = 1;
    std::uint64_t total = 1;
    for (int d = 0; d < 3; ++d) {
      if (m[d] <= 0 || n[d] < m[d] || lo[d] < 0 || lo[d] > n[d] - m[d] ||
          total > UINT64_MAX / n[d] || count > SIZE_MAX / m[d]) return;
      count *= m[d];
      total *= n[d];
    }
    total_ = total;
    count_ = count;
  }

  Status bind_wet(MPI_Comm comm, std::size_t count) noexcept {
    int rank = -1, size = 0;
    constexpr Status failure{StatusCode::mpi_failure, 26204};
    if (comm == MPI_COMM_NULL || MPI_Comm_rank(comm, &rank) != MPI_SUCCESS ||
        MPI_Comm_size(comm, &size) != MPI_SUCCESS) return failure;
    std::shared_ptr<std::vector<std::uint64_t>> offsets;
    try {
      offsets = std::make_shared<std::vector<std::uint64_t>>(std::size_t(size)+1);
    } catch (...) {}
    int ok = offsets ? 1 : 0;
    if (MPI_Allreduce(MPI_IN_PLACE, &ok, 1, MPI_INT, MPI_MIN, comm) != MPI_SUCCESS) return failure;
    if (!ok) return {StatusCode::allocation_failure, 26204};
    const std::uint64_t cells = count;
    auto& base = *offsets;
    if (MPI_Allgather(&cells, 1, MPI_UINT64_T, base.data()+1, 1, MPI_UINT64_T, comm)
        != MPI_SUCCESS) return failure;
    for (int i=0; i<size; ++i) {
      if (base[i+1] > UINT64_MAX-base[i]) return {StatusCode::invalid_plan, 26204};
      base[i+1] += base[i];
    }
    if (!base.back() || base.back() > UINT64_MAX/6)
      return {StatusCode::invalid_plan, 26204};
    rank_ = rank;
    first_ = base[rank];
    count_ = count;
    total_ = base.back();
    offsets_ = std::move(offsets);
    comm_ = comm;
    return {};
  }

  bool mapped() const noexcept { return bool(offsets_); }
  std::uint64_t first() const noexcept { return first_; }
  std::uint64_t size() const noexcept { return total_; }
  std::size_t local_size() const noexcept { return count_; }
  std::array<std::uint64_t,3> signature() const noexcept {
    if (offsets_) return {0, total_, offsets_->size()-1};
    return {std::uint64_t(global_.x),std::uint64_t(global_.y),std::uint64_t(global_.z)};
  }
  bool matches(MPI_Comm comm, int rank, int ranks) const noexcept {
    if (offsets_) return comm == comm_ && std::size_t(ranks)+1 == offsets_->size() &&
                         rank_ == rank && rank < ranks && (*offsets_)[rank] == first_;
    MeshPatch other;
    const auto same = [](Int3 a, Int3 b) { return a.x==b.x && a.y==b.y && a.z==b.z; };
    return total_ && hundun::detail::make_mesh_patch(rank, ranks, global_, other) &&
        same(patch_.begin, other.begin) && same(patch_.cells, other.cells) &&
        same(patch_.process_grid, other.process_grid) && same(patch_.process_coord, other.process_coord);
  }

  int owner(std::uint64_t id) const noexcept {
    if (id >= total_) return -1;
    if (offsets_) {
      if (id >= first_ && id-first_ < count_) return rank_;
      // Skip repeated offsets, including a completely dry partition.
      const auto& o = *offsets_;
      return int(std::upper_bound(o.begin(), o.end(), id) - o.begin() - 1);
    }
    const auto grid = patch_.process_grid;
    const int x = int(id % global_.x);
    id /= global_.x;
    const int y = int(id % global_.y);
    const int z = int(id / global_.y);
    return partition::owner(0,x,global_.x,grid.x) + grid.x *
        (partition::owner(1,y,global_.y,grid.y) + grid.y * partition::owner(2,z,global_.z,grid.z));
  }

  bool local(std::uint64_t id, std::size_t& slot) const noexcept {
    if (id >= total_) return false;
    if (offsets_) {
      if (id < first_ || id-first_ >= count_) return false;
      slot = std::size_t(id - first_);
      return true;
    }
    const auto n = patch_.cells, b = patch_.begin;
    const int x = int(id % global_.x) - b.x;
    id /= global_.x;
    const int y = int(id % global_.y) - b.y;
    const int z = int(id / global_.y) - b.z;
    if (x < 0 || y < 0 || z < 0 || x >= n.x || y >= n.y || z >= n.z) return false;
    slot = x + n.x * (std::size_t(y) + n.y * std::size_t(z));
    return true;
  }

private:
  Int3 global_{};
  MeshPatch patch_{};
  std::shared_ptr<const std::vector<std::uint64_t>> offsets_;
  MPI_Comm comm_{MPI_COMM_NULL};
  int rank_{-1};
  std::uint64_t total_{}, first_{};
  std::size_t count_{};
};

}  // namespace hundun::spray::detail
