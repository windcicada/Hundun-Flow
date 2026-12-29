// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "io_mesh_blocks_detail.hpp"
#include "spray_migration_detail.hpp"

namespace hundun::detail::metric {

// The injector calls locate only for its configured coordinates. Subsequent
// tracking and restart already have a cell id and check it directly.
class BlockSites final : public spray::detail::ParcelLocationProvider {
public:
  Status bind(MPI_Comm comm, const Mesh& mesh, const std::vector<int>& wet,
              const SpraySpec& spray);
  Status locate(const spray::Vector3& position, portable::Revision revision,
                spray::detail::ParcelLocation& location) const noexcept override;
  bool contains(std::uint64_t id, const spray::Vector3& position) const noexcept;
  const spray::detail::ParcelCells& cells() const noexcept { return cells_; }
  int cell(std::uint64_t id) const noexcept {
    std::size_t i;
    return cells_.local(id, i) ? (*wet_)[i] : -1;
  }
  const Block& grid() const noexcept { return *grid_; }
  // Indexed by Block::index including the actual one-face MPI halo.
  std::uint64_t id(int p) const noexcept { return ids_[p]; }
  double length() const noexcept { return length_; }
  std::size_t owned_bytes() const noexcept {
    return ids_.capacity()*sizeof(std::uint64_t)+points_.capacity()*sizeof(Point);
  }
private:
  static constexpr auto missing = UINT64_MAX;
  struct Point {
    spray::Vector3 xyz;
    std::uint64_t id{missing};
  };
  const Block* grid_{};
  const std::vector<int>* wet_{};
  spray::detail::ParcelCells cells_;
  std::vector<std::uint64_t> ids_;
  std::vector<Point> points_;
  double length_{};
};

}  // namespace hundun::detail::metric
