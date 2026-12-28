// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "spray_mechanics_detail.hpp"
#include "discrete_cartesian_detail.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace hundun::detail {
inline bool parcel_local_index(const CartesianGeometryPlan &geometry,
                               const MeshPatch &patch, std::array<bool, 3> periodic,
                               ConstFieldView view, Int3 global, Int3 &out) noexcept {
  const auto n = geometry.global_cells();
  int index[]{global.x - patch.begin.x, global.y - patch.begin.y,
              global.z - patch.begin.z};
  const int extent[]{patch.cells.x, patch.cells.y, patch.cells.z};
  const int ghosts[]{view.ghosts.x, view.ghosts.y, view.ghosts.z};
  const int global_extent[]{n.x, n.y, n.z};
  for (unsigned d = 0; d < 3; ++d) {
    if (periodic[d]) {
      if (index[d] < -ghosts[d]) index[d] += global_extent[d];
      else if (index[d] >= extent[d] + ghosts[d]) index[d] -= global_extent[d];
    }
    if (index[d] < -ghosts[d] || index[d] >= extent[d] + ghosts[d])
      return false;
  }
  out = {index[0], index[1], index[2]};
  return true;
}

// Whole-cell walls only. A missing donor is a failed trial, not a wall.
// Segment tests use the same periodic image as the parcel trajectory.
class ParcelMask {
public:
  ParcelMask() = default;
  ParcelMask(const CartesianGeometryPlan &grid, MeshPatch patch,
             std::array<bool,3> periodic, ConstFieldView mask)
      : grid_(&grid), patch_(patch), periodic_(periodic), mask_(mask) {}
  explicit operator bool() const noexcept { return grid_ != nullptr; }
  bool lookup(Int3 global, bool &fluid) const noexcept {
    Int3 local;
    if (!parcel_local_index(*grid_, patch_, periodic_, mask_, global, local))
      return false;
    fluid = mask_.unchecked(local, 0) == 1;
    return true;
  }
  bool active(Int3 local) const noexcept {
    return !grid_ || mask_.unchecked(local, 0) == 1;
  }

  // A trilinear donor centre and the sampling point can be separated by
  // at most one grid plane on each axis. Visit crossings in ray order. At
  // an edge examine both face neighbours, so diagonally touching regions
  // cannot exchange through a solid corner. A hit at the endpoint is OK.
  bool visible(Int3 donor, spray::Vector3 point, bool &fluid) const noexcept {
    if (!lookup(donor, fluid)) return false;
    if (!fluid) return true;
    const auto n = grid_->global_cells();
    const int extent[]{n.x,n.y,n.z};
    int cell[]{donor.x, donor.y, donor.z}, next[3]{};
    double cross[3]{2,2,2};
    for (unsigned d = 0; d < 3; ++d) {
      auto x = point[d];
      const auto &axis = grid_->axis(static_cast<CartesianAxis>(d));
      const auto face = axis.faces();
      const double centre = axis.centres().data[cell[d]];
      if (periodic_[d]) {
        const double length = face.data[face.size - 1] - face.data[0];
        x -= std::round((x - centre) / length) * length;
      }
      const bool upper = x > centre;
      const double wall = face.data[cell[d] + unsigned(upper)];
      if (upper ? x <= wall : x >= wall) continue;
      cross[d] = (wall - centre) / (x - centre);
      next[d] = cell[d] + (upper ? 1 : -1);
      if (next[d] < 0 || next[d] == extent[d]) {
        if (!periodic_[d]) return false;
        next[d] = upper ? 0 : extent[d] - 1;
      }
    }
    for (;;) {
      const double t = std::min({cross[0], cross[1], cross[2]});
      constexpr double eps = 128 * std::numeric_limits<double>::epsilon();
      if (t >= 1 - eps) return true;
      unsigned hit = 0;
      for (unsigned d = 0; d < 3; ++d)
        if (cross[d] <= t + eps) hit |= 1u << d;
      for (unsigned bits = hit; bits; bits = (bits - 1) & hit) {
        const Int3 target{bits & 1 ? next[0] : cell[0],
                          bits & 2 ? next[1] : cell[1],
                          bits & 4 ? next[2] : cell[2]};
        if (!lookup(target, fluid)) return false;
        if (!fluid) return true;
      }
      for (unsigned d = 0; d < 3; ++d)
        if (hit & (1u << d)) {
          cell[d] = next[d];
          cross[d] = 2;
        }
    }
  }

  // For an unconstrained integrator probe only, extend from its fluid
  // owner to the first face. Neither the trajectory nor the deposited
  // source uses this extension.
  bool project(std::uint64_t owner, spray::Vector3 &position,
               double limit) const noexcept {
    const auto n = grid_->global_cells();
    const int extent[]{n.x,n.y,n.z};
    for (unsigned d = 0; d < 3; ++d) {
      const int cell = int(owner % extent[d]);
      owner /= extent[d];
      const auto faces = grid_->axis(static_cast<CartesianAxis>(d)).faces();
      double low = faces.data[cell], high = faces.data[cell + 1];
      if (periodic_[d]) {
        const double length = faces.data[faces.size - 1] - faces.data[0];
        const double shift = std::round((position[d] - (low + high) * .5) / length) * length;
        low += shift;
        high += shift;
      }
      const double x = std::clamp(position[d], low, high);
      if (!std::isfinite(x) || std::abs(position[d] - x) > limit)
        return false;
      position[d] = x;
    }
    return owner == 0;
  }

private:
  const CartesianGeometryPlan *grid_{};
  MeshPatch patch_{};
  std::array<bool,3> periodic_{};
  ConstFieldView mask_{};
};
} // namespace hundun::detail
