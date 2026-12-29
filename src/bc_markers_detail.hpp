// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "mesh_hex_detail.hpp"
#include "io_block_files_detail.hpp"
#include "bc_swirl_detail.hpp"
#include "supersonic_step.hpp"

#include <mpi.h>
#include <optional>
#include <string>

namespace hundun::detail::metric {

// Geometry and physical state are separate. Solver-specific boundary
// responses consume exactly the same selected panels and reference data.
struct Zone {
  std::string name;
  std::vector<int> markers;
  int layers{1};
  double kg_s{};           // total, specified once for this physical zone
  bool normal{};           // inward direction follows each actual panel
  bool isentropic{};       // explicit static pressure with outgoing wave compatibility
  std::optional<AxisSwirl> rotation;
  GasPort port;
  std::vector<double> fractions;
};

struct Opening {
  std::uint64_t candidates{},active{};
  double area{},reference_in_kg_s{};
};

struct Selection {
  std::vector<Opening> totals;

  // Both exterior and embedded panels use the same wet-side address.
  // Six entries only on cells with a named wall or an active opening.
  int zone(int cell,int side) const noexcept {
    const int i=link(cell,side);
    return i<0 ? -1 : active[i].zone;
  }
  std::size_t size() const noexcept { return rows.size(); }
  const BlockWall& wall(int cell,int side) const noexcept {
    return materials[wall_index(link(cell,side))];
  }
  // One entry per accepted boundary face, in gas, named wall and
  // remainder order. Never add a wall load to the gas ledger twice.
  std::size_t ledger(int cell,int side) const noexcept {
    const int i=link(cell,side);
    return i<0 ? totals.size()+wall_index(i) : std::size_t(active[i].zone);
  }

  // Bind after the MPI face masks are current. Rates are distributed by
  // the area of the selected wet faces across the entire communicator.
  void bind(MPI_Comm comm,const Block& b,const std::vector<Zone>& zones,
            const BlockWalls& walls={});

  // The caller has already established zone(cell,side)>=0.
  GasPort condition(const std::vector<Zone>& zones,int cell,int side) const noexcept {
    const auto& bound=active[link(cell,side)];
    const int index=bound.zone;
    const auto& zone=zones[index];
    GasPort result=zone.port;
    result.patch_id=std::size_t(index)+1;
    result.reference.fractions={zone.fractions.data(),zone.fractions.size()};
    result.direction=bound.direction;
    if (zone.kg_s>0.) result.mass_flux_kg_m2_s=zone.kg_s/totals[index].area;
    return result;
  }
 private:
  struct Bound { int zone; Real3 direction; };
  std::vector<Bound> active;
  // Nonnegative links index active openings, -1 is the remainder,
  // -2-index addresses a wall without allocating an inlet direction.
  std::vector<BlockWall> materials;
  std::size_t wall_index(int i) const noexcept {
    return i < -1 ? std::size_t(-2-i) : materials.size()-1;
  }
  int link(int cell,int side) const noexcept {
    const int row=rows[cell];
    return row<0 ? -1 : faces[row][side];
  }
  std::vector<int> rows;
  std::vector<std::array<int,6>> faces;
};

}  // namespace hundun::detail::metric
