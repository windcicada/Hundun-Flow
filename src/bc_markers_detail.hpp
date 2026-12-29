// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "mesh_hex_detail.hpp"
#include "supersonic_step.hpp"

#include <mpi.h>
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
  GasPort port;
  std::vector<double> fractions;
};

struct Opening {
  std::uint64_t candidates{},active{};
  double area{},reference_in_kg_s{};
};

struct Selection {
  std::vector<int> slot;    // indexed by exterior ghost, -1 means wall
  std::vector<Opening> totals;

  // Bind after the MPI face masks are current. Rates are distributed by
  // the area of the selected wet faces across the entire communicator.
  void bind(MPI_Comm comm,const Block& b,const std::vector<Zone>& zones);

  GasPort condition(const Zone& zone,int index,Real3 outward) const noexcept {
    GasPort result=zone.port;
    result.patch_id=std::size_t(index)+1;
    result.reference.fractions={zone.fractions.data(),zone.fractions.size()};
    if (zone.normal) result.direction={-outward.x,-outward.y,-outward.z};
    if (zone.kg_s>0.) result.mass_flux_kg_m2_s=zone.kg_s/totals[index].area;
    return result;
  }
};

}  // namespace hundun::detail::metric
