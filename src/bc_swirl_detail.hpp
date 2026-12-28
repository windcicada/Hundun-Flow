// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "case.hpp"
#include "mesh.hpp"

#include <cmath>

namespace hundun::detail {

inline bool valid_swirl(const InletSwirl& s) noexcept {
  return s.radius_m > 0. && std::isfinite(s.radius_m) &&
      std::isfinite(s.center_m[0]) && std::isfinite(s.center_m[1]) &&
      std::isfinite(s.tangential_to_normal) &&
      std::isfinite(s.tangential_to_normal / s.radius_m);
}

inline Real3 inlet_normal(unsigned face) noexcept {
  const double sign = face % 2 ? -1. : 1.;
  return {face < 2 ? sign : 0., face / 2 == 1 ? sign : 0., face / 2 == 2 ? sign : 0.};
}

inline bool axial_inlet(unsigned face, Real3 dir) noexcept {
  const auto n = inlet_normal(face);
  return face < 6 && n.x == dir.x && n.y == dir.y && n.z == dir.z;
}

// Only direction depends on position. The local pressure closure supplies
// rho and U_n = G/rho. Tangential speed at r=R is ratio * U_n.
// Evaluate once per owned open face with global, nonuniform coordinates.
inline bool inlet_direction(const InletSwirl& law, const CartesianGeometryPlan& grid,
                            unsigned face, int u, int v, Real3& out) noexcept {
  const auto a = (face < 2 ? grid.y() : grid.x()).centres();
  const auto b = (face < 4 ? grid.z() : grid.y()).centres();
  if (face >= 6 || u < 0 || v < 0 || std::size_t(u) >= a.size || std::size_t(v) >= b.size)
    return false;
  const double first = a.data[u] - law.center_m[0];
  const double second = b.data[v] - law.center_m[1];
  const double k = law.tangential_to_normal / law.radius_m;
  const auto n = inlet_normal(face);
  // n cross r. For a y-normal face the two tangents are x and z.
  const Real3 r{face < 2 ? 0. : first, face < 2 ? first : face < 4 ? 0. : second,
                face < 4 ? second : 0.};
  const Real3 d{n.x + k*(n.y*r.z - n.z*r.y), n.y + k*(n.z*r.x - n.x*r.z),
                n.z + k*(n.x*r.y - n.y*r.x)};
  const double length = std::hypot(d.x, d.y, d.z);
  if (!(length > 0.) || !std::isfinite(length)) return false;
  out = {d.x / length, d.y / length, d.z / length};
  return true;
}
}  // namespace hundun::detail
