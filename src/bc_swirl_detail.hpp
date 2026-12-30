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

// An oriented axis in global physical coordinates. The radius is the
// reference length for the signed tangential/normal speed ratio.
struct AxisSwirl {
  Real3 center_m{}, axis{};
  double radius_m{}, tangential_to_normal{};
};

// Rotate about the declared axis, then project onto the actual tangent
// plane. Preserve the inward component before normalizing the full jet.
inline bool swirl_direction(Real3 n, Real3 axis, Real3 r, double k, Real3& out) noexcept {
  const Real3 t{axis.y*r.z-axis.z*r.y, axis.z*r.x-axis.x*r.z, axis.x*r.y-axis.y*r.x};
  const double normal = n.x*t.x+n.y*t.y+n.z*t.z;
  const Real3 d{n.x + k*(t.x-normal*n.x), n.y + k*(t.y-normal*n.y),
                n.z + k*(t.z-normal*n.z)};
  const double length = std::hypot(d.x, d.y, d.z);
  if (!(length > 0.) || !std::isfinite(length)) return false;
  out = {d.x / length, d.y / length, d.z / length};
  return true;
}

// Radius lives in the physical face. The two coordinates are (y,z),
// (x,z) or (x,y) according to the normal axis.
inline Real3 inlet_radius(const InletSwirl& law, unsigned face, double u, double v) noexcept {
  const double first = u - law.center_m[0], second = v - law.center_m[1];
  return {face < 2 ? 0. : first, face < 2 ? first : face < 4 ? 0. : second,
          face < 4 ? second : 0.};
}

inline bool inlet_direction(const InletSwirl& law, unsigned face, Real3 radius, Real3& out) noexcept {
  const auto n = inlet_normal(face);
  return swirl_direction(n,n,radius,law.tangential_to_normal/law.radius_m,out);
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
  return inlet_direction(law,face,inlet_radius(law,face,a.data[u],b.data[v]),out);
}
}  // namespace hundun::detail
