// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "types.hpp"

#include <array>
#include <cmath>
#include <cstddef>

namespace hundun::detail::metric {

struct Face {
  Real3 area{};          // Integrated area vector S [m^2], owner to neighbour.
  Real3 centre{};        // Bilinear midpoint [m].
  double coefficient{};  // |S|^2 / (S . d) [m], d = neighbour - owner.
  Real3 remainder{};     // S - coefficient * d [m^2].
};

inline Real3 difference(Real3 a, Real3 b) noexcept {
  return {a.x-b.x, a.y-b.y, a.z-b.z};
}

inline double dot(Real3 a, Real3 b) noexcept {
  return a.x*b.x + a.y*b.y + a.z*b.z;
}

inline Real3 cross(Real3 a, Real3 b) noexcept {
  return {a.y*b.z-a.z*b.y, a.z*b.x-a.x*b.z, a.x*b.y-a.y*b.x};
}

inline bool finite(Real3 v) noexcept {
  return std::isfinite(v.x) && std::isfinite(v.y) && std::isfinite(v.z);
}

// Ring order (00,10,11,01) follows the right hand rule. On a warped
// bilinear patch the diagonal cross gives the integral of the normal,
// and the four-corner mean is the point at (1/2,1/2). No diagonal split.
// Reverse both winding and centres when swapping owners. Leave out
// untouched on a degenerate, folded or wrongly oriented face.
[[nodiscard]] inline bool build_face(const std::array<Real3,4>& p, Real3 owner,
                                     Real3 neighbour, Face& out) noexcept {
  const Real3 twice = cross(difference(p[2],p[0]), difference(p[3],p[1]));
  const Real3 s{.5*twice.x, .5*twice.y, .5*twice.z};
  const Real3 d = difference(neighbour,owner);
  const double sd = dot(s,d);
  if (!(sd > 0.) || !std::isfinite(sd)) return false;

  // The projected bilinear Jacobian is affine. Positive corner values
  // exclude an orientation change anywhere inside the parameter square.
  for (std::size_t i=0; i<4; ++i) {
    const auto u = difference(p[(i+1)%4],p[i]);
    const auto v = difference(p[(i+3)%4],p[i]);
    const double projected = dot(cross(u,v),s);
    if (!(projected > 0.) || !std::isfinite(projected)) return false;
  }
  const double a = dot(s,s)/sd;
  if (!(a > 0.) || !std::isfinite(a)) return false;
  const Real3 t{s.x-a*d.x, s.y-a*d.y, s.z-a*d.z};
  const Real3 c{.25*((p[0].x+p[2].x)+(p[1].x+p[3].x)),
                .25*((p[0].y+p[2].y)+(p[1].y+p[3].y)),
                .25*((p[0].z+p[2].z)+(p[1].z+p[3].z))};
  if (!finite(c) || !finite(t)) return false;
  out = {s,c,a,t};
  return true;
}

// Integrated grad(phi) . S. Supply phi_neighbour - phi_owner and a
// physical-space face gradient. Diffusivity and signs belong to the caller.
inline double gradient_flux(const Face& f, double jump, Real3 gradient) noexcept {
  return f.coefficient*jump + dot(f.remainder,gradient);
}

}  // namespace hundun::detail::metric
