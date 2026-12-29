// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "mesh_metric_detail.hpp"
#include "physics.hpp"

#include <array>
#include <cmath>

namespace hundun::detail::metric {

// Columns d[k] are the positive minus negative face midpoints [m]
// of the same cell. G is the physical velocity gradient, velocity first.
// Only the directional filter uses D; the integral volume is unchanged.
[[nodiscard]] inline Status vreman(const VelocityGradient& gradient,
                                   const std::array<Real3,3>& d,double coefficient,
                                   double& kinematic_m2_s) noexcept {
  constexpr Status failure{StatusCode::numerical_failure,2404U};
  const double jacobian=dot(d[0],cross(d[1],d[2]));
  if (!(jacobian>0.) || !std::isfinite(jacobian) ||
      !(coefficient>=0.) || !std::isfinite(coefficient))
    return {StatusCode::invalid_plan,2401U};
  const auto& g=gradient.value;
  double norm{};
  for (double x:g) norm+=x*x;
  if (!std::isfinite(norm)) return failure;
  if (norm==0. || coefficient==0.) {
    kinematic_m2_s=0.;
    return {};
  }

  // beta=(GD)(GD)^T. Sum squared minors of GD instead of subtracting
  // nearly equal products of beta entries at a rank-one shear.
  auto increment=[&](Real3 a) {
    return Real3{g[0]*a.x+g[1]*a.y+g[2]*a.z,
                 g[3]*a.x+g[4]*a.y+g[5]*a.z,
                 g[6]*a.x+g[7]*a.y+g[8]*a.z};
  };
  const auto x=increment(d[0]),y=increment(d[1]),z=increment(d[2]);
  const auto xy=cross(x,y),xz=cross(x,z),yz=cross(y,z);
  const double invariant=dot(xy,xy)+dot(xz,xz)+dot(yz,yz);
  const double nu=coefficient*std::sqrt(invariant/norm);
  if (!std::isfinite(nu)) return failure;
  kinematic_m2_s=nu;
  return {};
}

}  // namespace hundun::detail::metric
