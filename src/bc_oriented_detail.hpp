// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "mesh_metric_detail.hpp"
#include "supersonic_face_detail.hpp"
#include "supersonic_sweep_detail.hpp"

#include <cmath>

namespace hundun::detail {

// Explicit inviscid opening. Use global velocities, an outward unit normal
// and the actual RK stage time. The caller owns flux.species and multiplies
// the outward flux by the physical area once. The cell is always on the left.
[[nodiscard]] inline Status oriented_port(
    const SupersonicGas& gas, const GasPort& port, Real3 outward,
    const GasFace& gas_cell, GasFlux& flux, const GasControl& control,
    double time_s, bool marked=false, PortMaterial* origin=nullptr) noexcept {
  const double n2=metric::dot(outward,outward);
  if (!std::isfinite(n2) || std::abs(n2-1.)>1.e-12 ||
      control.acoustic || gas_wall(port.kind))
    return {StatusCode::invalid_plan,851U};

  // Choose the larger of the xy and yz projections to avoid a small divisor.
  const double length=std::sqrt(n2);
  const Real3 n{outward.x/length,outward.y/length,outward.z/length};
  const Real3 v=std::abs(n.x)>std::abs(n.z) ? Real3{-n.y,n.x,0.} : Real3{0.,-n.z,n.y};
  const double scale=1./std::sqrt(metric::dot(v,v));
  const Real3 t{scale*v.x,scale*v.y,scale*v.z};
  const Real3 b=metric::cross(n,t);
  auto local=[&](Real3 u) {
    return Real3{metric::dot(u,n),metric::dot(u,t),metric::dot(u,b)};
  };

  auto cell=gas_cell;
  cell.velocity=local(cell.velocity);
  auto boundary=port;
  if (boundary.drive.size && cell.velocity.x<cell.sound_speed) {
    const auto status=drive_port(gas.thermo(),time_s,boundary);
    if (!status) return status;
  }
  boundary.reference.velocity=local(boundary.reference.velocity);
  boundary.direction=local(boundary.direction);

  auto left=cell, right=cell;
  PortMaterial source{};
  auto status=gas_boundary(gas,boundary,0,+1,cell,left,right,&source);
  if (!status) return status;
  const auto wave=gas_wave(control,true,marked);
  status=gas_interface(gas,wave,{1.,0.,0.},left,right,false,left,right,flux);
  if (!status) return status;

  // Momentum is the only vector flux. Energy includes both tangential speeds.
  const auto m=flux.momentum;
  flux.momentum={n.x*m.x+t.x*m.y+b.x*m.z,
                 n.y*m.x+t.y*m.y+b.y*m.z,
                 n.z*m.x+t.z*m.y+b.z*m.z};
  if (origin) *origin=source;
  return {};
}

}  // namespace hundun::detail
