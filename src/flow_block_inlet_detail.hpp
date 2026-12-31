// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "mesh_metric_detail.hpp"
#include "supersonic_step.hpp"

#include <cmath>
#include <limits>

namespace hundun::detail::block_tangent {

// One fixed, subsonic mass inlet. The first row maps the same-stage
// interior variations to dp_b. The column maps dp_b to integrated outward
// fluxes. A pressure solve can apply this rank-one term without a gas buffer.
struct Inlet {
  double trial{},density{},sound{};
  Real3 mid{};
  Real3 momentum{};  // N/Pa
  double energy{};   // W/Pa
  std::size_t species{};

  [[nodiscard]] double pressure(double dr,double da,Real3 du,double dp) const noexcept {
    return trial*dp+density*dr+sound*da+metric::dot(mid,du);
  }

  [[nodiscard]] bool apply(double dr,double da,Real3 du,double dp,
                           GasFlux& flux,double& pb) const noexcept {
    const auto y=flux.species;
    if(!(trial>0.) || y.size!=species || (species && !y.data)) return false;
    pb=pressure(dr,da,du,dp);
    flux={};
    flux.species=y;
    flux.momentum={momentum.x*pb,momentum.y*pb,momentum.z*pb};
    flux.energy=energy*pb;
    for(std::size_t k=0;k<species;++k) y.data[k]=0.;
    return std::isfinite(pb) && metric::finite(flux.momentum) && std::isfinite(flux.energy);
  }
};

// Call just after point::normal_mass_inlet. Reuse the positive root and
// the complete directed velocity. S is outward, G is positive into gas.
// False declines this linearization only. Keep the physical inlet unchanged.
[[nodiscard]] inline bool inlet(const GasPort& port,const GasFace& cell,Real3 mid,
                                Real3 s,const GasFace& boundary,Inlet& out) noexcept {
  out={};
  const double area=std::sqrt(metric::dot(s,s));
  const double g=port.mass_flux_kg_m2_s;
  const double p=boundary.pressure_pa;
  if(port.kind!=GasPortKind::mass_flux_inlet || !(area>0. && g>0. && p>0. &&
     cell.pressure_pa>0. && cell.density>0. && boundary.density>0. &&
     metric::dot(port.direction,s)<0.)) return false;
  const Real3 n{s.x/area,s.y/area,s.z/area};
  const double ui=metric::dot(mid,n);
  const double ub=-g/boundary.density;
  // The branch test uses the normal, not resultant, speed. A perturbation
  // at finite-difference roundoff scale must not cross the sonic endpoint.
  const double limit=1.-std::sqrt(std::numeric_limits<double>::epsilon());
  if(!(std::abs(ui)<limit*cell.sound_speed && -ub<limit*boundary.sound_speed)) return false;

  // p_b + Z*u_bn = p_i + Z*u_in, du_bn = -u_bn*dp_b/p_b.
  const double z=cell.density*cell.sound_speed;
  const double beta=1./(1.-z*ub/p);
  const double dz=beta*(ui-ub);
  const double uv=beta*z;
  const auto v=boundary.velocity;
  // F_m = S*p_b - A*G*v and F_E = -A*G*(h_static + |v|^2/2).
  // T and Y are fixed. Tangential kinetic energy varies with the jet.
  const double rate=area*g/p;
  const Inlet row{beta,dz*cell.sound_speed,dz*cell.density,{uv*n.x,uv*n.y,uv*n.z},
                  {s.x+rate*v.x,s.y+rate*v.y,s.z+rate*v.z},rate*metric::dot(v,v),
                  boundary.fractions.size};
  if(!(beta>0.) || !std::isfinite(row.density) || !std::isfinite(row.sound) ||
     !metric::finite(row.mid) || !metric::finite(row.momentum) ||
     !std::isfinite(row.energy)) return false;
  out=row;
  return true;
}

}  // namespace hundun::detail::block_tangent
