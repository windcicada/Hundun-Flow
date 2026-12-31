// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "discrete_gradient_detail.hpp"
#include "discrete_projection_detail.hpp"
#include "supersonic_flux.hpp"

#include <cmath>

namespace hundun::detail::block_response {

// Same-stage pressure increment on a wet pair. The three arrays include
// ghost slots. n points P -> N, h is the implicit stage diagonal in seconds.
// Freeze density and sound, apply the momentum lift once and retain the
// spatial pressure filter even for h=0. t is the weight of N.
[[nodiscard]] inline bool project(const metric::Block& b,const metric::Panel& f,Real3 n,
                                 double h,const GasFace* cells,const double* dp,const Real3* dg,
                                 double& dun,double& dpf,double& t) noexcept {
  if(!cells || !dp || !dg || !b.wet[f.p] || !b.wet[f.q] || !(h>=0.)) return false;
  const auto d=metric::difference(b.centre[f.q],b.centre[f.p]);
  if(!(metric::dot(f.face.area,d)>0. && metric::dot(f.face.area,n)>0.)) return false;
  t=metric::weight(b,f);
  const auto& l=cells[f.p];
  const auto& r=cells[f.q];
  if(!(t>=0. && t<=1. && l.density>0. && r.density>0. &&
       l.sound_speed>0. && r.sound_speed>0.)) return false;
  const auto gl=dg[f.p],gr=dg[f.q];
  const double jump=dp[f.q]-dp[f.p];
  const auto m=projection::metric({f.face.area,d,t},{l.density,gl},{r.density,gr},jump,0.);
  const double sound=(1.-t)*l.sound_speed+t*r.sound_speed;
  const double lift=(1.-t)*metric::dot(gl,n)/l.density+t*metric::dot(gr,n)/r.density;
  dun=-h*lift-.5*m.jump/(m.density*sound);

  // Traction uses the skew face trace, not the centre-line defect.
  const auto x=metric::difference(f.face.centre,b.centre[f.p]);
  const Real3 skew{x.x-t*d.x,x.y-t*d.y,x.z-t*d.z};
  dpf=dp[f.p]+t*jump+metric::dot(gl,skew)+t*metric::dot(metric::difference(gr,gl),skew);
  return std::isfinite(dun) && std::isfinite(dpf);
}

[[nodiscard]] inline bool project(const metric::Block& b,const metric::Panel& f,Real3 n,
                                 double h,const GasFace* cells,const double* dp,const Real3* dg,
                                 double& dun,double& dpf) noexcept {
  double t{};
  return project(b,f,n,h,cells,dp,dg,dun,dpf,t);
}

// Outward flux increment per unit area. Use the recovered centre donor
// selected by the base un (P at zero). A new physical sweep must reselect
// on reversal. pf is the trial face pressure, independent of the donor EOS.
[[nodiscard]] inline bool flux(const GasFace& donor,Real3 n,double un,double pf,
                              double dun,double dpf,GasFlux& out) noexcept {
  const auto y=out.species;
  if(!(donor.density>0. && pf>0.) || y.size!=donor.fractions.size ||
     (y.size && (!y.data || !donor.fractions.data || y.data==donor.fractions.data))) return false;
  const auto u=donor.velocity;
  const double dm=donor.density*dun;
  out={};
  out.species=y;
  out.mass=dm;
  out.momentum={dm*u.x+dpf*n.x,dm*u.y+dpf*n.y,dm*u.z+dpf*n.z};
  out.energy=(donor.energy_density+pf)*dun+un*dpf;
  for(std::size_t k=0;k<y.size;++k) {
    y.data[k]=dm*donor.fractions.data[k];
    if(!std::isfinite(y.data[k])) return false;
  }
  return std::isfinite(dm) && metric::finite(out.momentum) && std::isfinite(out.energy);
}

}  // namespace hundun::detail::block_response
