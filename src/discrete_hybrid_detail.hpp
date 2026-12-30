// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "discrete_flux_detail.hpp"

namespace hundun::detail::hybrid {

struct Trace {
  double normal;    // m/s, signed projected speed
  double pressure;  // Pa, same stage as normal
  double density;   // kg/m^3, projected upwind donor
};

// Per unit area. Keep both material contributions even at zero net mass.
// Pressure and power are bookkeeping only: the returned flux includes them.
struct Parts {
  double left{},right{};  // kg/(m^2 s), left >= 0, right <= 0
  double pressure{},power{};
  double wave{};
  bool diffusive{};
};

// Local experimental weight. The direction is physical, never an axis
// index. A tangential velocity jump alone must not trigger a shock.
inline double fraction(const GasFace& l,const GasFace& r,double ul,double ur) noexcept {
  const double m=std::max(std::abs(ul)/l.sound_speed,std::abs(ur)/r.sound_speed);
  const double dp=2.*std::abs(l.pressure_pa-r.pressure_pa)/
                  std::max(l.pressure_pa,r.pressure_pa);
  const double compression=std::max(0.,ul-ur)/std::min(l.sound_speed,r.sound_speed);
  const double t=std::min(1.,std::max({m,dp,compression}));
  return t*t*(3.-2.*t);
}

inline Parts decompose(const GasFace& l,const GasFace& r,double ul,double ur,
                       const GasFlux& f,bool hlle) noexcept {
  const double sl=f.left_speed,sr=f.right_speed;
  if(sl>=0.) return {f.mass,0.,l.pressure_pa,ul*l.pressure_pa,1.,hlle};
  if(sr<=0.) return {0.,f.mass,r.pressure_pa,ur*r.pressure_pa,1.,hlle};
  if(hlle) {
    const double a=sr/(sr-sl),b=-sl/(sr-sl);
    return {a*(ul-sl)*l.density,b*(ur-sr)*r.density,
            a*l.pressure_pa+b*r.pressure_pa,
            a*ul*l.pressure_pa+b*ur*r.pressure_pa,1.,true};
  }
  // Same two HLLC impedances as the validated incident waves. Use
  // the star material velocity for work, not the donor velocity.
  const double zl=l.density*(sl-ul),zr=r.density*(sr-ur);
  const double u=(r.pressure_pa-l.pressure_pa+zl*ul-zr*ur)/(zl-zr);
  const double p=u>=0.?l.pressure_pa+zl*(u-ul):r.pressure_pa+zr*(u-ur);
  return {std::max(f.mass,0.),std::min(f.mass,0.),p,p*u,1.,false};
}

// Caller supplies an oriented unit normal and two complete physical
// traces. On a rejected update use cell averages on *both* sides with
// low=true, synchronize the shared face and rebuild the trial from base.
template<class Plan>
inline Status flux(const Plan& plan,const GasFace& l,const GasFace& r,Real3 n,
                   Trace tr,bool low,GasFlux& f,Parts& parts) noexcept {
  const double ul=point::dot(l.velocity,n),ur=point::dot(r.velocity,n);
  const double w=low?1.:fraction(l,r,ul,ur);
  const auto status=point::flux(plan,low?GasWave::hlle:GasWave::hllc,n,l,r,f);
  if(!status) return status;
  const bool fallback=low || f.fallback!=GasFallback::none;
  parts=decompose(l,r,ul,ur,f,fallback);
  if(fallback || w==1.) return {};

  if(!(tr.pressure>0. && tr.density>0. && std::isfinite(tr.normal)))
    return {StatusCode::rejected_step,852U};
  const double m=tr.density*tr.normal;
  const double a=1.-w;
  const auto& u=tr.normal>=0.?l:r;
  const auto force=point::combine(m,u.velocity,tr.pressure,n);
  const double energy=m*(u.energy_density/u.density)+tr.normal*tr.pressure;
  f.mass=a*m+w*f.mass;
  f.momentum=point::combine(a,force,w,f.momentum);
  f.energy=a*energy+w*f.energy;
  for(std::size_t k=0;k<f.species.size;++k)
    f.species.data[k]=a*m*u.fractions.data[k]+w*f.species.data[k];

  parts.left=a*std::max(m,0.)+w*parts.left;
  parts.right=a*std::min(m,0.)+w*parts.right;
  parts.pressure=a*tr.pressure+w*parts.pressure;
  parts.power=a*tr.normal*tr.pressure+w*parts.power;
  parts.wave=w;
  if(!std::isfinite(f.mass) || !std::isfinite(f.energy) ||
     !std::isfinite(point::dot(f.momentum,f.momentum)))
    return {StatusCode::numerical_failure,852U};
  return {};
}

}  // namespace hundun::detail::hybrid
