// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "supersonic_step.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace hundun::detail::imex {

// Ordered reasons for collective MAX. The code is not a flux weight:
// a single protected face restores the full wave bound on all ranks.
inline constexpr double mach=1.,pressure=2.,compression=3.,reversal=4.,
                        sonic=5.,unclassified=6.;
inline constexpr double invalid=std::numeric_limits<double>::infinity();

inline const char* reason(double code) noexcept {
  if(code==0.) return "smooth";
  if(code==mach) return "mach";
  if(code==pressure) return "pressure";
  if(code==compression) return "compression";
  if(code==reversal) return "reversal";
  if(code==sonic) return "sonic";
  if(code==unclassified) return "unclassified";
  return "invalid";
}

// Use the half-weight contour of the existing hybrid pressure, Mach
// and compression indicators. It is a conservative switch for the
// time step only. Neither the pressure state nor sound speed is clipped.
inline double change(double p0,double p1) noexcept {
  if(!(p0>0. && p1>0. && std::isfinite(p0) && std::isfinite(p1))) return invalid;
  return std::abs(p0-p1)>=.25*std::max(p0,p1)?pressure:0.;
}

inline double normal(Real3 u,Real3 n) noexcept {
  return u.x*n.x+u.y*n.y+u.z*n.z;
}
inline double speed(double un,double c) noexcept {
  if(!(c>0. && std::isfinite(c) && std::isfinite(un))) return invalid;
  return std::abs(un)>=c?sonic:std::abs(un)>=.5*c?mach:0.;
}

// Evaluate cell averages and, separately, any reconstructed states.
// The supplied orientation is outward from l. Reversing it and swapping
// the traces must give the same decision on a shared face.
inline double interior(const GasFace& l,const GasFace& r,Real3 n,
                       double pl,double pr,double pf,double un) noexcept {
  const double ul=normal(l.velocity,n),ur=normal(r.velocity,n);
  const double c=std::min(l.sound_speed,r.sound_speed);
  return std::max({speed(ul,l.sound_speed),speed(ur,r.sound_speed),speed(un,c),
                   change(pl,pr),change(pl,pf),change(pr,pf),
                   change(l.pressure_pa,pl),change(r.pressure_pa,pr),
                   ul-ur>=.5*c?compression:0.});
}

// The gas is on the negative side of n. Check both the incident cell
// and the resolved opening. Noise near rest affects only this guard,
// never the donor, signed mass, pressure work or species in the flux.
inline double boundary(const GasFace& q,Real3 n,const GasPort* port,
                       double p,double pf,double un) noexcept {
  const double ui=normal(q.velocity,n);
  auto code=std::max({speed(ui,q.sound_speed),speed(un,q.sound_speed),
                      change(q.pressure_pa,p),change(p,pf)});
  if(!port) return code;
  const bool inlet=port->kind==GasPortKind::mass_flux_inlet;
  if(!inlet && port->kind!=GasPortKind::pressure_outlet)
    return std::max(code,unclassified);
  const auto c=port->reference.sound_speed;
  if(inlet || un<0.) code=std::max(code,speed(un,c));
  const auto noise=std::sqrt(std::numeric_limits<double>::epsilon())*
                   (c>0.?std::min(q.sound_speed,c):q.sound_speed);
  if(inlet?std::max(ui,un)>noise:std::min(ui,un)<-noise)
    code=std::max(code,reversal);
  return code;
}

}  // namespace hundun::detail::imex
