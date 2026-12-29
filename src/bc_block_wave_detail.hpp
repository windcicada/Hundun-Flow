// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "bc_characteristic_detail.hpp"
#include "mesh_metric_detail.hpp"

namespace hundun::detail::metric {

struct AcousticTrace {
  GasFace state{};
  double speed{};     // signed outward velocity, m/s
  double derivative{}; // d(rho*u_n)/dp_inside at fixed incident velocity, s/m
};

// Match the outgoing and incoming isentropic waves at a common static
// pressure. Neither the exterior mass flux nor its normal speed is imposed.
// The donor supplies composition, entropy and both tangential velocities.
inline bool acoustic_trace(const ThermodynamicsPlan& gas,Real3 n,const GasFace& inner,
                           const GasFace& outer,AcousticTrace& result) noexcept {
  const double ui=dot(n,inner.velocity),ue=dot(n,outer.velocity);
  if(!(std::abs(ui)<inner.sound_speed && std::abs(ue)<outer.sound_speed)) return false;
  const double zi=inner.density*inner.sound_speed, ze=outer.density*outer.sound_speed;
  const double guess=(ui-ue+inner.pressure_pa/zi+outer.pressure_pa/ze)/(1./zi+1./ze);
  point::Isentrope<ThermodynamicsPlan> inside{gas,inner},outside{gas,outer};
  double p=guess;
  for(int pass=0;pass<12;++pass) {
    if(!inside.datum(p) || !outside.datum(p)) return false;
    const double left=ui-inside.wave,right=ue+outside.wave;
    const double residual=left-right;
    // dW/dp = 1/(rho*c) in either gas, also for temperature-dependent cp.
    const double il=inside.r*inside.temperature/(inside.sound*p);
    const double ir=outside.r*outside.temperature/(outside.sound*p);
    if(std::abs(residual)>2.e-12*std::min(inside.sound,outside.sound)) {
      p+=residual/(il+ir);
      continue;
    }
    const double u=.5*(left+right);
    if(!(std::abs(u)<std::min(inside.sound,outside.sound))) return false;
    const bool out=u>=0.;
    const auto& donor=out?inside:outside;
    const Real3 v=donor.origin.velocity;
    const double du=u-(out?ui:ue);
    result.state=donor.state({v.x+du*n.x,v.y+du*n.y,v.z+du*n.z});
    result.speed=u;
    // The interior isentrope is anchored at the iterated absolute
    // pressure and frozen T,Y. The exterior anchor stays fixed.
    const double ratio=p/inner.pressure_pa;
    const double dp=ratio*il/(il+ir);
    const double drho=(dp+(out?(inside.gamma-1.)*ratio:0.))/(donor.sound*donor.sound);
    result.derivative=result.state.density*ir*dp+u*drho;
    return result.derivative>0. && std::isfinite(result.derivative);
  }
  return false;
}

}  // namespace hundun::detail::metric
