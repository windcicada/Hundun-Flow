// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "bc_characteristic_detail.hpp"
#include "mesh_metric_detail.hpp"

#include <limits>

namespace hundun::detail::metric {

// All quantities refer to one outward unit-area trace. The caller
// integrates with the physical face area and its own temporal weights.
inline void carry(GasFlux& f,Real3 n,double p,double mass,Real3 v,double h0,
                  Span<const double> y) noexcept {
  f.mass=mass;
  f.momentum={mass*v.x+p*n.x,mass*v.y+p*n.y,mass*v.z+p*n.z};
  f.energy=mass*h0;
  for(std::size_t k=0;k<y.size;++k) f.species.data[k]=mass*y.data[k];
}

struct StaticOutlet {
  GasFace state;
  double speed{},h0{},derivative{},left{},right{};
};

// Fixed static pressure, subsonic on both sides. Follow the outgoing
// invariant from the incident pressure to the face at frozen entropy and Y.
// For a projection the incident state is centred in time. Its velocity
// already includes pressure impulse. Do not apply another gradient here.
inline bool static_trace(const ThermodynamicsPlan& gas,const GasPort& port,
                         Real3 n,const GasFace& base,Real3 velocity,double incident_pa,
                         StaticOutlet& result) noexcept {
  const double pb=port.pressure_pa;
  const auto& external=port.reference;
  if(!(pb>0. && incident_pa>0. && external.pressure_pa>0.)) return false;
  const double ui=dot(n,velocity);
  double wave{},c=base.sound_speed,rho=base.density;
  point::Isentrope<ThermodynamicsPlan> path{gas,base};
  if(incident_pa!=base.pressure_pa) {
    if(!path.datum(incident_pa)) return false;
    wave=path.wave;
    c=path.sound;
    rho=incident_pa/(path.r*path.temperature);
  }
  if(!(std::abs(ui)<c) || !path.datum(pb)) return false;
  const double un=ui+(wave-path.wave);
  result.speed=un;
  const bool out=un>=0.;
  const auto& donor=out?base:external;
  const double sound=out?path.sound:external.sound_speed;
  if(!(std::abs(un)<sound)) return false;
  const auto v=donor.velocity;
  const double change=un-dot(v,n);
  const Real3 flow{v.x+change*n.x,v.y+change*n.y,v.z+change*n.z};
  // The stored exterior has passed through the conserved-state EOS.
  // Use the prescribed static pressure with its recovered temperature.
  const double density=out?pb/(path.r*path.temperature):external.density*(pb/external.pressure_pa);
  const double h=out?path.enthalpy:
      (external.energy_density+external.pressure_pa)/external.density-.5*dot(v,v);
  const double h0=h+.5*dot(flow,flow);
  result.state={density,pb,out?path.temperature:external.temperature_k,flow,
                density*h0-pb,sound,out?path.gamma:external.gamma,donor.fractions};
  result.h0=h0;
  result.left=std::min(ui-c,un-sound);
  result.right=std::max(ui+c,un+sound);
  // Fixed donor and velocity: d(rho_b*u_b)/dp_inc = rho_b/(rho_inc*c_inc).
  result.derivative=density/(rho*c);
  return result.derivative>0. && std::isfinite(result.derivative) &&
         std::isfinite(result.state.energy_density) && std::isfinite(h0);
}

inline bool isentropic_outlet(const ThermodynamicsPlan& gas,const GasPort& port,
                              Real3 n,const GasFace& base,Real3 velocity,double incident_pa,
                              GasFlux& flux,double& derivative,
                              double* normal_velocity=nullptr) noexcept {
  StaticOutlet result;
  if(!static_trace(gas,port,n,base,velocity,incident_pa,result)) return false;
  const auto& q=result.state;
  carry(flux,n,q.pressure_pa,q.density*result.speed,q.velocity,result.h0,q.fractions);
  flux.left_speed=result.left;
  flux.right_speed=result.right;
  derivative=result.derivative;
  if(normal_velocity) *normal_velocity=result.speed;
  return true;
}

struct AcousticTrace {
  GasFace state{};
  double speed{};     // signed outward velocity, m/s
  double derivative{}; // d(rho*u_n)/dp_inside at fixed incident velocity, s/m

  void transport(Real3 n,GasFlux& flux) const noexcept {
    carry(flux,n,state.pressure_pa,state.density*speed,state.velocity,
          (state.energy_density+state.pressure_pa)/state.density,state.fractions);
  }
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
  double p=guess, log_tolerance=2.e-12;
  for(int pass=0;pass<12;++pass) {
    if(!inside.datum(p,log_tolerance) || !outside.datum(p,log_tolerance)) return false;
    const double left=ui-inside.wave,right=ue+outside.wave;
    const double residual=left-right;
    // dW/dp = 1/(rho*c) in either gas, also for temperature-dependent cp.
    const double il=inside.r*inside.temperature/(inside.sound*p);
    const double ir=outside.r*outside.temperature/(outside.sound*p);
    const double tolerance=2.e-12*std::min(inside.sound,outside.sound);
    if(std::abs(residual)>tolerance) {
      // Near the root, two individually admissible isentropes can make
      // the velocity mismatch alternate in sign. dW/d(log p) = p/(rho*c).
      // Budget a quarter of the velocity tolerance for both inner solves.
      const double scale=p*(il+ir);
      if(std::abs(residual)<=2.*scale*log_tolerance)
        log_tolerance=std::max(16.*std::numeric_limits<double>::epsilon(),.25*tolerance/scale);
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
