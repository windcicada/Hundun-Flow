// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "supersonic_face_detail.hpp"
#include "supersonic_sweep_detail.hpp"

namespace hundun::detail::point {
constexpr Status kPort{StatusCode::numerical_failure,857U};

HUNDUN_POINT void set_axis(Real3& u,unsigned d,double value) noexcept {
  (d==0?u.x:d==1?u.y:u.z)=value;
}

// Frozen-composition isentrope. Integrate cp/(R T) and cp/a in log T,
// including the mixture's own cp(T), rather than changing its EOS.
template<class Plan>
struct Isentrope {
  const Plan& plan;
  const GasFace& origin;
  double pressure{}, temperature{}, enthalpy{}, r{}, gamma{}, sound{}, wave{};

  HUNDUN_POINT bool at(double t) noexcept {
    constexpr double nodes[]{-0.8611363115940526,-0.3399810435848563,
                              0.3399810435848563, 0.8611363115940526};
    constexpr double weights[]{0.3478548451374539,0.6521451548625461,
                               0.6521451548625461,0.3478548451374539};
    temperature=t;
    const auto y=origin.fractions;
    const double half=0.5*::log(t/origin.temperature_k);
    double dp{},cp{};
    wave=0.;
    for(unsigned j=0;j<4;++j) {
      const double x=origin.temperature_k*::exp(half*(1.+nodes[j]));
      if(!plan.mixture_enthalpy(x,y,enthalpy,cp,r)) return false;
      dp+=weights[j]*cp/r;
      wave+=weights[j]*cp*x/::sqrt(cp/(cp-r)*r*x);
    }
    wave*=half;
    pressure=origin.pressure_pa*::exp(dp*half);
    if(!plan.mixture_enthalpy(t,y,enthalpy,cp,r)) return false;
    gamma=cp/(cp-r);
    sound=::sqrt(gamma*r*t);
    return finite_value(pressure) && pressure>0. && finite_value(sound);
  }
  // Integrate to a pressure datum on the interior isentrope. No sonic
  // constraint on this auxiliary state. d log(p)/d log(T) = cp/R.
  HUNDUN_POINT bool datum(double p,double log_tolerance=2.e-12) noexcept {
    if(!(p>0.)) return false;
    double lo=plan.minimum_temperature(),hi=plan.maximum_temperature();
    double t=origin.temperature_k;
    for(int iter=0;iter<50;++iter) {
      if(!at(t)) return false;
      const double f=::log(pressure/p);
      if(::fabs(f)<log_tolerance) return finite_value(wave);
      if(f>0.) hi=t;
      else lo=t;
      t*=::exp(-f*(gamma-1.)/gamma);
      if(!(t>lo && t<hi)) t=0.5*(lo+hi);
    }
    return false;
  }
  HUNDUN_POINT GasFace state(Real3 v) const noexcept {
    const double rho=pressure/(r*temperature);
    const double e=enthalpy-r*temperature+0.5*(v.x*v.x+v.y*v.y+v.z*v.z);
    return {rho,pressure,temperature,v,rho*e,sound,gamma,origin.fractions};
  }
};

// Static T and Y fix p/rho, specific internal energy and sound speed.
// With the outward normal, rho*u_n=-G and p+Z*u_n=p_i+Z*u_ni.
// Only the positive root can represent inflow. Do not clamp at choking.
HUNDUN_POINT Status normal_mass_inlet(const GasPort& port,const GasFace& cell,
                                      double cosine,double un,GasFace& out) noexcept {
  const auto& ref=port.reference;
  const auto dir=port.direction;
  const double g=port.mass_flux_kg_m2_s;
  if(!(cosine>0. && g>0. && ref.pressure_pa>0. && ref.density>0. &&
       ::fabs(un)<cell.sound_speed) || ref.velocity.x || ref.velocity.y || ref.velocity.z)
    return kPort;
  const double rt=ref.pressure_pa/ref.density;
  const double z=cell.density*cell.sound_speed;
  const double b=.5*(cell.pressure_pa+z*un);
  const double c=z*g*rt;
  const double root=::sqrt(b*b+c);
  const double p=b>=0.?b+root:c/(root-b);
  const double rho=p/rt;
  if(!(rho>0. && g<rho*ref.sound_speed && finite_value(p))) return kPort;
  const double speed=g/(rho*cosine);
  out=ref;
  out.density=rho;
  out.pressure_pa=p;
  out.velocity={speed*dir.x,speed*dir.y,speed*dir.z};
  out.energy_density=rho*(ref.energy_density/ref.density+.5*speed*speed);
  return finite_value(out.energy_density)?Status{}:kPort;
}

HUNDUN_POINT Status mass_inlet(const GasPort& port,const GasFace& cell,
                               unsigned d,int side,GasFace& out) noexcept {
  return normal_mass_inlet(port,cell,-side*component(port.direction,d),
                           side*component(cell.velocity,d),out);
}

// The single outgoing acoustic compatibility condition is linearised at
// the adjacent cell. Reservoir total enthalpy, entropy and direction fix
// the inflow. If the reservoir chokes, solve for its sonic state instead.
template<class Plan>
HUNDUN_POINT Status inlet(const Plan& plan,const GasPort& port,const GasFace& cell,
             unsigned d,int side,GasFace& out) noexcept {
  const auto& base=port.reference;
  const auto dir=port.direction;
  const double inward=-side*component(dir,d);
  const double un=side*component(cell.velocity,d);
  if(!(inward>0. && base.pressure_pa>0.)) return kPort;
  Isentrope<Plan> curve{plan,base};
  if(!curve.at(base.temperature_k)) return kPort;
  const double h0=curve.enthalpy;
  double lo=plan.minimum_temperature(), hi=base.temperature_k;
  double speed{};
  for(int iter=0;iter<50;++iter) {
    const double t=0.5*(lo+hi);
    if(!curve.at(t)) return kPort;
    speed=::sqrt(2.*larger(h0-curve.enthalpy,0.));
    const double target=-un+(curve.pressure-cell.pressure_pa)/(cell.density*cell.sound_speed);
    const double residual=inward*speed-smaller(target,curve.sound);
    if(::fabs(residual)<2.e-11*curve.sound) {
      out=curve.state({speed*dir.x,speed*dir.y,speed*dir.z});
      return {};
    }
    if(residual>0.) lo=t;
    else hi=t;
  }
  // At exact stagnation h0-h may lose the last digits of precision.
  if(::fabs(un)<1.e-10*cell.sound_speed &&
     ::fabs(cell.pressure_pa-base.pressure_pa)<1.e-10*base.pressure_pa) {
    out=base;
    return {};
  }
  return kPort;
}

template<class Plan>
HUNDUN_POINT Status outlet(const Plan& plan,const GasPort& port,const GasFace& cell,
              unsigned d,int side,GasFace& out) noexcept {
  const double un=side*component(cell.velocity,d);
  Isentrope<Plan> curve{plan,cell};
  const bool integral=port.kind==GasPortKind::characteristic && port.isentropic;
  double p=port.pressure_pa,target{};
  if(port.kind==GasPortKind::characteristic) {
    const double uref=side*component(port.reference.velocity,d);
    if(integral) {
      // Match u_n - I to u_ref + I - I_ref, with I = integral(cp/a dT)
      // from the cell. A finite outgoing simple wave has I*=0.
      if(!curve.datum(port.reference.pressure_pa)) return kPort;
      target=0.5*(un-uref+curve.wave);
    } else {
      p=0.5*(port.reference.pressure_pa+cell.pressure_pa+cell.density*cell.sound_speed*(un-uref));
    }
  }
  if(!integral && !(p>0.)) return kPort;
  if(integral?target==0.:p==cell.pressure_pa) { out=cell; return {}; }
  const bool lower=integral?target<0.:p<cell.pressure_pa;
  double lo=lower?plan.minimum_temperature():cell.temperature_k;
  double hi=lower?cell.temperature_k:plan.maximum_temperature();
  for(int iter=0;iter<50;++iter) {
    const double t=0.5*(lo+hi);
    if(!curve.at(t)) return kPort;
    const double normal=un-curve.wave;
    const double mismatch=integral?(curve.wave-target)/cell.sound_speed:curve.pressure/p-1.;
    const double residual=smaller(mismatch,1.-normal/curve.sound);
    if(::fabs(residual)<2.e-12) {
      Real3 v=cell.velocity;
      set_axis(v,d,side*normal);
      out=curve.state(v);
      return {};
    }
    if(residual>0.) hi=t;
    else lo=t;
  }
  return kPort;
}
HUNDUN_POINT bool prescribed(const GasPort& port,unsigned d,int side) noexcept {
  const double speed=-side*component(port.reference.velocity,d);
  const double a=port.reference.sound_speed;
  // At choking the slow acoustic characteristic is stationary. Tolerance
  // covers temperature inversion on the way back from the conserved state.
  if(port.kind==GasPortKind::sonic_inlet) return a>0. && ::fabs(speed-a)<=1.e-10*a;
  return port.kind==GasPortKind::supersonic_inlet && speed>a;
}

template<class Plan>
HUNDUN_POINT Status boundary(const Plan& plan,const GasPort& port,unsigned d,int side,
                    const GasFace& cell,GasFace& left,GasFace& right,
                    PortMaterial* origin=nullptr) noexcept {
  if(origin) *origin=PortMaterial::interior;
  auto& exterior=side<0?left:right;
  const double un=side*component(cell.velocity,d);
  GasFace trace;
  switch(port.kind) {
    case GasPortKind::extrapolate: return {};
    case GasPortKind::slip:
    case GasPortKind::no_slip:  // inviscid flux sees an impermeable plane
      exterior=reflect_normal(cell,d);
      return {};
    case GasPortKind::sonic_inlet:
    case GasPortKind::supersonic_inlet:
      if(!prescribed(port,d,side)) return kPort;
      if(origin) *origin=PortMaterial::prescribed;
      trace=port.reference;
      break;
    case GasPortKind::supersonic_outlet:
      return un>=cell.sound_speed?Status{}:kPort;
    case GasPortKind::mass_flux_inlet:
      if(!mass_inlet(port,cell,d,side,trace)) return kPort;
      if(origin) *origin=PortMaterial::prescribed;
      break;
    case GasPortKind::total_inlet:
      if(un>=cell.sound_speed) return {};
      if(!inlet(plan,port,cell,d,side,trace)) return kPort;
      if(origin) *origin=PortMaterial::prescribed;
      break;
    case GasPortKind::pressure_outlet:
    case GasPortKind::characteristic:
      if(un>=cell.sound_speed) return {};
      if(un<0. || (outlet(plan,port,cell,d,side,trace) &&
                   side*component(trace.velocity,d)<0.)) {
        // Re-enter through a Riemann problem only with a supplied exterior.
        if(!(port.reference.pressure_pa>0.)) return kPort;
        if(origin) *origin=PortMaterial::split;
        exterior=port.reference;
        return {};
      }
      if(!(trace.pressure_pa>0.)) return kPort;
      break;
  }
  left=right=trace;
  return {};
}
}  // namespace hundun::detail::point
