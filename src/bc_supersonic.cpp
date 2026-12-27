// SPDX-License-Identifier: Apache-2.0
#include "supersonic_face_detail.hpp"
#include "supersonic_sweep_detail.hpp"

#include <algorithm>
#include <cmath>

namespace hundun::detail {
namespace {
constexpr Status kPort{StatusCode::numerical_failure,857U};

void set_axis(Real3& u,unsigned d,double value) noexcept {
  (d==0?u.x:d==1?u.y:u.z)=value;
}

// Frozen-composition isentrope. Integrate cp/(R T) and cp/a in log T,
// including the mixture's own cp(T), rather than changing its EOS.
struct Isentrope {
  const ThermodynamicsPlan& plan;
  const GasFace& origin;
  double pressure{}, temperature{}, enthalpy{}, r{}, gamma{}, sound{}, wave{};

  bool at(double t) noexcept {
    constexpr double nodes[]{-0.8611363115940526,-0.3399810435848563,
                              0.3399810435848563, 0.8611363115940526};
    constexpr double weights[]{0.3478548451374539,0.6521451548625461,
                               0.6521451548625461,0.3478548451374539};
    temperature=t;
    const auto y=origin.fractions;
    const double half=0.5*std::log(t/origin.temperature_k);
    double dp{},cp{};
    wave=0.;
    for(unsigned j=0;j<4;++j) {
      const double x=origin.temperature_k*std::exp(half*(1.+nodes[j]));
      if(!plan.mixture_enthalpy(x,y,enthalpy,cp,r)) return false;
      dp+=weights[j]*cp/r;
      wave+=weights[j]*cp*x/std::sqrt(cp/(cp-r)*r*x);
    }
    wave*=half;
    pressure=origin.pressure_pa*std::exp(dp*half);
    if(!plan.mixture_enthalpy(t,y,enthalpy,cp,r)) return false;
    gamma=cp/(cp-r);
    sound=std::sqrt(gamma*r*t);
    return std::isfinite(pressure) && pressure>0. && std::isfinite(sound);
  }
  GasFace state(Real3 v) const noexcept {
    const double rho=pressure/(r*temperature);
    const double e=enthalpy-r*temperature+0.5*(v.x*v.x+v.y*v.y+v.z*v.z);
    return {rho,pressure,temperature,v,rho*e,sound,gamma,origin.fractions};
  }
};

// The single outgoing acoustic compatibility condition is linearised at
// the adjacent cell. Reservoir total enthalpy, entropy and direction fix
// the inflow. If the reservoir chokes, solve for its sonic state instead.
Status inlet(const ThermodynamicsPlan& plan,const GasPort& port,const GasFace& cell,
             unsigned d,int side,GasFace& out) noexcept {
  const auto& base=port.reference;
  const auto dir=port.direction;
  const double inward=-side*component(dir,d);
  const double un=side*component(cell.velocity,d);
  if(!(inward>0. && base.pressure_pa>0.)) return kPort;
  Isentrope curve{plan,base};
  if(!curve.at(base.temperature_k)) return kPort;
  const double h0=curve.enthalpy;
  double lo=plan.minimum_temperature(), hi=base.temperature_k;
  double speed{};
  for(int iter=0;iter<50;++iter) {
    const double t=0.5*(lo+hi);
    if(!curve.at(t)) return kPort;
    speed=std::sqrt(2.*std::max(h0-curve.enthalpy,0.));
    const double target=-un+(curve.pressure-cell.pressure_pa)/(cell.density*cell.sound_speed);
    const double residual=inward*speed-std::min(target,curve.sound);
    if(std::abs(residual)<2.e-11*curve.sound) {
      out=curve.state({speed*dir.x,speed*dir.y,speed*dir.z});
      return {};
    }
    if(residual>0.) lo=t;
    else hi=t;
  }
  // At exact stagnation h0-h may lose the last digits of precision.
  if(std::abs(un)<1.e-10*cell.sound_speed &&
     std::abs(cell.pressure_pa-base.pressure_pa)<1.e-10*base.pressure_pa) {
    out=base;
    return {};
  }
  return kPort;
}

Status outlet(const ThermodynamicsPlan& plan,const GasPort& port,const GasFace& cell,
              unsigned d,int side,GasFace& out) noexcept {
  const double un=side*component(cell.velocity,d);
  double p=port.pressure_pa;
  if(port.kind==GasPortKind::characteristic) {
    // Linear normal far-field invariant. Exact for an infinitesimal plane
    // wave about the reference state. No relaxation to a fixed pressure.
    const double uref=side*component(port.reference.velocity,d);
    p=0.5*(port.reference.pressure_pa+cell.pressure_pa+cell.density*cell.sound_speed*(un-uref));
  }
  if(!(p>0.)) return kPort;
  if(p==cell.pressure_pa) { out=cell; return {}; }
  Isentrope curve{plan,cell};
  double lo=p<cell.pressure_pa?plan.minimum_temperature():cell.temperature_k;
  double hi=p<cell.pressure_pa?cell.temperature_k:plan.maximum_temperature();
  for(int iter=0;iter<50;++iter) {
    const double t=0.5*(lo+hi);
    if(!curve.at(t)) return kPort;
    const double normal=un-curve.wave;
    const double residual=std::min(curve.pressure/p-1.,1.-normal/curve.sound);
    if(std::abs(residual)<2.e-12) {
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
}  // namespace

bool imposed_inlet(const GasPort& port,unsigned d,int side) noexcept {
  const double speed=-side*component(port.reference.velocity,d);
  const double a=port.reference.sound_speed;
  // At choking the slow acoustic characteristic is stationary. Tolerance
  // covers temperature inversion on the way back from the conserved state.
  if(port.kind==GasPortKind::sonic_inlet) return a>0. && std::abs(speed-a)<=1.e-10*a;
  return port.kind==GasPortKind::supersonic_inlet && speed>a;
}

// Symmetric Riemann problem in the local frame of an impermeable plane.
// Freeze gamma only for this normal pressure estimate. No gas state is
// constructed outside the material table. See Hindenlang et al., Eq. (45).
Status wall_flux(const GasFace& q,unsigned d,int side,GasFlux& f) noexcept {
  const double g=q.gamma, a=q.sound_speed;
  if(!(g>1. && a>0. && q.pressure_pa>0.)) return kPort;
  const double m=side*component(q.velocity,d)/a;
  double ratio{}, speed{};
  if(m>0.) {
    // Flow into the wall. The incident shock travels into the gas.
    const double x=.25*(g+1.)*m;
    const double shock=x+std::sqrt(1.+x*x);
    ratio=1.+g*m*shock;
    speed=a*(shock-m);
  } else {
    // Flow away from the wall. A limiting vacuum exerts no pressure.
    const double x=.5*(g-1.)*m;
    ratio=x<=-1.?0.:std::exp((2.*g/(g-1.))*std::log1p(x));
    speed=a*(1.-m);
  }
  const double p=q.pressure_pa*ratio;
  if(!(p>=0. && speed>0.) || !std::isfinite(p) || !std::isfinite(speed)) return kPort;
  // All face fluxes point along the positive axis. The volume update
  // applies the side sign once. Tangential stresses are added separately.
  f.mass=f.energy=0.;
  f.momentum={};
  set_axis(f.momentum,d,p);
  for(std::size_t k=0;k<f.species.size;++k) f.species.data[k]=0.;
  f.left_speed=-speed;
  f.right_speed=speed;
  f.fallback=GasFallback::none;
  return {};
}

Status gas_boundary(const SupersonicGas& gas,const GasPort& port,unsigned d,int side,
                    const GasFace& cell,GasFace& left,GasFace& right) noexcept {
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
      if(!imposed_inlet(port,d,side)) return kPort;
      trace=port.reference;
      break;
    case GasPortKind::supersonic_outlet:
      return un>=cell.sound_speed?Status{}:kPort;
    case GasPortKind::total_inlet:
      if(un>=cell.sound_speed) return {};
      if(!inlet(gas.thermo(),port,cell,d,side,trace)) return kPort;
      break;
    case GasPortKind::pressure_outlet:
    case GasPortKind::characteristic:
      if(un>=cell.sound_speed) return {};
      if(un<0. || (outlet(gas.thermo(),port,cell,d,side,trace) &&
                   side*component(trace.velocity,d)<0.)) {
        // Re-enter through a Riemann problem only with a supplied exterior.
        if(!(port.reference.pressure_pa>0.)) return kPort;
        exterior=port.reference;
        return {};
      }
      if(!(trace.pressure_pa>0.)) return kPort;
      break;
  }
  left=right=trace;
  return {};
}
}  // namespace hundun::detail
