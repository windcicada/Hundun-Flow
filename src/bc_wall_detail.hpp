// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "supersonic_face_detail.hpp"
#include "supersonic_sweep_detail.hpp"

namespace hundun::detail::point {
constexpr Status kWall{StatusCode::numerical_failure,857U};

// Wall pressure, with composition fixed during the normal wave. Only the
// stress is returned. The star temperature is never installed in a cell.
template<class Plan>
struct WallWave {
  const Plan& gas;
  const GasFace& q;
  double un;

  // Integrate downwards in log(T), splitting at every NASA polynomial
  // switch. Bounded panel widths keep the quadrature accurate for cold jets.
  HUNDUN_POINT bool integral(double target,double& jump,double& logp) const noexcept {
    constexpr double nodes[]{.1834346424956498,.5255324099163290,
                             .7966664774136267,.9602898564975363};
    constexpr double weights[]{.3626837833783620,.3137066458778873,
                               .2223810344533745,.1012285362903763};
    jump=logp=0.;
    double hi=q.temperature_k;
    while(hi>target) {
      double lo=larger(target,.7*hi);
      const auto knots=gas.temperature_breaks();
      for(std::size_t k=0;k<knots.size;++k)
        if(knots.data[k]<hi && knots.data[k]>lo) lo=knots.data[k];
      const double half=.5*::log(hi/lo);
      for(unsigned j=0;j<4;++j) {
        for(int sign=-1;sign<=1;sign+=2) {
          const double t=lo*::exp(half*(1.+sign*nodes[j]));
          double h{},cp{},r{};
          if(!gas.mixture_enthalpy(t,q.fractions,h,cp,r) || !(cp>r && r>0.)) return false;
          const double weight=weights[j]*half*cp;
          jump+=weight*t/::sqrt(cp/(cp-r)*r*t);
          logp-=weight/r;
        }
      }
      hi=lo;
    }
    return true;
  }

  HUNDUN_POINT bool expand(double& p,bool& extended) const noexcept {
    double lo=gas.minimum_temperature(),hi=q.temperature_k;
    const double x=larger(0.,1.+.5*(q.gamma-1.)*un/q.sound_speed);
    double t=larger(lo,hi*x*x);
    for(unsigned it=0;it<52;++it) {
      double jump{},logp{};
      if(!integral(t,jump,logp)) return false;
      const double err=jump+un;
      if(::fabs(err)<=2.e-13*q.sound_speed) {
        p=q.pressure_pa*::exp(logp);
        return true;
      }
      double h{},cp{},r{};
      if(!gas.mixture_enthalpy(t,q.fractions,h,cp,r) || !(cp>r && r>0.)) return false;
      const double gamma=cp/(cp-r),a=::sqrt(gamma*r*t);
      if(t==gas.minimum_temperature() && err<0.) {
        // Beyond the table, continue the pressure relation with the end
        // heat capacity. The exact vacuum limit of this tail has p=0.
        extended=true;
        const double z=.5*(gamma-1.)*err/a;
        p=z<=-1.?0.:q.pressure_pa*::exp(logp+2.*gamma/(gamma-1.)*::log1p(z));
        return true;
      }
      if(err>0.) lo=t;
      else hi=t;
      const double trial=t+err*a/cp;
      if(trial<=lo && lo==gas.minimum_temperature()) t=lo;
      else t=trial>lo && trial<hi?trial:.5*(lo+hi);
    }
    return false;
  }

  // Symmetric shock. For Q = (p_wall-p)/rho, momentum and the EOS
  // give Q^2 - (R*dT+u^2)*Q - R*T*u^2 = 0. The enthalpy jump is
  // Q - u^2/2. The shock speed relative to the wall is Q/u-u.
  HUNDUN_POINT bool compress(double& p,double& speed,bool& extended) const noexcept {
    double h0{},cp0{},r{};
    if(!gas.mixture_enthalpy(q.temperature_k,q.fractions,h0,cp0,r)) return false;
    const double u2=un*un;
    double lo=q.temperature_k,hi=gas.maximum_temperature();
    double t=smaller(hi,lo+(un*q.sound_speed+.5*u2)/cp0);
    for(unsigned it=0;it<56;++it) {
      double h{},cp{},rd{};
      const double ref=smaller(t,gas.maximum_temperature());
      if(!gas.mixture_enthalpy(ref,q.fractions,h,cp,rd) || !(cp>r && r>0.)) return false;
      const double z=r*(t-q.temperature_k)+u2;
      const double disc=::sqrt(z*z+4.*r*q.temperature_k*u2);
      const double dp=.5*(z+disc);
      const double err=(h-h0)+cp*(t-ref)+.5*u2-dp;
      if(::fabs(err)<=4.e-13*larger(cp*t,::fabs(h0),dp)) {
        p=q.pressure_pa+q.density*dp;
        speed=dp/un-un;
        extended=t>ref;
        return true;
      }
      if(err>0.) hi=t;
      else {
        lo=t;
        if(t>=gas.maximum_temperature()) hi=t-err/(cp-r);
      }
      const double trial=t-err/(cp-r*dp/disc);
      t=trial>lo && trial<hi?trial:.5*(lo+hi);
    }
    return false;
  }
};

// Symmetric Riemann problem in the local frame of an impermeable plane.
// The explicit riemann option retains the constant-gamma relation
// (Hindenlang et al., Eq. 45). Thermal walls use the same limit at rest.
template<class Plan>
HUNDUN_POINT Status wall_pressure(const Plan* gas,const GasFace& q,double outward_speed,
                                  double& p,double& speed,std::uint64_t& tails) noexcept {
  const double g=q.gamma, a=q.sound_speed;
  if(!(g>1. && a>0. && q.pressure_pa>0.)) return kWall;
  const double m=outward_speed/a;
  double ratio{};
  if(m>0.) {
    // Flow into the wall. The incident shock travels into the gas.
    const double x=.25*(g+1.)*m;
    const double shock=x+::sqrt(1.+x*x);
    ratio=1.+g*m*shock;
    speed=a*(shock-m);
  } else {
    // Flow away from the wall. A limiting vacuum exerts no pressure.
    const double x=.5*(g-1.)*m;
    ratio=x<=-1.?0. : ::exp((2.*g/(g-1.))*::log1p(x));
    speed=a*(1.-m);
  }
  p=q.pressure_pa*ratio;
  if(gas && ::fabs(m)>1.e-7) {
    const WallWave<Plan> wave{*gas,q,outward_speed};
    bool extended=false;
    if(!(m>0.?wave.compress(p,speed,extended):wave.expand(p,extended))) return kWall;
    tails+=extended;
  }
  if(!(p>=0. && speed>0.) || !finite_value(p) || !finite_value(speed)) return kWall;
  return {};
}

// A stationary inviscid wall transfers momentum, with no work or mass flux.
HUNDUN_POINT void wall_stress(Real3 momentum,double speed,GasFlux& f) noexcept {
  f.mass=f.energy=0.;
  f.momentum=momentum;
  for(std::size_t k=0;k<f.species.size;++k) f.species.data[k]=0.;
  f.left_speed=-speed;
  f.right_speed=speed;
  f.fallback=GasFallback::none;
}

// Axis sweeps apply the side sign during their volume update.
template<class Plan>
HUNDUN_POINT Status wall(const Plan* gas,const GasFace& q,unsigned d,int side,
                         GasFlux& f,std::uint64_t& tails) noexcept {
  double p{},speed{};
  auto status=wall_pressure(gas,q,side*component(q.velocity,d),p,speed,tails);
  if(!status) return status;
  Real3 stress{};
  (d==0?stress.x:d==1?stress.y:stress.z)=p;
  wall_stress(stress,speed,f);
  return {};
}

}  // namespace hundun::detail::point
