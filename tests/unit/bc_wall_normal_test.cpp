// SPDX-License-Identifier: Apache-2.0
#include "bc_block_wave_detail.hpp"
#include "supersonic_sweep_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace {
using namespace hundun;
using detail::wall_flux;

bool make_gas(ThermodynamicsPlan& gas) {
  ThermophysicalSpec spec;
  spec.data_file="wall-gas.d";
  spec.minimum_temperature=200.;
  spec.maximum_temperature=2000.;
  spec.temperature_relative_tolerance=1.e-12;
  spec.maximum_temperature_iterations=64;
  spec.closed_mass_relative_tolerance=1.e-12;
  spec.maximum_closed_mass_iterations=32;
  spec.maximum_closed_mass_relative_step=.2;
  for (unsigned k=0; k<2; ++k) {
    SpeciesThermophysicalSpec s;
    s.stable_name=k?"B":"A";
    s.molecular_weight=k?32.:28.;
    s.temperature_switch=1000.;
    s.nasa7_low[0]=3.5;
    s.nasa7_low[1]=k?1.e-4:2.e-4;
    s.nasa7_high=s.nasa7_low;
    s.viscosity_reference=1.8e-5;
    s.conductivity=.026;
    spec.species.push_back(s);
  }
  const TransportedScalarSpec first{"A",TransportedScalarRole::species};
  return static_cast<bool>(ThermodynamicsPlan::compile(spec,{&first,1},gas));
}

using detail::metric::AcousticTrace;
using detail::metric::acoustic_trace;
using Path=detail::point::Isentrope<ThermodynamicsPlan>;

GasFace wave_gas(const ThermodynamicsPlan& gas,bool hot,double t,double u) {
  static const double y[]{0.,1.};
  GasFace q{};
  q.fractions={y+int(hot),1};
  double h{},cp{},r{};
  if(!gas.mixture_enthalpy(t,q.fractions,h,cp,r)) return {};
  q.velocity={u,hot?17.:-11.,0.};
  q.pressure_pa=1.e5;
  q.temperature_k=t;
  q.density=q.pressure_pa/(r*t);
  q.gamma=cp/(cp-r);
  q.sound_speed=std::sqrt(q.gamma*r*t);
  q.energy_density=q.density*(h+.5*(u*u+q.velocity.y*q.velocity.y))-q.pressure_pa;
  return q;
}

// Pure A or B has cp/R = 3.5 + b*T. Invert its exact entropy relation
// independently of the stopping test in Isentrope::datum.
bool invariant(const ThermodynamicsPlan& gas,const GasFace& q,double p,double u,double sign) {
  const double a=q.temperature_k,b=q.fractions.data[0]==1.?2.e-4:1.e-4;
  double t=a;
  for(int i=0;i<6;++i)
    t-=(3.5*std::log(t/a)+b*(t-a)-std::log(p/q.pressure_pa))/(3.5/t+b);
  Path curve{gas,q};
  return curve.at(t) && std::abs(q.velocity.x+sign*curve.wave-u)<=6.e-12*curve.sound;
}

bool wave_check(const ThermodynamicsPlan& gas,double ti,double te,double ui) {
  for(double shift:{0.,30.}) {
    const auto l=wave_gas(gas,true,ti,ui+shift),r=wave_gas(gas,false,te,shift);
    if(!(l.density>0. && r.density>0.)) return false;
    AcousticTrace w{},back{};
    const Real3 n{1.,0.,0.};
    if(!acoustic_trace(gas,n,l,r,w) || !acoustic_trace(gas,{-1.,0.,0.},r,l,back)) return false;
    const double p=w.state.pressure_pa;
    const auto& donor=shift==0.?r:l;
    if(!(shift==0.?w.speed<0.:w.speed>0.) || std::abs(w.speed+back.speed)>1.e-8 ||
       std::abs(p-back.state.pressure_pa)>1.e-6 ||
       w.state.fractions.data[0]!=donor.fractions.data[0] ||
       w.state.velocity.y!=donor.velocity.y ||
       !invariant(gas,l,p,w.speed,-1.) || !invariant(gas,r,p,w.speed,1.)) return false;
    // Change only the incident pressure. The derivative is for outward
    // mass flux, including the density response of the selected donor.
    constexpr double dp=10.;
    double values[2]{};
    for(int j=0;j<2;++j) {
      auto perturbed=l;
      const double m=1.+(j?dp:-dp)/l.pressure_pa;
      perturbed.pressure_pa*=m;
      perturbed.density*=m;
      perturbed.energy_density*=m;
      AcousticTrace z{};
      if(!acoustic_trace(gas,n,perturbed,r,z) || w.speed*z.speed<=0.) return false;
      values[j]=z.state.density*z.speed;
    }
    const double fd=(values[1]-values[0])/(2.*dp);
    if(!(w.derivative>0. && std::abs(fd-w.derivative)<=2.e-7*w.derivative)) return false;
  }
  return true;
}

double component_of(Real3 v, unsigned d) {
  return d==0?v.x:d==1?v.y:v.z;
}

bool check(const ThermodynamicsPlan* gas, GasFace q, double h, int side, double mach) {
  const double u=mach*q.sound_speed;
  auto state=[&](Real3 v) {
    auto s=q;
    s.velocity=v;
    s.energy_density=q.density*(h+.5*(v.x*v.x+v.y*v.y+v.z*v.z))-q.pressure_pa;
    return s;
  };
  const auto axis=state({side*u,84.,56.});
  GasFlux old;
  double tracer=1.;
  old.species={&tracer,1};
  std::uint64_t tails=0;
  if (!wall_flux(gas,axis,0,side,old,tails)) return false;
  const double p=old.momentum.x;
  if ((mach>0. && !(p>q.pressure_pa)) || (mach==0. && p!=q.pressure_pa) ||
      (mach<0. && mach>-6. && !(p>0. && p<q.pressure_pa)) ||
      (mach==-6. && p!=0.) || tails!=unsigned(gas && mach<=-3.5)) return false;

  // The axial overload returns +axis flux. The vector overload uses outward n.
  const Real3 normal{side*2./7.,-side*3./7.,side*6./7.};
  const auto tilted=state({u*normal.x+84.,u*normal.y+56.,u*normal.z});
  const auto near=[](double a,double b) {
    return std::abs(a-b)<=3.e-12*std::max({1.,std::abs(a),std::abs(b)});
  };
  auto compare=[&](const GasFace& s,Real3 n) {
    GasFlux f;
    f.mass=f.energy=tracer=1.;
    f.species={&tracer,1};
    std::uint64_t count=0;
    if (!wall_flux(gas,s,n,f,count) || count!=tails || f.mass!=0. ||
        f.energy!=0. || tracer!=0. || f.fallback!=GasFallback::none ||
        !near(f.left_speed,old.left_speed) || !near(f.right_speed,old.right_speed))
      return false;
    for (unsigned d=0; d<3; ++d)
      if (!near(component_of(f.momentum,d),p*component_of(n,d))) return false;
    return true;
  };
  if (!compare(axis,{double(side),0.,0.}) || !compare(tilted,normal)) return false;
  std::printf("thermal=%d side=%d M=%g p=%.17g speed=%.17g tails=%llu\n",
              gas!=nullptr,side,mach,p,old.right_speed,static_cast<unsigned long long>(tails));
  return true;
}
}  // namespace

int main() {
  hundun::ThermodynamicsPlan gas;
  if (!make_gas(gas)) return 1;
  // The two entropy inversions used to bracket the velocity tolerance
  // on alternate sides indefinitely despite a valid subsonic trace.
  if (!wave_check(gas,1900.0,225.0,-26.92274799410806)) return 4;
  const double y=.2;
  hundun::GasFace q;
  q.pressure_pa=1.e5;
  q.temperature_k=800.;
  q.fractions={&y,1};
  double h{},cp{},r{};
  if (!gas.mixture_enthalpy(q.temperature_k,q.fractions,h,cp,r)) return 2;
  q.density=q.pressure_pa/(r*q.temperature_k);
  q.gamma=cp/(cp-r);
  q.sound_speed=std::sqrt(q.gamma*r*q.temperature_k);
  for (bool thermal:{false,true})
    for (int side:{-1,1})
      for (double mach:{1.,0.,-1.,-3.5,-6.})
        if (!check(thermal?&gas:nullptr,q,h,side,mach)) return 3;
  std::puts("inclined wall: axial and global loads, zero mass, species and wall power passed");
}
