// SPDX-License-Identifier: Apache-2.0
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
