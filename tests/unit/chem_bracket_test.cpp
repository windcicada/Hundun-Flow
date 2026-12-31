// SPDX-License-Identifier: Apache-2.0
#include "chem_bracket_detail.hpp"
#include "../support/piso_fixture.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

namespace {
using namespace hundun;

void check(bool ok,const char* name) {
  if(!ok) {
    std::fprintf(stderr,"failed: %s\n",name);
    std::exit(1);
  }
}

void compare(const SupersonicGas& gas,const detail::ReactionBracket& bracket,
             double* y,double speed,double energy,bool interior,bool admissible) {
  const double kinetic=.5*speed*speed;
  GasConserved cell{1.,{speed,0.,0.},energy+kinetic,{y,2}};
  check(bracket.inside({y,2},cell.energy_density-kinetic,kinetic)==interior,"energy bracket");
  GasRecovery a{},b{};
  double ya[2]{},yb[2]{};
  a.primitive.fractions={ya,2};
  b.primitive.fractions={yb,2};
  constexpr double hint=1375.;
  const auto direct=gas.recover(cell,a,hint);
  const auto trial=detail::point::recover(bracket,bracket.tolerance,bracket.iterations,cell,b,hint);
  check(bool(direct)==admissible && trial.code==direct.code && trial.detail==direct.detail,"status");
  if(!direct) return;
  check(a.primitive.temperature_k==b.primitive.temperature_k &&
        a.primitive.pressure_pa==b.primitive.pressure_pa && a.internal_energy==b.internal_energy &&
        a.enthalpy==b.enthalpy && a.cp==b.cp && a.gamma==b.gamma &&
        a.sound_speed==b.sound_speed && a.mach==b.mach && ya[0]==yb[0] && ya[1]==yb[1],
        "hinted recovery");
}
} // namespace

int main() {
  auto spec=test::test_thermophysical_spec();
  spec.species.assign(3,test::test_air());
  for(int i=0;i<3;++i) {
    auto& s=spec.species[i];
    s.stable_name=std::string(1,char('a'+i));
    s.molecular_weight=18.+8.*i;
    s.nasa7_low[1]=.0002*(i+1);
    s.nasa7_low[5]=1800.*(i-1);
    s.nasa7_high=s.nasa7_low;
  }
  const TransportedScalarSpec order[]{{"c",TransportedScalarRole::species},
                                      {"a",TransportedScalarRole::species}};
  SupersonicGas gas;
  check(bool(SupersonicGas::compile(spec,{order,2},gas)),"NASA7 gas");
  detail::ReactionBracket bracket;
  bracket.bind(gas);
  check(bracket.enabled,"bracket enabled");

  double y[]{.125,.125};
  auto energy=[&](double t) {
    double h{},cp{},r{};
    check(bool(gas.thermo().mixture_enthalpy(t,{y,2},h,cp,r)),"table energy");
    return h-r*t;
  };
  compare(gas,bracket,y,0.,energy(900.),true,true);
  for(double t:{spec.minimum_temperature,spec.maximum_temperature}) {
    const double e=energy(t),outside=e+(t==spec.minimum_temperature?-1.:1.);
    // One outward ulp is representational noise. One J/kg is outside the table.
    compare(gas,bracket,y,0.,e,false,true);
    compare(gas,bracket,y,0.,std::nextafter(e,outside),false,true);
    compare(gas,bracket,y,0.,outside,false,false);
  }
  // Switch the reference from dependent b to transported c and add kinetic energy.
  y[0]=.75;
  compare(gas,bracket,y,256.,energy(900.),true,true);
  return 0;
}
