// SPDX-License-Identifier: Apache-2.0
#include "chem_bracket_detail.hpp"
#include "../support/piso_fixture.hpp"

#include <algorithm>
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

template<std::size_t N>
void compare(const SupersonicGas& gas,const detail::ReactionBracket& bracket,
             double (&y)[N],double speed,double energy,bool interior,bool admissible,
             double hint=1375.) {
  const double kinetic=.5*speed*speed;
  GasConserved cell{1.,{speed,0.,0.},energy+kinetic,{y,N}};
  check(bracket.inside({y,N},cell.energy_density-kinetic,kinetic)==interior,"energy bracket");
  GasRecovery a{},b{};
  double ya[N]{},yb[N]{};
  a.primitive.fractions={ya,N};
  b.primitive.fractions={yb,N};
  const auto direct=gas.recover(cell,a,hint);
  const auto trial=detail::point::recover(bracket,bracket.tolerance,bracket.iterations,cell,b,hint);
  check(bool(direct)==admissible && trial.code==direct.code && trial.detail==direct.detail,"status");
  if(!direct) return;
  check(a.primitive.temperature_k==b.primitive.temperature_k &&
        a.primitive.pressure_pa==b.primitive.pressure_pa && a.internal_energy==b.internal_energy &&
        a.enthalpy==b.enthalpy && a.cp==b.cp && a.gamma==b.gamma &&
        a.sound_speed==b.sound_speed && a.mach==b.mach &&
        std::equal(ya,ya+N,yb) && std::equal(ya,ya+N,y),
        "hinted recovery");
}

void seven_species() {
  auto spec=test::test_thermophysical_spec();
  spec.species.assign(7,test::test_air());
  const double split=spec.species.front().temperature_switch;
  for(int i=0;i<7;++i) {
    auto& s=spec.species[i];
    s.stable_name=std::string(1,char('a'+i));
    s.molecular_weight=20.+i;
    // Different slopes, continuous cp and h at the switch.
    s.nasa7_low[1]=.25/split;
    s.nasa7_high[0]+=.25;
    s.nasa7_high[5]=-.125*split;
  }
  // Catalog index 2 is the balance species, last in transported order.
  const int permutation[]{5,1,6,0,4,3};
  TransportedScalarSpec order[6]{};
  for(int i=0;i<6;++i)
    order[i]={spec.species[permutation[i]].stable_name,TransportedScalarRole::species};
  SupersonicGas gas;
  check(bool(SupersonicGas::compile(spec,{order,6},gas)),"permuted gas");
  detail::ReactionBracket bracket;
  bracket.bind(gas);
  check(bracket.enabled && bracket.packed && bracket.probes.size()==7,"seven species probe");

  auto probe=[&](double (&y)[6],std::size_t ref,double t,double hint) {
    double h{},cp{},r{};
    check(bool(gas.thermo().mixture_enthalpy(t,{y,6},h,cp,r)),"reference energy");
    const double e=h-r*t;
    detail::ProbeMixture mix{bracket.probes.data(),spec.minimum_temperature,spec.maximum_temperature};
    check(bracket.inside({y,6},e,0.,&mix) && mix.reference==ref,"tied reference");
    check(bool(mix.table)==bracket.packed,"selected polynomial layout");
    detail::CaloricCurve<detail::ProbeMixture> curve{mix,{y,6}};
    double a{},b{},c{};
    check(curve.sample(t,a,b,c) && a==h && b==cp && c==r,"probe before fallback");
    compare(gas,bracket,y,0.,e,true,true,hint);
  };
  constexpr double trace=0x1p-46;
  double balance[]{.25,.25,.125,.125-trace,trace,0.};
  double independent[]{.125,.25,.125,.25,.125-trace,trace};
  for(double t:{std::nextafter(split,0.),split,std::nextafter(split,spec.maximum_temperature)}) {
    probe(balance,6,t,t);
    probe(independent,1,t,t);
  }
  probe(independent,1,1200.,800.);

  // One different switch must restore the per-species branch on rebind.
  auto& s=spec.species[1];
  s.temperature_switch=1100.;
  s.nasa7_low[1]=.25/s.temperature_switch;
  s.nasa7_high[5]=-.125*s.temperature_switch;
  check(bool(SupersonicGas::compile(spec,{order,6},gas)),"mixed switches");
  bracket.bind(gas);
  check(bracket.enabled && !bracket.packed && bracket.probes.size()==7,"per-species switches");
  probe(independent,1,1050.,980.);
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
  seven_species();
  return 0;
}
