// SPDX-License-Identifier: Apache-2.0
#include "thermo_remap_detail.hpp"
#include "../support/piso_fixture.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace {
using namespace hundun;
using namespace hundun::detail::remap;

void require(bool ok,const char* message) {
  if (!ok) {
    std::fprintf(stderr,"%s\n",message);
    std::exit(1);
  }
}

struct Sample {
  double mass{},y{};
  GasConserved u{0.,{},0.,{&mass,1}};
  GasFace v{};

  void recover(const SupersonicGas& gas,double c) {
    const auto temporary=resolved(u,c);
    GasRecovery q{};
    q.primitive.fractions={&y,1};
    require(bool(gas.recover(temporary,q)),"energy recovery");
    v=gas_face(temporary,q);
  }

  void set(const SupersonicGas& gas,double p,double t,double fraction) {
    require(bool(gas.conserve({p,t,{10.,180.,-1.},{&fraction,1}},u)),"initial gas");
    recover(gas,0.);
  }
};

double contact(const SupersonicGas& gas,double cold,double hot) {
  Sample a,b,m;
  a.set(gas,1.e5,cold,.15);
  b.set(gas,1.e5,hot,.75);
  auto mix=[](double x,double y){return .6*x+.4*y;};
  m.u.density=mix(a.u.density,b.u.density);
  m.u.momentum_density={mix(a.u.momentum_density.x,b.u.momentum_density.x),
                        mix(a.u.momentum_density.y,b.u.momentum_density.y),
                        mix(a.u.momentum_density.z,b.u.momentum_density.z)};
  m.mass=mix(a.mass,b.mass);
  const auto energy=m.u.energy_density=mix(a.u.energy_density,b.u.energy_density);
  m.recover(gas,0.);
  const auto uncorrected=m.v.pressure_pa;
  auto image=start(a.u,a.v.pressure_pa,0.);
  image.apply(-1.,transfer(a.v,b.v,a.v,.4,0.));
  image.apply(1.,transfer(a.v,b.v,b.v,.4,0.));
  double y=m.mass/m.u.density,c{};
  require(moment(gas.thermo(),m.u.density,{&y,1},image,c),"advection image");
  m.recover(gas,c);
  require(std::abs(uncorrected-1.e5)>100. && std::abs(m.v.pressure_pa-1.e5)<1.e-7,
          "constant pressure");
  require(m.u.energy_density==energy && m.mass==mix(a.mass,b.mass),"immutable state");

  // The composition and the thermal offset must describe the same
  // two-feed trace, including when the face is visited in reverse.
  const GasFace line[]{a.v,m.v,b.v};
  double face_y{},specific{};
  GasFace face{};
  const auto cuts=detail::point::trace(gas.thermo(),{{line,3},1,1,1.},true,{&face_y,1},face);
  require(cuts<8 && face_y>m.y,"resolved material slope");
  require(carry(gas.thermo(),{a.v,0.},{m.v,c},{b.v,0.},face,1,cuts,specific),"carry");
  const double z=(face_y-a.y)/(b.y-a.y);
  auto internal=[](const GasFace& q) {
    return q.energy_density/q.density-.5*(10.*10.+180.*180.+1.);
  };
  const double exact=(1.-z)*internal(a.v)+z*internal(b.v);
  require(std::abs(internal(face)+specific-exact)<1.e-7,"same energy and species trace");
  double opposite{};
  require(carry(gas.thermo(),{b.v,0.},{m.v,c},{a.v,0.},face,-1,cuts,opposite) &&
          std::abs(opposite-specific)<1.e-9,"reversed trace");

  // Relative compression is not a new thermal contact. An existing
  // signed difference travels with its original mass flow.
  auto compressed=m.v;
  compressed.pressure_pa*=1.01;
  compressed.temperature_k*=1.002;
  auto carried=transfer(m.v,compressed,m.v,.25,c/m.u.density);
  require(carried.material==0. && carried.wave>0. && std::abs(carried.extra-.25*c)<1.e-8,
          "compression");
  auto passive=start(m.u,m.v.pressure_pa,c);
  passive.apply(-1.,carried);
  double pending{};
  require(moment(gas.thermo(),.75*m.u.density,{&y,1},passive,pending) &&
          std::abs(pending-.75*c)<1.e-7,"passive moment");
  m.u.energy_density+=350.;
  const double expected=1.e5+350.*(m.v.gamma-1.);
  m.recover(gas,c);
  require(std::abs(m.v.pressure_pa-expected)<1.e-7,"work must change pressure");
  return c;
}

// Independent check of the equal-mass PDF contract. Only the part B
// not already present in the fluctuations is removed from each sample.
void fields(const SupersonicGas& gas) {
  Sample a;
  a.set(gas,1.e5,900.,.5);
  constexpr double b=700.;
  auto mean=[&](double reserve) {
    double sum{};
    for (int f=0;f<4;++f) {
      const double dy=(2*f-3)*.04;
      Sample q;
      q.u.density=a.u.density;
      q.u.momentum_density=a.u.momentum_density;
      q.u.energy_density=a.u.energy_density+dy*2.e5;
      q.mass=a.mass+dy*a.u.density;
      q.recover(gas,reserve);
      sum+=.25*q.v.pressure_pa;
    }
    return sum;
  };
  const double target=mean(b);
  double c{},y=a.mass/a.u.density;
  const auto image=start(a.u,target,0.);
  require(moment(gas.thermo(),a.u.density,{&y,1},image,c),"sample remap");
  a.recover(gas,c);
  const double twice=mean(c);
  require(std::abs(a.v.pressure_pa-target)<1.e-7 && std::abs(twice-target)>1.,"sample split");
  std::printf("C=%.12g B=%.12g mean_p=%.12g carrier_error=%.9g double_count_error=%.9g\n",
              c,b,target,a.v.pressure_pa-target,twice-target);
}
}  // namespace

int main() {
  using namespace hundun;
  auto spec=test::test_thermophysical_spec();
  spec.species.assign(2,test::test_air());
  spec.species[0].stable_name="light";
  spec.species[0].molecular_weight=12.;
  spec.species[0].nasa7_low[0]=spec.species[0].nasa7_high[0]=4.5;
  const TransportedScalarSpec species{"light",TransportedScalarRole::species};
  SupersonicGas gas;
  require(bool(SupersonicGas::compile(spec,{&species,1},gas)),"thermo");
  const double a=contact(gas,600.,1150.),b=contact(gas,1150.,600.);
  require(a*b<0.,"signed moment");
  std::printf("contact_C=%.12g,%.12g compression=ok pressure_work=ok\n",a,b);
  fields(gas);
}
