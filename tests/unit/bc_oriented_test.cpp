// SPDX-License-Identifier: Apache-2.0
#include "bc_oriented_detail.hpp"
#include "bc_outlet_detail.hpp"
#include "pdf_blocks_detail.hpp"
#include "../support/piso_fixture.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace {
using namespace hundun;
using detail::PortMaterial;
constexpr double inside=.15, outside=.75;
constexpr Real3 normal{2./7.,-3./7.,6./7.};

// Independent right-handed rotation. The two tangent directions are arbitrary.
Real3 rotate(Real3 u) {
  return {(2*u.x+3*u.y-6*u.z)/7.,(-3*u.x+6*u.y+2*u.z)/7.,
          (6*u.x+2*u.y+3*u.z)/7.};
}

GasFace state(const SupersonicGas& gas,double p,double t,Real3 v,const double& y) {
  double h{},cp{},r{};
  if (!gas.thermo().mixture_enthalpy(t,{&y,1},h,cp,r)) return {};
  const double rho=p/(r*t), gamma=cp/(cp-r);
  const double e=h-r*t+.5*(v.x*v.x+v.y*v.y+v.z*v.z);
  return {rho,p,t,v,rho*e,std::sqrt(gamma*r*t),gamma,{&y,1}};
}

bool near(double x,double y) {
  return std::abs(x-y)<=5.e-12*std::max({1.,std::abs(x),std::abs(y)});
}

// Equal thermodynamics isolate material transport. A stationary reservoir
// and u_i=-2c give s_L=-3c, s_R=c and p*=(1-gamma)p without forcing HLLE.
bool counterflow() {
  auto spec=test::test_thermophysical_spec();
  auto second=test::test_air();
  second.stable_name="B";
  spec.species.push_back(second);
  const TransportedScalarSpec first{"air",TransportedScalarRole::species};
  SupersonicGas gas;
  if(!SupersonicGas::compile(spec,{&first,1},gas)) return false;
  constexpr Real3 n{1.,0.,0.};
  constexpr double yl=.75,yr=.15,area=.002,weight=.25;
  GasPort port;
  port.kind=GasPortKind::pressure_outlet;
  port.pressure_pa=1.e5;
  port.reference=state(gas,port.pressure_pa,800.,{},yr);
  const double c=port.reference.sound_speed;
  const auto cell=state(gas,port.pressure_pa,800.,{-2.*c,0.,0.},yl);
  const double j=.25*cell.density*c;
  detail::metric::OutletTrace trace;
  GasFlux f;
  double y{};
  f.species={&y,1};
  if(!detail::metric::outlet_trace(gas.thermo(),port,n,cell,f,trace) ||
     trace.kind!=detail::metric::OutletFlow::exterior || f.fallback!=GasFallback::pressure ||
     !near(f.left_speed,-3.*c) || !near(f.right_speed,c) ||
     !near(trace.left,j) || !near(trace.right,-3.*j) || !near(f.mass,-2.*j) ||
     !(y>0.) || !near(y,j*(yl-3.*yr)) || !near(f.mass-y,j*((1.-yl)-3.*(1.-yr)))) return false;

  detail::BlockSamples pdf;
  pdf.stage.resize(6);
  pdf.weighted.resize(6);
  if(!pdf.record(0,1,area,f.mass,trace.left,trace.right)) return false;
  pdf.integrate(weight);
  const auto rates=pdf.weighted[1];
  if(!near(rates.left,weight*area*j) || !near(rates.right,-3.*weight*area*j)) return false;
  // Exterior fluctuations are zero. Independently evaluate the two sample
  // fluxes: their deviations cancel, but each loses material to the outlet.
  double sum{};
  for(double dy:{-.01,.01}) {
    const double sample=yl+dy;
    auto l=cell;
    l.fractions={&sample,1};
    GasFlux g;
    double species{};
    g.species={&species,1};
    if(!gas_flux(gas,GasWave::hllc,n,l,port.reference,g) ||
       !near(g.mass,f.mass) || !near(g.momentum.x,f.momentum.x) || !near(g.energy,f.energy) ||
       !near(weight*area*(species-y),rates.left*dy)) return false;
    sum+=species-y;
  }
  std::printf("transonic fallback=pressure left=%.12g right=%.12g mass=%.12g species=%.12g\n",
              trace.left,trace.right,f.mass,y);
  return near(sum,0.);
}

bool compare(const SupersonicGas& gas,GasPort port,GasFace cell,
             PortMaterial expected,bool marked=false) {
  auto tilted=port;
  tilted.direction=rotate(port.direction);
  tilted.reference.velocity=rotate(port.reference.velocity);
  GasFace q=cell;
  q.velocity=rotate(cell.velocity);
  GasControl control;
  control.all_speed=true;
  GasFlux f,g;
  double y{},z{};
  f.species={&y,1};
  g.species={&z,1};
  PortMaterial a{},b{};
  if (!detail::oriented_port(gas,tilted,normal,q,g,control,.5,marked,&b)) return false;
  if (!detail::drive_port(gas.thermo(),.5,port)) return false;
  GasFace l=cell,r=cell;
  if (!detail::gas_boundary(gas,port,0,+1,cell,l,r,&a) || a!=expected || b!=a) return false;
  const auto wave=marked?GasWave::hlle:GasWave::hllc;
  if (!gas_flux(gas,wave,{1.,0.,0.},l,r,f)) return false;
  const auto v=rotate(f.momentum);
  if (!near(f.mass,g.mass) || !near(f.energy,g.energy) || !near(y,z) ||
      !near(v.x,g.momentum.x) || !near(v.y,g.momentum.y) || !near(v.z,g.momentum.z) ||
      !near(f.left_speed,g.left_speed) || !near(f.right_speed,g.right_speed) ||
      f.fallback!=g.fallback) return false;
  const auto& ref=port.reference;
  if (port.kind==GasPortKind::mass_flux_inlet) {
    if (!near(g.mass,-port.mass_flux_kg_m2_s) || !near(z,outside*g.mass) ||
        l.temperature_k!=ref.temperature_k) return false;
  } else if (port.kind==GasPortKind::total_inlet) {
    // Keep the inlet root's own stopping criterion separate from rotational equivalence.
    const double target=-cell.velocity.x+(l.pressure_pa-cell.pressure_pa)/
                        (cell.density*cell.sound_speed);
    if (!(target>l.sound_speed) || !(std::abs(l.velocity.x+l.sound_speed)<2.e-11*l.sound_speed) ||
        !near(z,outside*g.mass) ||
        !near(g.energy/g.mass,(ref.energy_density+ref.pressure_pa)/ref.density)) return false;
  } else if (a==PortMaterial::interior) {
    if (!(g.mass>0.) || !near(z,inside*g.mass) ||
        l.velocity.y!=cell.velocity.y || l.velocity.z!=cell.velocity.z) return false;
  } else if (!(g.mass<0.) || l.fractions.data!=cell.fractions.data ||
             r.fractions.data!=ref.fractions.data) return false;
  std::printf("kind=%d source=%d marked=%d mass=%.12g species=%.12g energy=%.12g\n",
              int(port.kind),int(b),int(marked),g.mass,z,g.energy);
  return true;
}
}  // namespace

int main() {
  using namespace hundun;
  auto spec=test::test_thermophysical_spec();
  auto second=test::test_air();
  second.stable_name="B";
  second.molecular_weight=32.;
  second.nasa7_low[1]=second.nasa7_high[1]=2.e-4;
  spec.species.push_back(second);
  const TransportedScalarSpec first{"air",TransportedScalarRole::species};
  SupersonicGas gas;
  if (!SupersonicGas::compile(spec,{&first,1},gas)) return 1;
  const auto cell=state(gas,1.e5,800.,{25.,18.,-26.},inside);
  GasPort inlet;
  inlet.kind=GasPortKind::mass_flux_inlet;
  inlet.reference=state(gas,1.e5,690.,{},outside);
  inlet.mass_flux_kg_m2_s=30.;
  inlet.direction={-.8,.48,.36};
  if (!compare(gas,inlet,cell,PortMaterial::prescribed)) return 2;
  inlet.kind=GasPortKind::total_inlet;
  inlet.reference=state(gas,8.e5,900.,{},outside);
  if (!compare(gas,inlet,cell,PortMaterial::prescribed)) return 3;
  GasPort outlet;
  outlet.kind=GasPortKind::pressure_outlet;
  outlet.pressure_pa=96000.;
  outlet.reference=state(gas,1.5e5,620.,{-20.,12.,-35.},outside);
  if (!compare(gas,outlet,cell,PortMaterial::interior)) return 4;
  // An outward cell velocity can still lead to a split Riemann problem.
  const GasDrive drive[]={{0.,96000.,0.},{1.,164000.,0.}};
  outlet.drive={drive,2};
  if (!compare(gas,outlet,cell,PortMaterial::split)) return 5;
  const auto back=state(gas,1.e5,800.,{-25.,18.,-26.},inside);
  if (!compare(gas,outlet,back,PortMaterial::split,true)) return 6;
  // A predicted reversal without exterior material must still fail.
  outlet.reference={};
  auto q=cell;
  q.velocity=rotate(cell.velocity);
  GasFlux f;
  double y{};
  f.species={&y,1};
  if (detail::oriented_port(gas,outlet,normal,q,f,GasControl{},.5)) return 7;
  if (!counterflow()) return 8;
  std::puts("single inclined opening: mass, sonic total state, outflow and re-entry passed");
}
