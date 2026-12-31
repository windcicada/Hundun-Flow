// SPDX-License-Identifier: Apache-2.0
#include "flow_block_inlet_detail.hpp"
#include "bc_block_wave_detail.hpp"
#include "bc_swirl_detail.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace {
using namespace hundun;
using namespace hundun::detail::metric;
namespace tangent=hundun::detail::block_tangent;

void check(bool ok,const char* name) {
  if(!ok) {
    std::fprintf(stderr,"failed: %s\n",name);
    std::exit(1);
  }
}

Real3 add(Real3 a,Real3 b,double h) {
  return {a.x+h*b.x,a.y+h*b.y,a.z+h*b.z};
}

GasPort supply(Real3 direction) {
  static const double y[]{.25,.6};
  GasPort port{};
  port.kind=GasPortKind::mass_flux_inlet;
  port.direction=direction;
  port.mass_flux_kg_m2_s=82.;
  // Frozen static state with a nonzero formation term.
  port.reference={1.2,120000.,320.,{},-1.23e6,std::sqrt(140000.),1.4,{y,2}};
  return port;
}

using Packet=std::array<double,8>;

Packet packet(double p,const GasFlux& f,double a) {
  return {p,a*f.mass,a*f.momentum.x,a*f.momentum.y,a*f.momentum.z,
          a*f.energy,a*f.species.data[0],a*f.species.data[1]};
}

double run(double side,bool swirl) {
  const Real3 n{.36*side,.48*side,.8*side};
  constexpr double area=1.7;
  const auto s=add({},n,area);
  const auto inward=add({},n,-1.);
  auto port=supply(inward);
  if(swirl) check(detail::swirl_direction(inward,inward,{-.8,.6,0.},.75,port.direction),
                  "oriented injection");
  const double cosine=-dot(port.direction,n);
  const Real3 mid=add({-4.,3.,0.},n,-35.);
  GasFace cell{};
  cell.density=1.02;
  cell.sound_speed=410.;
  cell.pressure_pa=122500.;
  cell.velocity={10.,11.,12.}; // must use mid, not the previous velocity
  GasFace base;
  check(bool(detail::point::normal_mass_inlet(port,cell,cosine,dot(mid,n),base)),"inlet");
  tangent::Inlet row;
  check(tangent::inlet(port,cell,mid,s,base,row),"linearization");

  struct Direction { double rho,sound; Real3 velocity; double pressure; };
  const Direction directions[]{{.035,0.,{},0.},{0.,17.,{},0.},{0.,0.,{4.,3.,-1.},0.},
                               {0.,0.,{},2500.},{.035,17.,{4.,3.,-1.},2500.}};
  double worst{};
  for(const auto& d:directions) {
    auto physical=[&](double h) {
      GasFace q=cell,b;
      q.density+=h*d.rho;
      q.sound_speed+=h*d.sound;
      q.pressure_pa+=h*d.pressure;
      const auto u=add(mid,d.velocity,h);
      check(bool(detail::point::normal_mass_inlet(port,q,cosine,dot(u,n),b)),"same branch");
      double y[2]{};
      GasFlux flux{};
      flux.species={y,2};
      carry(flux,n,b.pressure_pa,-port.mass_flux_kg_m2_s,b.velocity,
            (b.energy_density+b.pressure_pa)/b.density,b.fractions);
      return packet(b.pressure_pa,flux,area);
    };
    double y[]{1.,2.},pb{};
    GasFlux change{};
    change.mass=1.;
    change.species={y,2};
    check(row.apply(d.rho,d.sound,d.velocity,d.pressure,change,pb),"variation");
    check(change.mass==0. && y[0]==0. && y[1]==0.,"fixed supply");
    const auto exact=packet(pb,change,1.);
    constexpr double h=1./512.;
    const auto a=physical(h),b=physical(-h),c=physical(.5*h),e=physical(-.5*h);
    for(std::size_t k=0;k<exact.size();++k) {
      const double diff=(4.*(c[k]-e[k])/h-(a[k]-b[k])/(2.*h))/3.;
      const double error=std::abs(diff-exact[k])/std::max(1.,std::abs(exact[k]));
      if(!(error<=1.e-7))
        std::fprintf(stderr,"index=%zu exact=%.17g difference=%.17g\n",k,exact[k],diff);
      check(error<=1.e-7,"directional derivative");
      worst=std::max(worst,error);
    }
    // Eliminate the inlet momentum response from a local scalar diagonal.
    constexpr double k=.001; // h/(V*rho*K_m)
    const double coupled=pb/(1.+k*dot(row.mid,row.momentum));
    const auto dv=add(d.velocity,row.momentum,-k*coupled);
    check(std::abs(row.pressure(d.rho,d.sound,dv,d.pressure)-coupled)<=
          1.e-12*std::max(1.,std::abs(coupled)),"local elimination");
  }
  std::printf("side=%g swirl=%d max_error=%.9g dE_dp=%.12g\n",side,int(swirl),worst,row.energy);
  return row.energy;
}

// A valid physical root very close to choking must not activate this tangent.
void sonic() {
  auto port=supply({1.,0.,0.});
  const auto& ref=port.reference;
  const double speed=ref.sound_speed*(1.-1.e-10);
  port.mass_flux_kg_m2_s=ref.density*speed;
  GasFace q{},b;
  q.density=.25;
  q.sound_speed=400.;
  q.pressure_pa=ref.pressure_pa-q.density*q.sound_speed*speed;
  check(bool(detail::point::normal_mass_inlet(port,q,1.,0.,b)),"valid near sonic");
  tangent::Inlet row;
  check(!tangent::inlet(port,q,{}, {-1.,0.,0.},b,row),"decline near sonic");
}
}  // namespace

int main() {
  for(double side:{-1.,1.}) {
    const double normal=run(side,false),oblique=run(side,true);
    check(normal>0. && std::abs(oblique/normal-1.5625)<1.e-12,"full jet kinetic energy");
  }
  sonic();
  return 0;
}
