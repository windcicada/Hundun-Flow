// SPDX-License-Identifier: Apache-2.0
#include "bc_viscous_detail.hpp"
#include "supersonic_sweep_detail.hpp"
#include "../support/piso_fixture.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace {
using namespace hundun;
using namespace hundun::detail::metric;
constexpr double y=.18;

bool near(double a,double b) {
  return std::abs(a-b)<=2.e-12*std::max({1.e-9,std::abs(a),std::abs(b)});
}

bool axes(const SupersonicGas& gas,const GasFace& q,detail::GasTransport& tr) {
  GasGrid grid;
  grid.cells={1,1,1};
  grid.spacing={1.4,1.4,1.4};
  const ViscousCell cell{q};
  for (unsigned d=0;d<3;++d) for (int side:{-1,1}) for (double tw:{0.,360.,830.}) {
    const unsigned slot=2*d+(side>0);
    auto& wall=grid.ports[slot];
    wall.kind=GasPortKind::no_slip;
    wall.wall_temperature=tw;
    tr.stage={};
    double j{},k{};
    GasFlux old{},f{};
    old.species={&j,1};
    f.species={&k,1};
    if (!tr.add(gas,grid,&q,0,0,d,side,old,nullptr)) return false;
    Real3 s{};
    (d==0?s.x:d==1?s.y:s.z)=1.96*side;
    const Face face{s,{},2.8,{}};
    WallDiffusion out{};
    if (!add_no_slip(face,cell,tw,tr,f,out)) return false;
    if (!near(side*old.momentum.x,f.momentum.x) || !near(side*old.momentum.y,f.momentum.y) ||
        !near(side*old.momentum.z,f.momentum.z) || !near(side*old.energy,f.energy) ||
        f.mass!=0. || k!=0. || j!=0.) return false;
    const auto* integrated=tr.stage.walls.data()+5*slot;
    if (!near(integrated[0],1.96*out.traction_pa.x) ||
        !near(integrated[1],1.96*out.traction_pa.y) ||
        !near(integrated[2],1.96*out.traction_pa.z) ||
        !near(integrated[3],1.96*out.heat_in_w_m2) || integrated[4]!=0.) return false;
  }
  return true;
}

bool oblique(const SupersonicGas& gas,const GasFace& q) {
  // d=(.2,.1,.8), |S|=2.8, distance normal to the wall .7, not |d|.
  Face face;
  const std::array<Real3,4> points{{{-.1,-2.1,-.2},{.5,-1.7,-.2},
                                    {.5,2.3,1.8},{-.1,1.9,1.8}}};
  if (!build_face(points,{},{.2,.1,.8},face)) return false;
  const Real3 n{2./7.,-3./7.,6./7.};
  constexpr double mu=2.1e-5,lambda=.07;
  FaceMaterial material{};
  material.molecular={mu,lambda};
  // u=0 on the plane, du/dn=(-10,10,-20). The normal traction
  // of a Stokes fluid must be (4/3) mu du_n/dn.
  const double third=-170./21.;
  const Real3 stress{mu*(-10.+third*n.x),mu*(10.+third*n.y),mu*(-20.+third*n.z)};
  ViscousCell cell{q};
  cell.eddy=1.; // no eddy viscosity at a resolved wall
  cell.temperature={10.,70.,-6.}; // internal tangents do not prescribe wall data
  double j{};
  GasFlux base{};
  base.species={&j,1};
  std::uint64_t tails{};
  if (!detail::wall_flux(&gas.thermo(),q,n,base,tails)) return false;
  for (double tw:{0.,353.,500.,647.}) {
    GasFlux f=base;
    WallDiffusion out{};
    if (!add_no_slip(face,cell,tw,material,f,out)) return false;
    const double heat=tw?lambda*(tw-500.)/.7:0.;
    const double thermal=tw?lambda*(q.gamma-1.)*500./q.pressure_pa:0.;
    const double rate=std::max((4./3.)*mu/q.density,thermal)/.7;
    if (!near(out.rate_m_s,rate) || !near(out.heat_in_w_m2,heat) ||
        !near(out.traction_pa.x,stress.x) || !near(out.traction_pa.y,stress.y) ||
        !near(out.traction_pa.z,stress.z) || !near(dot(n,out.traction_pa),4.*mu*third) ||
        !near(f.energy,-heat) || !near(f.momentum.x,base.momentum.x-stress.x) ||
        !near(f.momentum.y,base.momentum.y-stress.y) ||
        !near(f.momentum.z,base.momentum.z-stress.z) || f.mass!=0. || j!=0. ||
        f.left_speed!=base.left_speed || f.right_speed!=base.right_speed ||
        f.fallback!=base.fallback) return false;
  }
  return true;
}
}  // namespace

int main() {
  using namespace hundun;
  auto spec=test::test_thermophysical_spec();
  auto second=test::test_air();
  second.stable_name="other";
  second.molecular_weight=32.;
  spec.species.push_back(second);
  for (auto& s:spec.species) {
    s.transport_law=TransportLaw::sutherland;
    s.transport_reference_temperature=300.;
    s.sutherland_temperature=110.;
    s.prandtl=.72;
    s.conductivity=0.;
  }
  const TransportedScalarSpec first{"air",TransportedScalarRole::species};
  SupersonicGas gas;
  detail::GasTransport tr;
  tr.composition.resize(2);
  tr.mass_flux.resize(2);
  if (!SupersonicGas::compile(spec,{&first,1},gas) ||
      !TransportPlan::compile(spec,gas.thermo(),tr.material)) return 1;
  double h{},cp{},r{};
  if (!gas.thermo().mixture_enthalpy(500.,{&y,1},h,cp,r)) return 2;
  const double rho=101325./(500.*r),gamma=cp/(cp-r);
  const GasFace q{rho,101325.,500.,{7.,-7.,14.},rho*(h-500.*r+147.),
                  std::sqrt(gamma*r*500.),gamma,{&y,1}};
  if (!axes(gas,q,tr)) return 3;
  if (!oblique(gas,q)) return 4;
  std::puts("stationary no-slip: six normals, affine traction, wall heat and rate passed");
}
