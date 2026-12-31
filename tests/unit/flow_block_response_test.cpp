// SPDX-License-Identifier: Apache-2.0
#include "flow_block_response_detail.hpp"
#include "flow_block_tangent_detail.hpp"
#include "../support/piso_fixture.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

namespace {
using namespace hundun;
using namespace hundun::detail::metric;
namespace response=hundun::detail::block_response;
namespace tangent=hundun::detail::block_tangent;

void check(bool ok,const char* name) {
  if(!ok) {
    std::fprintf(stderr,"failed: %s\n",name);
    std::exit(1);
  }
}

void near(double value,double expected,const char* name) {
  check(std::abs(value-expected)<=2.e-12*std::max(1.,std::abs(expected)),name);
}
}  // namespace

int main() {
  auto spec=test::test_thermophysical_spec();
  spec.species.push_back(test::test_air());
  spec.species[1].stable_name="other";
  spec.species[1].molecular_weight=25.;
  const TransportedScalarSpec order{"air",TransportedScalarRole::species};
  SupersonicGas gas;
  check(bool(SupersonicGas::compile(spec,{&order,1},gas)),"gas");

  detail::BlockRun run{Mesh({2,1,1})};
  auto& b=run.mesh.grid;
  const int i=b.index(1,1,1),j=i+1;
  b.wet[i]=b.wet[j]=1;
  b.centre[j]={.00045,.0001,.00006};
  constexpr Real3 n{.6,.8,0.};
  constexpr double area=2.e-7,h=1.45e-7;
  const Panel f{i,j,1,{{1.2e-7,1.6e-7,0.},{.000123,.000071,.00004}}};
  const auto size=b.node.size();
  run.face.resize(size);
  double y[2]{};
  for(int k=0;k<2;++k) {
    double z{},fraction=k?.75:.25;
    GasConserved u{0.,{},0.,{&z,1}};
    GasRecovery q{};
    q.primitive.fractions={y+k,1};
    check(bool(gas.conserve({101325.,k?1450.:1595.,{3.,-2.,8.+k},{&fraction,1}},u)) &&
          bool(gas.recover(u,q)),"physical donor");
    run.face[i+k]=gas_face(u,q);
  }

  std::vector<double> p(size,101620.),dp(size);
  std::vector<Real3> g(size),dg(size);
  std::vector<Predictor> velocity(size);
  std::vector<Zone> zones;
  PressureSlopes slopes;
  ProjectionFaces model{run,zones,p.data(),g.data(),velocity.data(),slopes,{},
                        gas.thermo(),h,nullptr,false,true,true};
  dp[i]=55.; dp[j]=-63.;
  dg[i]={20000.,-7000.,5000.};
  dg[j]={-12000.,4000.,-8000.};
  double dun{},dpf{},t{};
  check(response::project(b,f,n,h,run.face.data(),dp.data(),dg.data(),dun,dpf,t),"lift");
  near(t,weight(b,f),"weight");

  // Compare the unit-area response against the integrated tangent at
  // fixed physical U. Test both donors and the zero-speed owner branch.
  double zero{};
  const GasConserved fixed{0.,{},0.,{&zero,1}};
  auto direction=[&](int k) -> tangent::Direction {
    const double a=-h/run.face[k].density;
    return {fixed,{a*dg[k].x,a*dg[k].y,a*dg[k].z},dp[k],dg[k],0.};
  };
  for(double speed:{40.,-40.,0.}) {
    velocity[i].mid=velocity[j].mid={speed,0.,0.};
    double base_z{},dz{},dz_area{},dq{},dfp{};
    ProjectionFlux base{};
    base.gas.species={&base_z,1};
    check(model.interior(f,n,area,base),"physical trace");
    GasFlux unit{},total{};
    unit.species={&dz,1};
    total.species={&dz_area,1};
    check(tangent::face(model,f,base,direction(i),direction(j),total,dq,dfp),"tangent");
    const auto& donor=run.face[base.normal_velocity>=0.?i:j];
    check(response::flux(donor,n,base.normal_velocity,base.pressure,dun,dpf,unit),"increment");
    near(dun,dq/area,"normal velocity");
    near(dpf,dfp,"skew pressure");
    near(unit.mass,total.mass/area,"mass");
    near(unit.momentum.x,total.momentum.x/area,"x");
    near(unit.momentum.y,total.momentum.y/area,"y");
    near(unit.momentum.z,total.momentum.z/area,"z");
    near(unit.energy,total.energy/area,"pressure work");
    near(dz,dz_area/area,"species");
  }
  // At zero diagonal the filter remains live, but annihilates affine dp.
  check(response::project(b,f,n,0.,run.face.data(),dp.data(),dg.data(),dun,dpf) &&
        std::abs(dun)>.01,"spatial filter");
  dg[j]=dg[i];
  dp[j]=dp[i]+dot(dg[i],b.centre[j]);
  check(response::project(b,f,n,0.,run.face.data(),dp.data(),dg.data(),dun,dpf),"affine");
  near(dun,0.,"affine filter");
  near(dpf,dp[i]+dot(dg[i],f.face.centre),"affine pressure");
  return 0;
}
