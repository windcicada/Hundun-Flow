// SPDX-License-Identifier: Apache-2.0
#include "flow_block_flux_detail.hpp"
#include "flow_block_wall_detail.hpp"
#include "../support/piso_fixture.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace {
using namespace hundun;
using namespace hundun::detail::metric;

void check(bool ok,const char* where) {
  if(!ok) {
    std::fprintf(stderr,"failed: %s\n",where);
    std::exit(1);
  }
}

bool near(double a,double b) {
  return std::abs(a-b)<=5.e-12*std::max({1.,std::abs(a),std::abs(b)});
}

std::array<double,6> packet(const GasFlux& f) {
  return {f.mass,f.momentum.x,f.momentum.y,f.momentum.z,f.energy,f.species.data[0]};
}

void panel() {
  auto spec=test::test_thermophysical_spec();
  auto second=test::test_air();
  second.stable_name="B";
  second.nasa7_low[0]=second.nasa7_high[0]=4.5;
  spec.species.push_back(second);
  const TransportedScalarSpec first{"air",TransportedScalarRole::species};
  SupersonicGas gas;
  check(bool(SupersonicGas::compile(spec,{&first,1},gas)),"gas");
  detail::BlockRun s{Mesh({2,1,1})};
  auto& b=s.mesh.grid;
  const int i=b.index(1,1,1),j=i+1;
  const std::size_t count=b.node.size();
  s.face.resize(count);
  s.slot.resize(count);
  s.slot[j]=1;
  const double y[2]{.25,.75};
  constexpr double pa=2.e5,area=2.;
  constexpr Real3 n{.6,.8,0.},v{4.,3.,1.};
  std::vector<double> p(count,pa);
  std::vector<Real3> g(count);
  std::vector<Predictor> velocity(count);
  auto& conv=s.work.convection;
  conv.allocate(s.slot.data(),2,1,true);
  for(int k:{i,j}) {
    const int slot=s.slot[k];
    const Span<const double> composition{y+slot,1};
    double h{},cp{},r{};
    check(bool(gas.thermo().mixture_enthalpy(700.,composition,h,cp,r)),"mixture");
    const double gamma=cp/(cp-r);
    s.face[k]={1.,pa,pa/r,v,(3.5-y[slot])*pa+13.,std::sqrt(gamma*pa),gamma,composition};
    b.wet[k]=1;
    velocity[k].mid=v;
    conv.usable[slot]=1;
  }
  b.centre[j]={1.,0.,0.};
  b.site[j]=Site::partition;
  const Panel f{i,j,1,{{1.2,1.6,0.},{.5,0.,0.}}};
  // The independent fraction rises by .2 before the dependent one limits it to .125.
  for(auto& bound:conv.ranges) bound={-10.,10.};
  conv.ranges[6].lower=-.125;
  conv.slopes[0].x=-.2;
  conv.slopes[2].x=2.;
  conv.slopes[3].x=-1.;
  conv.slopes[4].x=3.;
  conv.slopes[5].x=.4;
  std::vector<Zone> zones;
  PressureSlopes slopes;
  ProjectionFaces model{s,zones,p.data(),g.data(),velocity.data(),slopes,{},
                        gas.thermo(),1.e-6,nullptr,false,true};
  ProjectionFlux ref{},low{},high{},other{};
  GasFlux delta{},back{};
  double a{},c{},d{},e{},x{},z{};
  ref.gas.species={&a,1}; low.gas.species={&c,1}; high.gas.species={&d,1};
  other.gas.species={&e,1}; delta.species={&x,1}; back.species={&z,1};
  check(model.interior(f,n,area,ref),"original");
  conv.counts={};
  model.imex=true;
  check(model.interior(f,n,area,low) && !conv.counts[0],"implicit only");
  check(model.interior(f,n,area,high,&delta) && conv.counts[3]==1,"complete");
  check(near(high.implicit_mass,4.8) && near(low.gas.mass,4.8) &&
        near(high.gas.mass,4.32) && near(delta.mass,-.48) &&
        near(x,.42) && near(delta.mass-x,-.90),"one donor, signed correction");
  check(near(high.gas.energy,4.8*((4.5-.375)*pa+.45*37.5)) &&
        near(high.gas.momentum.x,4.32*5.+pa*n.x),"pressure force and work once");
  check(high.response.owner==low.response.owner && high.response.neighbor==low.response.neighbor &&
        near(high.response.owner-high.response.neighbor,area*4.8/(s.face[i].gamma*pa)) &&
        high.speed==ref.speed,"implicit response and complete wave bound");
  const Panel reverse{j,i,0,{{-1.2,-1.6,0.},f.face.centre}};
  check(model.interior(reverse,{-.6,-.8,0.},area,other,&back),"reversed");
  for(unsigned k=0;k<6;++k) {
    const double value=packet(high.gas)[k];
    check(value==packet(ref.gas)[k] && near(value,packet(low.gas)[k]+packet(delta)[k]) &&
          near(value,-packet(other.gas)[k]) && near(packet(delta)[k],-packet(back)[k]),"recompose");
  }
  conv.usable[1]=0;
  check(model.interior(f,n,area,high,&delta) && conv.counts[1]==1 &&
        packet(high.gas)==packet(low.gas) && packet(delta)==std::array<double,6>{},"paired fallback");
  check(!model.interior(f,n,area,high,&high.gas),"alias");
  model.reduced=conv.usable.data();
  check(!model.interior(f,n,area,high,&delta),"no hybrid split");
  model.reduced=nullptr;
  // No zones means bind has no collective, just an unmarked static wall.
  b.wet[j]=0;
  s.ports.bind(MPI_COMM_SELF,b,zones);
  ProjectionFlux wall{};
  wall.gas.species={&d,1};
  x=42.; delta.energy=1.;
  check(model.exterior(f,n,area,wall,&delta) && !wall.implicit_mass &&
        near(wall.gas.momentum.y,n.y*pa) && !wall.gas.energy &&
        packet(delta)==std::array<double,6>{},"implicit wall");

  // Left wall, opposite wet cell j supplied by a neighbour. Keep the gas
  // traces distinct from the projected velocities throughout the test.
  const Panel left{i,i-1,0,{{-1.,0.,0.},{-.5,0.,0.}}};
  const WallTraces acoustic{true};
  std::uint64_t tails{};
  auto pressure=[&](WallSample sample) {
    ProjectionFlux out{};
    double species{};
    out.gas.species={&species,1};
    check(acoustic.exterior(model,left,{-1.,0.,0.},1.,out,tails,sample),"acoustic wall");
    check(out.gas.momentum.x==-out.pressure && !out.gas.mass && !out.gas.energy &&
          !species && out.speed>=s.face[i].sound_speed+4.,"wall force and signal");
    return out.pressure;
  };
  b.wet[j]=1;
  s.face[j].velocity.x=12.;
  velocity[i].mid.x=-4.;
  velocity[j].mid.x=-12.;
  check(pressure(WallSample::stage)==pa,"resolved normal slope");
  velocity[j].mid.x=4.;
  const double shock=pressure(WallSample::stage);
  check(shock>pa,"changed stage sees reflected wave");
  check(pressure(WallSample::endpoint)==pa,"probe uses exchanged gas");
  velocity[j].mid.x=-12.;
  check(pressure(WallSample::stage)==pa,"restored iterate");
  b.wet[j]=0;
  check(pressure(WallSample::stage)==shock && !tails,"no back cell uses full wave");
}
}  // namespace

int main() {
  panel();
  return 0;
}
