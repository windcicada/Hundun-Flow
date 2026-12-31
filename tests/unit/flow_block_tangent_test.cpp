// SPDX-License-Identifier: Apache-2.0
#include "flow_block_tangent_detail.hpp"
#include "../support/piso_fixture.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <string>
#include <vector>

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

struct CellState {
  double z[2]{},y[2]{};
  GasConserved state{0.,{},0.,{z,2}};
};

Real3 shifted(Real3 x,Real3 dx,double h) {
  return {x.x+h*dx.x,x.y+h*dx.y,x.z+h*dx.z};
}

// A pressure iterate need not coincide with the thermal pressure, and mid
// can include a lift. Change both independently, along with the physical U.
void panel(const SupersonicGas& gas,const detail::GasCaloric& table,bool back) {
  detail::BlockRun run{Mesh({2,1,1})};
  auto& b=run.mesh.grid;
  const int i=b.index(1,1,1),j=i+1;
  b.wet[i]=b.wet[j]=1;
  b.centre[j]={1.,.3,.2};
  constexpr Real3 normal{.6,.8,0.};
  constexpr double area=2.;
  const Panel f{i,j,1,{{1.2,1.6,0.},{.31,.135,.11}}};
  run.face.resize(b.node.size());
  std::vector<double> p(b.node.size());
  std::vector<Real3> grad(b.node.size());
  std::vector<Predictor> velocity(b.node.size());
  std::vector<Zone> zones;
  PressureSlopes slopes;
  ProjectionFaces model{run,zones,p.data(),grad.data(),velocity.data(),slopes,{},
                        gas.thermo(),1.e-6,nullptr,false,true,true};

  CellState start[2],trial[2];
  double yl[]{.22,.12},yr[]{.1,.34};
  const double shift=back?-160.:0.;
  check(bool(gas.conserve({180000.,700.,{71.+shift,41.,-4.},{yl,2}},start[0].state)) &&
        bool(gas.conserve({174000.,1210.,{52.+shift,47.,3.},{yr,2}},start[1].state)),"base");
  double zl[]{.014,.009},zr[]{.002,-.006};
  const GasConserved left{.035,{2.,-.2,.8},13000.,{zl,2}};
  const GasConserved right{-.013,{-.7,.9,-.4},-4200.,{zr,2}};
  tangent::Direction directions[]{{left,{},715.,{360.,-251.,100.},0.},
                                  {right,{},-242.,{-80.,74.,-125.},0.}};
  const Real3 lift[]{{.8,-.27,.2},{-.5,.4,-.21}};
  const Real3 initial[]{{1200.,400.,-80.},{-600.,-510.,250.}};
  using Values=std::array<double,19>;
  Values exact{};
  auto sample=[&](double h) {
    Values result{};
    for(int k=0;k<2;++k) {
      const int cell=i+k;
      const auto& u=start[k].state;
      auto& v=directions[k];
      const auto& du=v.delta;
      auto& x=trial[k].state;
      x.density=u.density+h*du.density;
      x.energy_density=u.energy_density+h*du.energy_density;
      x.momentum_density=shifted(u.momentum_density,du.momentum_density,h);
      for(int a=0;a<2;++a) x.species_density.data[a]=start[k].z[a]+h*du.species_density.data[a];
      GasRecovery q;
      q.primitive.fractions={trial[k].y,2};
      check(bool(gas.recover(x,q)),"recovery");
      auto& face=run.face[cell];
      face=gas_face(x,q);
      velocity[cell].mid=shifted(face.velocity,lift[k],h);
      p[cell]=(k?191000.:178000.)+h*v.pressure;
      grad[cell]=shifted(initial[k],v.gradient,h);
      const auto u0=face.velocity;
      const int at=5*k;
      result[at]=face.pressure_pa;
      result[at+1]=u0.x; result[at+2]=u0.y; result[at+3]=u0.z;
      result[at+4]=face.sound_speed;
      if(h==0.) {
        Real3 a{},b0{};
        double dp{};
        check(tangent::state(gas.thermo(),face,du,exact[at],a,&table,&v.sound),"state");
        check(tangent::state(gas.thermo(),face,du.density,du.momentum_density,du.energy_density,
                              [&](std::size_t m){return du.species_density.data[m];},dp,b0) &&
              std::abs(dp-exact[at])<=16.*std::numeric_limits<double>::epsilon()*
                std::max(1.,std::abs(dp)) &&
              a.x==b0.x && a.y==b0.y && a.z==b0.z,"predictor path");
        exact[at+1]=a.x; exact[at+2]=a.y; exact[at+3]=a.z;
        exact[at+4]=v.sound;
        v.mid=shifted(a,lift[k],1.);
      }
    }
    auto pack=[](Values& w,const GasFlux& value,double scale) {
      w[12]=scale*value.mass;
      w[13]=scale*value.momentum.x; w[14]=scale*value.momentum.y;
      w[15]=scale*value.momentum.z; w[16]=scale*value.energy;
      w[17]=scale*value.species.data[0]; w[18]=scale*value.species.data[1];
    };
    ProjectionFlux base{};
    double y[2]{};
    base.gas.species={y,2};
    check(model.interior(f,normal,area,base) &&
          (back?base.normal_velocity<-1.:base.normal_velocity>1.),"fixed donor");
    result[10]=area*base.normal_velocity;
    result[11]=base.pressure;
    pack(result,base.gas,area);
    if(h==0.) {
      double dy[2]{};
      GasFlux df{};
      df.species={dy,2};
      check(tangent::face(model,f,base,directions[0],directions[1],df,exact[10],exact[11]),
            "implicit tangent");
      pack(exact,df,1.);
    }
    return result;
  };

  sample(0.);
  constexpr double h=1./512.;
  const auto a=sample(h),b0=sample(-h),c=sample(.5*h),d=sample(-.5*h);
  double worst{};
  for(std::size_t k=0;k<exact.size();++k) {
    const double coarse=(a[k]-b0[k])/(2.*h),fine=(c[k]-d[k])/h;
    const double estimate=(4.*fine-coarse)/3.;
    const double error=std::abs(estimate-exact[k])/std::max(1.,std::abs(exact[k]));
    if(!(error<=1.e-7))
      std::fprintf(stderr,"index=%zu exact=%.17g difference=%.17g\n",k,exact[k],estimate);
    check(error<=1.e-7,"directional derivative");
    worst=std::max(worst,error);
  }
  std::printf("donor=%s max_error=%.9g dQ=%.12g dpf=%.12g dm=%.12g dE=%.12g\n",
              back?"right":"left",worst,exact[10],exact[11],exact[12],exact[16]);
}
}  // namespace

int main() {
  auto spec=test::test_thermophysical_spec();
  spec.species.assign(3,test::test_air());
  for(int i=0;i<3;++i) {
    auto& s=spec.species[i];
    s.stable_name=std::string(1,char('a'+i));
    s.molecular_weight=18.+8.*i;
    s.nasa7_low[0]=3.25+.2*i;
    s.nasa7_low[1]=.0002*(1+i);
    s.nasa7_low[2]=1.e-8*(3-i);
    s.nasa7_low[5]=1800.*(i-1);
    s.nasa7_high=s.nasa7_low;
  }
  const TransportedScalarSpec order[]{{"c",TransportedScalarRole::species},
                                      {"a",TransportedScalarRole::species}};
  SupersonicGas gas;
  check(bool(SupersonicGas::compile(spec,{order,2},gas)),"gas");
  std::vector<detail::GasCaloric::Polynomial> coefficients;
  const auto table=detail::GasCaloric::export_table(gas,coefficients);
  panel(gas,table,false);
  panel(gas,table,true);
  return 0;
}
