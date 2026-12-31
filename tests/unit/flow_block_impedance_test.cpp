// SPDX-License-Identifier: Apache-2.0
#include "flow_block_impedance_detail.hpp"
#include "../support/piso_fixture.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

namespace {
using namespace hundun;
namespace tangent=hundun::detail::block_tangent;

void check(bool ok,const char* name) {
  if(!ok) {
    std::fprintf(stderr,"failed: %s\n",name);
    std::exit(1);
  }
}

void near(double value,double expected,const char* name,double limit=2.e-12) {
  if(!(std::abs(value-expected)<=limit*std::max(1.,std::abs(expected)))) {
    std::fprintf(stderr,"%s: %.17g vs %.17g\n",name,value,expected);
    std::exit(1);
  }
}

GasFace recover(const SupersonicGas& gas,const GasConserved& u,double& y) {
  GasRecovery q{};
  q.primitive.fractions={&y,1};
  check(bool(gas.recover(u,q)),"state");
  return gas_face(u,q);
}
}  // namespace

int main() {
  // Identical caloric species let the independent check use R=250,
  // gamma=1.4 exactly even when the tracked species density changes.
  auto spec=test::test_thermophysical_spec();
  spec.species.assign(2,test::test_air());
  spec.species[1].stable_name="other";
  for(auto& s:spec.species) s.molecular_weight=kUniversalGasConstant/250.;
  const TransportedScalarSpec order{"air",TransportedScalarRole::species};
  SupersonicGas gas;
  check(bool(SupersonicGas::compile(spec,{&order,1},gas)),"gas");
  std::vector<detail::GasCaloric::Polynomial> coefficients;
  const auto table=detail::GasCaloric::export_table(gas,coefficients);

  double y=.25,feed=.75,z0{},zb{},yc{},yb{};
  GasConserved u{0.,{},0.,{&z0,1}},ref{0.,{},0.,{&zb,1}};
  check(bool(gas.conserve({87500.,350.,{20.,0.,0.},{&y,1}},u)) &&
        bool(gas.conserve({100000.,400.,{},{&feed,1}},ref)),"states");
  const auto q=recover(gas,u,yc);
  GasPort port{};
  port.kind=GasPortKind::mass_flux_inlet;
  port.reference=recover(gas,ref,yb);
  port.direction={-1.,0.,0.};
  port.mass_flux_kg_m2_s=50.;
  constexpr double trial=73750.,mid=25.,lambda=.0005;
  auto root=[&](const GasFace& face,double speed) {
    GasFace b;
    check(bool(detail::point::normal_mass_inlet(port,face,1.,speed,b)),"positive root");
    return b;
  };
  auto cell=q;
  cell.pressure_pa=trial;
  const auto b=root(cell,mid);
  near(b.pressure_pa,100000.,"boundary pressure");
  near(b.velocity.x,-50.,"inward velocity");
  tangent::Inlet row;
  check(tangent::inlet(port,cell,{mid,0.,0.},{2.,0.,0.},b,row),"inlet");
  tangent::Impedance z;
  check(tangent::impedance(gas.thermo(),table,q,row,1,lambda,z),"local column");

  // S=2, M=1.95, W=2.5. The physical velocity is 20, not mid=25.
  near(z.momentum.x,.000975,"momentum column");
  near(z.energy,.00125,"energy column");
  near(z.eos,-.0073,"pressure column");
  near(z.sound,-.0000146,"sound column");
  near(z.divisor,60.6062/47.,"divisor");

  double dz=.003,px{},cx{};
  const GasConserved x{.02,{3.4,0.,0.},2500.,{&dz,1}};
  Real3 ux{};
  check(tangent::state(gas.thermo(),q,x,px,ux,&table,&cx),"free tangent");
  near(px,974.4,"free pressure");
  near(cx,-1.5512,"free sound");
  const double old=q.velocity.x-mid;
  const double origin=z.known(x.density,cx,{ux.x+old,0.,0.});
  near(origin,-11653.6/60.6062,"known response");
  constexpr Real3 extra{.0004,0.,0.}; // supplied free change per Pa
  const auto boundary=[&](double dp) {
    return z.pressure(origin,dp,{extra.x*dp,0.,0.});
  };

  // Independent linear residuals, including pressure feedback in the row.
  const double storage=1./(lambda*350.*350.);
  const double defect=87500.-trial+974.4;
  double diagonal=storage,rhs=storage*defect;
  check(z.adjust(storage,origin,diagonal,rhs,extra),"Schur row");
  const double dp=rhs/diagonal;
  const double pb=boundary(dp);
  near(dp-.0073*pb,defect,"EOS equation");
  near(60.6062*pb-45.6*dp,-11653.6,"boundary equation");

  // For an independent pressure direction, differentiate the physical
  // root after the local momentum and energy response are substituted.
  constexpr double step=250.;
  const double db=boundary(step);
  near(db,-253.6/60.6062,"root variation");
  auto m=x.momentum_density;
  double e=x.energy_density;
  check(z.recover(db,m,e),"back substitution");
  near(m.x+.000975*db,3.4,"momentum residual");
  near(e+.00125*db,2500.,"energy residual");
  auto trace=[&](double h) {
    double partial=z0+h*dz,mix{};
    const GasConserved v{u.density+h*x.density,{u.momentum_density.x+h*m.x,0.,0.},
                         u.energy_density+h*e,{&partial,1}};
    auto face=recover(gas,v,mix);
    const double speed=mid+(face.velocity.x-q.velocity.x)+h*(old+extra.x*step);
    face.pressure_pa=trial+h*step;
    return root(face,speed).pressure_pa;
  };
  constexpr double h=1./512.;
  const double coarse=(trace(h)-trace(-h))/(2.*h);
  const double fine=(trace(.5*h)-trace(-.5*h))/h;
  const double diff=(4.*fine-coarse)/3.;
  near(diff,db,"directional derivative",1.e-7);
  std::printf("D=%.12g dpb=%.12g diff=%.12g eos_residual=%.12g root_residual=%.12g\n",
              z.divisor,db,diff,dp-.0073*pb-defect,60.6062*pb-45.6*dp+11653.6);

  check(!tangent::impedance(gas.thermo(),table,q,row,2,lambda,z),"multiple inlets");
  check(!tangent::impedance(gas.thermo(),table,q,{},1,lambda,z),"declined inlet");
  row.mid={-1./(lambda*row.momentum.x),0.,0.};
  row.sound=0.;
  check(!tangent::impedance(gas.thermo(),table,q,row,1,lambda,z),"singular divisor");
  return 0;
}
