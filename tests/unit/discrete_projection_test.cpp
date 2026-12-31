// SPDX-License-Identifier: Apache-2.0
#include "discrete_projection_detail.hpp"
#include "discrete_gradient_detail.hpp"
#include "flow_block_limit_detail.hpp"
#include "flow_pressure_stage_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

namespace {
using namespace hundun;
using namespace hundun::detail::projection;
void check(bool ok,const char* where) {
  if (!ok) {std::fprintf(stderr,"failed: %s\n",where); std::exit(1);}
}
bool close(double x,double y,double eps=3.e-14) {
  return std::abs(x-y)<=eps*std::max({1.,std::abs(x),std::abs(y)});
}
void wave_window() {
  using hundun::detail::PressureWindow;
  namespace imex=hundun::detail::imex;
  const PressureWindow plain{},gkc{2.e5,false},mixed{2.e5,true},
                       les{0.,false,true},resolved{2.e5,false,true};
  check(!plain.staged_waves() && !mixed.staged_waves() &&
        !plain.wave_ok(1.1) && !mixed.wave_ok(1.1),"old full wave limits");
  check(gkc.staged_waves() && gkc.wave_ok(1.5) && !gkc.wave_ok(2.),"old DIRK limit");
  check(les.staged_waves() && std::isinf(les.wave_step(.42,5.e6,0.)) &&
        close(les.wave_step(.42,5.e6),84.e-9) && !les.wave_ok(2.) && les.wave_ok(2.,0.) &&
        !les.wave_ok(1.,imex::invalid) && !les.wave_ok(imex::invalid,0.),"classified waves only");
  check(close(les.step(2.e-6,4.2e5,.42),1.e-6) &&
        close(resolved.step(2.e-6,4.2e5,.42),250.e-9) &&
        !les.stable(2.e-6,6.e5),"transport and frequency remain independent");
  GasFace l{},r{};
  l.pressure_pa=r.pressure_pa=1.e5;
  l.sound_speed=r.sound_speed=400.;
  const Real3 n{1.,0.,0.};
  l.velocity={0.,500.,0.};
  check(!imex::interior(l,r,n,1.e5,1.e5,1.e5,0.),"tangential shear");
  l.velocity.x=110.;
  r.velocity.x=-110.;
  check(imex::interior(l,r,n,1.e5,1.e5,1.e5,0.)==imex::compression &&
        imex::interior(r,l,{-1.,0.,0.},1.e5,1.e5,1.e5,0.)==imex::compression,
        "normal compression on both sides");
  check(imex::change(1.e5,7.5e4)==imex::pressure &&
        !std::isfinite(imex::change(0.,1.e5)),"pressure jump and invalid absolute pressure");
  l.velocity={};
  GasPort port{};
  port.kind=GasPortKind::pressure_outlet;
  port.reference=l;
  check(!imex::boundary(l,n,&port,1.e5,1.e5,-1.e-9) &&
        imex::boundary(l,n,&port,1.e5,1.e5,-1.e-3)==imex::reversal &&
        imex::boundary(l,n,&port,1.e5,1.e5,400.)==imex::sonic,"outlet protection");
  port.kind=GasPortKind::mass_flux_inlet;
  check(!imex::boundary(l,n,&port,1.e5,1.e5,-10.) &&
        imex::boundary(l,n,&port,1.e5,1.e5,10.)==imex::reversal,"prescribed inflow");
}

void pressure_fit() {
  namespace m=hundun::detail::metric;
  m::Block b({4,4,3});
  auto centre=[](int i,int j,int k) { return Real3{.13*i*i,.27*j,.09*k*k}; };
  b.each([&](int p,int i,int j,int k) {
    b.wet[p]=1;
    b.centre[p]=centre(i,j,k);
  });
  const int halo=b.index(5,2,2);
  b.wet[halo]=1;
  b.site[halo]=m::Site::partition;
  b.centre[halo]=centre(5,2,2);
  // A different spacing at the same logical index must use the full fit.
  b.centre[b.index(1,3,2)].x+=.005;
  const m::GradientAxes axes(b);
  check(!axes.contains(b,b.index(2,3,2)) && !axes.contains(b,b.index(1,2,2)),
        "variable spacing and dry boundary");
  std::vector<double> phi(b.wet.size());
  auto boundary=[](const m::Panel&) {check(false,"unexpected boundary"); return m::Sample{};};
  for(double offset:{0.,100000.}) {
    for(std::size_t p=0;p<phi.size();++p) phi[p]=offset+.013*p*p-.17*p;
    for(int i=2;i<=4;++i) {
      const int p=b.index(i,2,2);
      Real3 a{},c{};
      check(axes.contains(b,p) && axes.solve(p,i,2,2,phi.data(),a) &&
            m::reconstruct(b,p,phi.data(),boundary,c) &&
            a.x==c.x && a.y==c.y && a.z==c.z,"pressure fit including remote neighbour");
    }
  }
  const int p=b.index(2,2,2);
  auto other=b;
  auto& y=other.centre[p+1].y;
  y=std::nextafter(y,1.);
  check(!axes.contains(other,p) && !m::GradientAxes(other).contains(other,p),"skew fallback");
  other.centre[p-1]=other.centre[p-other.stride[1]];
  other.centre[p+1]=other.centre[p+other.stride[1]];
  Real3 g{};
  check(!m::GradientAxes(other).contains(other,p) &&
        !m::reconstruct(other,p,phi.data(),boundary,g),"singular pressure fit");
}
void geometry() {
  // Skew centres, density ratio four, affine pressure, force integral
  // supplied directly across a piecewise constant source.
  const Face face{{2.,0.,0.},{.25,.125,0.},.25};
  const Face reverse{{-2.,0.,0.},{-.25,-.125,0.},.75};
  const Cell a{1.,{64.,-32.,0.}},b{4.,{64.,-32.,0.}};
  const double dt=.00025;
  const auto k=metric(face,a,b,12.,0.);
  const double u=-dt*64.*(.75+.25/4.);
  const auto trace=project(k,2.*u,0.,dt,0.);
  check(close(k.gradient,0.) && close(trace.flow,2.*u),"one impulse");
  const double previous=-dt*64./(.75+.25*4.);
  check(std::abs(previous-u)>.003,"density counterexample");
  const auto body=metric(face,{1.,{}},{4.,{}},3.5,3.5);
  check(project(body,0.,0.,dt,0.).flow==0.,"force balance");
  const auto x=metric(face,a,b,12.5,0.);
  const auto y=metric(reverse,b,a,-12.5,0.);
  const auto left=project(x,2.*u,.003,dt,16.);
  const auto right=project(y,-2.*u,-.003,dt,16.);
  check(close(left.flow,-right.flow) && close(left.rate,-right.rate),"paired trace");
  check(close(left.history,.003+dt*left.rate),"history equation");
  check(close(left.history,x.density*(left.flow-2.*u)),"history definition");
  const auto initial=project(x,2.*u,.003,0.,16.);
  check(close(initial.history,.003) && close(initial.flow,2.*u+.003/x.density),"first trace");
  const auto cold=initial_history(x,400.);
  check(close(cold,-.5/400.),"explicit cold trace");
  const double p=2.125,q=-.875;
  const auto moved=project(metric(face,a,b,12.5+q-p,0.),2.*u,.003,dt,16.);
  check(close(moved.flow-left.flow,left.mobility*(p-q)),"compact derivative");
  const auto j=mass_response(left,4.,320.);
  const auto r=mass_response(right,4.,320.);
  check(close(j.change(p,q),-r.change(q,p)),"reversed pressure row");
  const double tangent=4.*left.mobility*(p-q)+left.flow*q/(320.*320.);
  check(close(j.change(p,q),tangent),"donor density term");
  const auto t=storage(.25,4.,320.,dt);
  check(close(t.mass*dt,4.*t.volume),"row units");
  std::printf("affine_old=%.12g corrected=%.12g exact=%.12g force=ok reversal=ok history=ok\n",
              previous,trace.flow/2.,u);
}
// A stage on a uniform ring. Supplying the previous face offset must
// exactly recover the compact pressure difference on top of cell impulses.
void transient() {
  constexpr double h=.007,history=-.012,rho=2.,dx=.125,area=.3;
  const Face f{{area,0.,0.},{dx,0.,0.},.5};
  const double g1=8.,g2=-3.,dp=.75;
  const auto x=metric(f,{rho,{g1,0.,0.}},{rho,{g2,0.,0.}},dp,0.);
  const double base=.04;
  const double full=base-h*area*(g1+g2)/(2.*rho);
  const auto q=project(x,full,history,h,0.);
  const double expected=base+(history-h*area*dp/dx)/rho;
  check(close(q.flow,expected),"compact acoustic response");
  check(close(project(x,full,0.,h,0.).flow-expected,-history/rho),"history loss");
  std::printf("compact_flow=%.12g no_history_delta=%.12g m3_per_s\n",
              q.flow,-history/rho);
}
void checker() {
  // Two cells of a repeating checker. Each cell touches the other twice.
  // A symmetric pressure trace exerts zero net force. Momentum stays zero.
  constexpr double dx=.001,p0=100000.,gm=.4,amp=900.,c2=1.4*p0;
  const double h=6.982*dx/std::sqrt(c2);
  const Face pair{{1.,0.,0.},{dx,0.,0.},.5};
  double p=amp,rho=1.,e=(p0+amp)/gm;
  double residual=0.,balance=0.;
  const auto old=metric(pair,{rho,{}},{rho,{}},-2.*amp,0.);
  const auto prediction=project(old,0.,0.,h,0.);
  const double old_rho=1.-2.*h*prediction.flow/dx;
  check(old_rho<0.,"counterexample: unprojected first pass");
  // Predict the trial pressure before the first conservative update.
  // This only initializes p. The two inventories stay at the given base.
  const auto base=storage(dx,rho,std::sqrt(c2),h);
  p=base.volume*amp/(base.volume+4.*h*prediction.mobility);
  std::printf("old_first_density=%.12g predictor=%.12g Pa\n",old_rho,p);
  int solves=1;
  for(;solves<16;++solves) {
    const auto metric_now=metric(pair,{rho,{}},{2.-rho,{}},-2.*p,0.);
    const auto q=project(metric_now,0.,0.,h,0.);
    check(q.flow>0.,"donor");
    const double fm=rho*q.flow;
    const double fe=(e+p0)*q.flow;
    const double r1=1.-2.*h*fm/dx,r2=1.+2.*h*fm/dx;
    const double e1=(p0+amp)/gm-2.*h*fe/dx,e2=(p0-amp)/gm+2.*h*fe/dx;
    const double defect=gm*e1-(p0+p);
    check(r1>0. && r2>0. && e1>0. && e2>0.,"admissible");
    balance=std::max(std::abs(r1+r2-2.),std::abs(gm*(e1+e2)/p0-2.));
    residual=std::max({std::abs(defect)/p0,std::abs(e-e1)*gm/p0,std::abs(rho-r1)});
    check(close(gm*e2-(p0-p),-defect,8.e-11),"opposite EOS");
    if(residual<2.e-12) break;
    const auto s=storage(dx,rho,std::sqrt(1.4*gm*e/rho),h);
    p+=s.volume*defect/(s.volume+4.*h*q.mobility);
    rho=r1;e=e1;
  }
  check(solves<16 && balance<1.e-14,"nonlinear recovery");
  const double reference=amp/(1.+4.*6.982*6.982);
  check(std::abs(p-reference)<.01,"resolved alternating pressure");
  std::printf("checker_step=%.12g Pa linear=%.12g solves=%d EOS_and_U=%.4g inventory=%.4g\n",
              p,reference,solves,residual,balance);
}
}  // namespace
int main() {wave_window();pressure_fit();geometry();transient();checker();}
