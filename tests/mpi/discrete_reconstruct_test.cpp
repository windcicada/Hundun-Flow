// SPDX-License-Identifier: Apache-2.0
#include "discrete_reconstruct_detail.hpp"
#include "supersonic_metric_detail.hpp"
#include "../support/piso_fixture.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <limits>

namespace {
using namespace hundun;
using namespace hundun::detail::metric;
using Slope=std::array<Real3,7>;
using Y=std::array<double,2>;
using Packet=std::array<double,7>;
constexpr int n=3;
constexpr double eps=2.e-12;

void check(bool ok,const char* name) {
  if (!ok) {
    std::fprintf(stderr,"failed: %s\n",name);
    MPI_Abort(MPI_COMM_WORLD,1);
  }
}

GasFace state(const SupersonicGas& gas,Real3 x,Y& y,bool quadratic=false) {
  y={.15+.01*x.x-.004*x.y,.4-.015*x.x+.006*x.z};
  const double rho=.8+.023*x.x+.009*x.y-.013*x.z+(quadratic?.007*x.x*x.x:0.);
  const double p=160000.+2000.*x.x-1700.*x.y+2300.*x.z;
  const Real3 v{12.+2.*x.z,5.-x.x+.5*x.y,3.+x.y-x.z};
  double h{},cp{},r{};
  check(bool(gas.thermo().mixture_enthalpy(500.,{y.data(),2},h,cp,r)),"mixture");
  const double t=p/(rho*r);
  Y partial{};
  GasConserved u{0.,{},0.,{partial.data(),2}};
  check(bool(gas.conserve({p,t,v,{y.data(),2}},u)),"conserve");
  GasRecovery w;
  w.primitive.fractions={y.data(),2};
  check(bool(gas.recover(u,w,t)),"recover");
  return gas_face(u,w);
}

double error(const GasFace& a,const GasFace& b) {
  double worst{};
  auto compare=[&](double x,double y) {
    check(std::isfinite(x) && std::isfinite(y),"finite");
    worst=std::max(worst,std::abs(x-y)/std::max(1.,std::abs(y)));
  };
  compare(a.density,b.density); compare(a.pressure_pa,b.pressure_pa);
  compare(a.velocity.x,b.velocity.x); compare(a.velocity.y,b.velocity.y);
  compare(a.velocity.z,b.velocity.z); compare(a.temperature_k,b.temperature_k);
  compare(a.energy_density,b.energy_density); compare(a.sound_speed,b.sound_speed);
  compare(a.gamma,b.gamma);
  for (int k=0;k<2;++k) compare(a.fractions.data[k],b.fractions.data[k]);
  return worst;
}

void geometry(Block& b,int rank,bool curved,double h=1.) {
  std::fill(b.site.begin(),b.site.end(),Site::exterior);
  for (int i=0;i<=n;++i) for (int j=0;j<=n;++j) for (int k=0;k<=n;++k) {
    const double x=i+rank*n,y=rank?n-j:j,z=rank?n-k:k;
    const double a=x+x*x/16.;
    b.node[b.index(i,j,k)]=curved ? Real3{h*(a+y*z/32.),h*(y+a*z/64.),h*(z+a*y/32.)}
                                  : Real3{x,y,z};
  }
  b.each([&](int p,int,int,int) {
    Cell c;
    check(b.cell(p,c),"volume");
    b.centre[p]=c.centre;
    b.volume[p]=c.volume;
    b.wet[p]=1;
    b.site[p]=Site::local;
  });
}

// A transverse trace changes from clipped to unclipped. It must not
// switch a well-resolved streamwise slope of another species.
void target_bounds(const SupersonicGas& gas) {
  Block b({n,n,n});
  geometry(b,0,false);
  const int p=b.index(2,2,2);
  Y base{},a{.3,.2},lo{.2,.2},hi{.4,.2},south{.3,.16},north{.3,.21};
  std::vector<GasFace> v(b.wet.size(),state(gas,b.centre[p],base));
  for (auto& cell:v) cell.fractions={a.data(),2};
  v[p-1].fractions={lo.data(),2};
  v[p+1].fractions={hi.data(),2};
  v[p+b.step(2)].fractions={south.data(),2};
  v[p+b.step(3)].fractions={north.data(),2};
  Slope g{};
  std::array<TraceRange,8> bounds{};
  Y out{};
  for (double upper:{.21,.22}) {
    north[1]=upper;
    check(gas_slopes(b,p,v.data(),{g.data(),7},bounds.data()),"species bounds");
    trace_fractions(v[p],{.5,0.,0.},{g.data(),7},{out.data(),2},bounds.data(),1.);
    check(std::abs(out[0]-.35)<eps && out[1]==.2,"independent transverse trace");
    trace_fractions(v[p],{0.,.5,0.},{g.data(),7},{out.data(),2},bounds.data(),1.);
    const double dy=std::min(upper-.2,(upper-.16)*.25);
    check(std::abs(out[0]-.3)<eps && std::abs(1.-out[0]-out[1]-(.5-dy))<eps,
          "bounded dependent species");
  }
  const int corner=b.index(1,1,1);
  Y empty{0.,.2};
  v[corner].fractions={empty.data(),2};
  check(gas_slopes(b,corner,v.data(),{g.data(),7},bounds.data()),"corner bounds");
  trace_fractions(v[corner],{.5,0.,0.},{g.data(),7},{out.data(),2},bounds.data(),1.);
  check(out[0]==0.,"empty species donor");
}

void limits(const SupersonicGas& gas) {
  Block b({n,n,n});
  geometry(b,0,false);
  const int p=b.index(2,2,2),q=p+1;
  Panel f{p,q,1,{}};
  check(b.face(p,1,f.face),"target");
  Y base{},l{},r{},a{.5,.5},lo{.3,.7},hi{.7,.2};
  const auto test=state(gas,b.centre[p],base);
  std::vector<GasFace> v(b.wet.size(),test);
  Slope g{},zero{};
  // At a corner all wet neighbours are on one side. A face bounded
  // by their extrema can still export a species from an empty cell.
  const int origin=b.index(1,1,1);
  Y empty{0.,.3};
  v[origin].fractions={empty.data(),2};
  check(gas_slopes(b,origin,v.data(),{g.data(),7}),"one-sided corner");
  check(dot(g[5],g[5])==0.,"no outward species from an empty cell");
  v[origin]=test;
  v[p].density=1.1;
  v[q].density=.95;
  v[p].fractions={a.data(),2};
  v[p-1].fractions={lo.data(),2};
  v[q].fractions={hi.data(),2};
  check(gas_slopes(b,p,v.data(),{g.data(),7}),"full rank");
  check(g[0].x==0. && g[5].x==0. && g[6].x==0.,"extremum and balance species");
  v[p]=v[q]=test;
  auto pair=[&] {
    return face_pair(gas.thermo(),b,f,v.data(),{g.data(),7},{zero.data(),7},
                     {l.data(),2},{r.data(),2});
  };
  g={};
  g[1].x=2.*test.pressure_pa*(2400./test.temperature_k-1.);
  auto cut=pair();
  check(!cut.first_order && cut.left_cuts==1 && cut.cuts==1 &&
        std::abs(cut.left.temperature_k-.5*(2400.+test.temperature_k))<1.e-9,"EOS cut");
  g[0].x=-1.e5;
  auto reduced=pair();
  check(reduced.first_order && !error(reduced.left,test) && !error(reduced.right,test),
        "local reversion");
  for (int s=2;s<6;++s) b.wet[p+b.step(s)]=0;
  check(!gas_slopes(b,p,v.data(),{g.data(),7}),"rank deficient");
  const auto singular=face_pair(gas.thermo(),b,f,v.data(),{},{zero.data(),7},
                                {l.data(),2},{r.data(),2});
  check(singular.first_order && !error(singular.left,test) && !error(singular.right,test),
        "paired reversion");
  check(test.energy_density<0.,"negative formation reference");
}

// Reference each accepted side with two independent, uncached table calls.
void caloric_trace(const SupersonicGas& gas) {
  const auto& plan=gas.thermo();
  hundun::detail::TraceHeat heat;
  heat.prepare();
  const Y base{.25,.25};
  double h{},cp{},r{};
  check(bool(plan.mixture_enthalpy(512.,{base.data(),2},h,cp,r)),"trace reference");
  GasFace q{1.,512.*r,512.,{},h-512.*r,std::sqrt(cp/(cp-r)*512.*r),cp/(cp-r),
            {base.data(),2}};
  auto probe=[&](double pressure_jump,double jump,unsigned cuts,Y expected) {
    Slope g{};
    g[1].x=pressure_jump;
    g[5].x=jump;
    Y y{};
    GasFace out{};
    check(gas_trace(plan,q,{1.,0.,0.},{g.data(),7},{y.data(),2},out)==cuts &&
          y==expected,"trace attempt");
    Y cached_y{};
    GasFace cached{};
    check(gas_trace(plan,q,{1.,0.,0.},{g.data(),7},{cached_y.data(),2},cached,
                    nullptr,&heat)==cuts && !error(out,cached) && cached_y==y,
          "single temperature trace parity");
    const Span<const double> composition{y.data(),2};
    check(bool(plan.mixture_enthalpy(q.temperature_k,composition,h,cp,r)),"trace gas constant");
    const double t=out.pressure_pa/(out.density*r);
    check(bool(plan.mixture_enthalpy(t,composition,h,cp,r)),"trace hot table");
    check(out.temperature_k==t && out.gamma==cp/(cp-r) &&
          out.energy_density==out.density*(h-r*t),"trace caloric equivalence");
  };
  probe(0.,0.,0,base);                                    // identical temperature
  probe(5.*q.pressure_pa,.25,1,{.375,.25});              // hot cut changes Y and R
  probe(0.,.5+std::numeric_limits<double>::epsilon(),0,{.75,.25}); // closure repair
}

// Refine the same stretched patch about the origin. The face location
// differs from the midpoint of its two centres even on the finest grid.
double smooth(const SupersonicGas& gas,double h) {
  Block b({n,n,n});
  geometry(b,0,true,h);
  std::vector<Y> y(b.wet.size());
  std::vector<GasFace> v(y.size());
  b.each([&](int i,int,int,int){v[i]=state(gas,b.centre[i],y[i],true);});
  const int p=b.index(2,2,2),q=p+1;
  Panel f{p,q,1,{}};
  check(b.face(p,1,f.face),"smooth face");
  check(std::abs(f.face.centre.x-.5*(b.centre[p].x+b.centre[q].x))>.01*h,"stretch");
  Slope a{},c{};
  check(gas_slopes(b,p,v.data(),{a.data(),7}) && gas_slopes(b,q,v.data(),{c.data(),7}),
        "smooth slopes");
  Y l{},r{},exact{};
  auto t=face_pair(gas.thermo(),b,f,v.data(),{a.data(),7},{c.data(),7},
                   {l.data(),2},{r.data(),2});
  check(!t.first_order && !t.cuts,"smooth order");
  const double rho=state(gas,f.face.centre,exact,true).density;
  return std::max(std::abs(t.left.density-rho),std::abs(t.right.density-rho));
}

void shared(const SupersonicGas& gas,int rank) {
  Block b({n,n,n});
  geometry(b,rank,true);
  const int hole=b.index(rank?1:2,2,2);
  b.wet[hole]=0;
  b.internal.push_back({hole+1,0,17});
  Interface face;
  for (int j=1;j<=n;++j) for (int k=1;k<=n;++k)
    face.links.push_back({b.index(rank?1:n,j,k),rank?0:1,1-rank,b.index(rank?n:1,n+1-j,n+1-k)});
  face.connect(MPI_COMM_WORLD,b);
  std::vector<Y> y(b.wet.size());
  std::vector<GasFace> v(y.size());
  std::vector<Slope> g(y.size());
  std::vector<unsigned char> valid(y.size());
  Workspace centre,gradient,rates;
  b.each([&](int p,int,int,int) {
    if (b.wet[p]) v[p]=state(gas,b.centre[p],y[p]);
  });
  traces(MPI_COMM_WORLD,b,face,2,v.data(),centre);
  b.each([&](int p,int,int,int) {
    if (b.wet[p]) valid[p]=gas_slopes(b,p,v.data(),{g[p].data(),7});
  });
  halos(MPI_COMM_WORLD,b,face,22,gradient,[&](int p,double* a) {
    *a++=valid[p];
    for (const auto& u:g[p]) { *a++=u.x; *a++=u.y; *a++=u.z; }
  },[&](int p,const double* a) {
    valid[p]=*a++!=0.;
    for (auto& u:g[p]) { u={a[0],a[1],a[2]}; a+=3; }
  });
  int shared{},near{},evaluated{},reduced{},across{};
  auto slope=[&](int p) { return valid[p]?Span<const Real3>{g[p].data(),7}:Span<const Real3>{}; };
  double worst{};
  auto flux=[&](const Panel& f,double* a) {
    std::fill_n(a,7,0.);
    if (!b.wet[f.q]) return true;
    if (b.site[f.q]==Site::partition) ++shared;
    if (f.p==hole+1 || f.q==hole+1) ++near;
    ++evaluated;
    Y l{},r{},exact{};
    auto sample=state(gas,f.face.centre,exact);
    auto t=face_pair(gas.thermo(),b,f,v.data(),slope(f.p),slope(f.q),
                     {l.data(),2},{r.data(),2});
    if (!valid[f.p] || !valid[f.q]) {
      check(t.first_order && !error(t.left,v[f.p]) && !error(t.right,v[f.q]),"paired donors");
      ++reduced;
      if (b.site[f.q]==Site::partition) ++across;
    } else {
      check(!t.first_order && !t.cuts,"interior order");
      worst=std::max({worst,error(t.left,sample),error(t.right,sample)});
    }
    auto s=f.face.area;
    const double area=std::sqrt(dot(s,s));
    const Real3 d{s.x/area,s.y/area,s.z/area};
    auto evaluate=[&](Real3 normal,const GasFace& left,const GasFace& right,
                      const GasFace& cl,const GasFace& cr,double* out) {
      GasFlux z;
      z.species={out+5,2};
      check(bool(detail::gas_interface(gas,GasWave::hllc,normal,left,right,!t.first_order,cl,cr,z))
            && z.fallback==GasFallback::none,"HLLC");
      out[0]=z.mass; out[1]=z.momentum.x; out[2]=z.momentum.y;
      out[3]=z.momentum.z; out[4]=z.energy;
      for (int k=0;k<7;++k) out[k]*=area;
    };
    evaluate(d,t.left,t.right,v[f.p],v[f.q],a);
    Packet other{};
    evaluate({-d.x,-d.y,-d.z},t.right,t.left,v[f.q],v[f.p],other.data());
    for (int k=0;k<7;++k)
      check(std::abs(a[k]+other[k])<=eps*std::max(1.,std::abs(a[k])),"reverse");
    return true;
  };
  std::array<double,n*n*7> ledger{};
  int applied{};
  auto apply=[&](int p,int side,double sign,const double* a) {
    if (!b.wet[p+b.step(side)] || b.site[p+b.step(side)]!=Site::partition) return;
    int j=(p/b.stride[1])%(n+2),k=p/b.stride[2];
    if (rank) { j=n+1-j; k=n+1-k; }
    check(sign*a[0]*(rank?-1.:1.)>0.,"shared mass");
    ++applied;
    for (int i=0;i<7;++i) ledger[7*((j-1)*n+k-1)+i]+=sign*a[i];
  };
  check(sweep(MPI_COMM_WORLD,b,face,7,rates,flux,apply),"sweep");
  check(near && shared==(rank?0:n*n-1) && across==(rank?0:4) && applied==n*n-1,"one owner and two updates");
  MPI_Allreduce(MPI_IN_PLACE,ledger.data(),n*n*7,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
  for (double x:ledger) check(x==0.,"face conservation");
  MPI_Allreduce(MPI_IN_PLACE,&worst,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE,&evaluated,1,MPI_INT,MPI_SUM,MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE,&reduced,1,MPI_INT,MPI_SUM,MPI_COMM_WORLD);
  check(worst<eps && evaluated==105 && reduced==40,"affine");
  if (!rank) std::printf("faces=%d reduced=%d affine=%.9g shared=%d shared_reduced=%d components=%d imbalance=0 reverse=ok\n",
                         evaluated,reduced,worst,shared,across,shared*7);
}
}  // namespace

int main(int argc,char** argv) {
  using namespace hundun;
  MPI_Init(&argc,&argv);
  int rank{},size{};
  MPI_Comm_rank(MPI_COMM_WORLD,&rank);
  MPI_Comm_size(MPI_COMM_WORLD,&size);
  check(size==2,"two ranks");
  auto spec=test::test_thermophysical_spec();
  spec.species.assign(3,test::test_air());
  for (int i=0;i<3;++i) {
    auto& s=spec.species[i];
    s.stable_name=std::string(1,char('a'+i));
    s.molecular_weight=12.+10.*i;
    s.nasa7_low[5]=s.nasa7_high[5]=-4000.;
  }
  const TransportedScalarSpec order[]{{"a",TransportedScalarRole::species},
                                      {"b",TransportedScalarRole::species}};
  SupersonicGas gas;
  check(bool(SupersonicGas::compile(spec,{order,2},gas)),"thermo");
  limits(gas);
  target_bounds(gas);
  caloric_trace(gas);
  const double a=smooth(gas,1.),b=smooth(gas,.5),c=smooth(gas,.25);
  check(std::abs(a/b-4.)<1.e-9 && std::abs(b/c-4.)<1.e-9,"quadratic trace");
  if (!rank) std::printf("smooth=%.9g,%.9g,%.9g ratios=%.9g,%.9g\n",a,b,c,a/b,b/c);
  shared(gas,rank);
  if (!rank) std::puts("limit=ok closure=ok EOS=ok fallback=ok");
  MPI_Finalize();
}
