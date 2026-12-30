// SPDX-License-Identifier: Apache-2.0
#include "discrete_hybrid_detail.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace {
using namespace hundun;
namespace hybrid=hundun::detail::hybrid;
constexpr double g=1.4;
struct Air {
  unsigned fingerprint() const {return 1;}
  unsigned independent_species_count() const {return 1;}
  double minimum_temperature() const {return .0001;}
  double maximum_temperature() const {return 200.;}
  bool mixture_enthalpy(double t,Span<const double>,double& h,double& cp,double& r) const {
    r=1.;cp=g/(g-1.);h=cp*t;return true;
  }
};
void check(bool ok,const char* label) {
  if(!ok){std::fprintf(stderr,"failed: %s\n",label);std::exit(1);}
}
bool near(double x,double y) {
  return std::abs(x-y)<3.e-13*std::max({1.,std::abs(x),std::abs(y)});
}
GasFace state(double rho,double p,double u,const double& f,double v=0.) {
  return {rho,p,p/rho,{u,v,0.},p/(g-1.)+.5*rho*(u*u+v*v),std::sqrt(g*p/rho),g,{&f,1}};
}
using U=std::array<double,4>;
struct Audit {
  U flux{};
  double tangent{};
  hybrid::Parts parts{};
};
Audit face(const GasFace& l,const GasFace& r,double direction,double speed,double pressure,
           bool low=false) {
  double y{};
  GasFlux f{};f.species={&y,1};
  Audit out{};
  const hybrid::Trace projected{speed,pressure,speed>=0.?l.density:r.density};
  check(bool(hybrid::flux(Air{},l,r,{direction,0.,0.},projected,low,f,out.parts)),"flux");
  out.flux={f.mass,f.momentum.x,f.energy,y};out.tangent=f.momentum.y;
  const auto& b=out.parts;
  check(b.left>=0. && b.right<=0. && near(f.mass,b.left+b.right),"mass split");
  check(near(y,b.left*l.fractions.data[0]+b.right*r.fractions.data[0]),"species split");
  check(near(f.momentum.y,b.left*l.velocity.y+b.right*r.velocity.y),"shear");
  return out;
}
void pair() {
  const double a=.9,b=.025;
  const auto contact=face(state(1.,1.,0.,a,6.),state(.25,1.,0.,b,-6.),1.,0.,1.);
  check(near(contact.parts.wave,0.) && contact.flux[0]==0. && contact.flux[3]==0. &&
        contact.flux[1]==1. && contact.flux[2]==0.,"tangential contact");
  const auto l=state(1.,1.,.32,a,.2),r=state(.7,.91,-.08,b,-.5);
  auto f=face(l,r,1.,-.05,.95),rev=face(r,l,-1.,.05,.95);
  check(f.parts.wave>0. && f.parts.wave<1.,"mixed");
  for(int k=0;k<4;++k) check(near(f.flux[k],-rev.flux[k]),"face antisymmetry");
  check(near(f.parts.power,-rev.parts.power) && near(f.parts.pressure,rev.parts.pressure),
        "mechanical orientation");
  check(f.parts.left>0. && f.parts.right<0.,"both donors");
  const double disc=std::abs(f.flux[3]-f.flux[0]*(f.flux[0]>=0.?a:b));
  check(disc>.001,"counterflow loss");
  auto spread=face(state(1.,1.,-4.,a),state(1.,1.,4.,b),1.,0.,1.);
  check(spread.parts.diffusive && near(spread.flux[0],0.) &&
         std::abs(spread.flux[3])>.1,"HLLE trace");
  // At fixed traces and weight, perturb the projected volume rate alone.
  // The unknown Riemann derivatives still belong to nonlinear residuals.
  auto changed=face(l,r,1.,-.049,.95);
  const double slope=.001*(1.-f.parts.wave);
  check(near(changed.flux[0]-f.flux[0],slope*r.density) &&
        near(changed.flux[2]-f.flux[2],slope*(r.energy_density+.95)) &&
        near(changed.parts.power-f.parts.power,slope*.95),"projected Jacobian");
  auto excess=[&](double u) {
    auto v=face(state(1.,1.,u,a),state(1.,1.,-u,a),1.,0.,1.);
    return v.flux[1]-1.;
  };
  const double ratio=excess(.002)/excess(.001);
  check(ratio>7.9 && ratio<8.1,"low Mach pressure");
  std::printf("low_M_pair_ratio=%.8g compact_response=ok\n",ratio);
  const auto up=state(1.,1.,3.,a,.4);
  auto one_way=face(up,state(.75,.85,3.,b),1.,.9,.77);
  check(near(one_way.flux[0],3.) && near(one_way.flux[1],10.) && near(one_way.parts.power,3.) &&
        near(one_way.flux[2],3.*(up.energy_density+1.)),"supersonic one pressure");
  auto emergency=face(l,r,1.,-.05,.95,true);
  check(emergency.parts.diffusive && emergency.parts.wave==1.,"whole face HLLE");
  std::printf("paired=ok weight=%.7g net_species_loss=%.9g expansion_mass=%.9g expansion_species=%.9g\n",
       f.parts.wave,disc,spread.flux[0],spread.flux[3]);
}

// A Galilean shift makes the star region supersonic while both far
// states remain subsonic. Analytic ideal-gas shock speed from Rankine-Hugoniot.
constexpr double boost=.65, origin=.375, finish=.12;
struct Exact {
  double p,u,shock,cl;
  Exact() {
    cl=std::sqrt(g);
    const auto rare=[&](double x){return 2.*cl/(g-1.)*(std::pow(x,(g-1.)/(2.*g))-1.);};
    const auto jump=[](double x){
      return (x-.1)*std::sqrt((2./(g+1.)/.125)/(x+.1*(g-1.)/(g+1.)));
    };
    double a=.1,b=1.;
    for(int i=0;i<60;++i) {
      const double m=.5*(a+b);
      if(rare(m)+jump(m)>0.) b=m;else a=m;
    }
    p=.5*(a+b);u=boost+jump(p);
    shock=boost+std::sqrt((.5*(g+1.)*p+.05*(g-1.))/.125);
  }
  double pressure(double x) const {
    const double s=(x-origin)/finish;
    if(s>shock) return .1;
    if(s>=u-cl*std::pow(p,(g-1.)/(2.*g))) return p;
    if(s<=boost-cl) return 1.;
    return std::pow(2./(g+1.)*(1.+.5*(g-1.)*(boost-s)/cl),2.*g/(g-1.));
  }
};
void tube() {
  constexpr int n=128;
  constexpr double dx=1./n;
  const Exact exact{};
  std::array<U,n> y{};
  std::array<GasFace,n> cells{};
  std::array<double,n> scalar{};
  std::array<U,n+1> f{};
  U boundary{};
  for(int i=0;i<n;++i) {
    const bool left=(i+.5)*dx<origin;
    const double rho=left?1.:.125,p=left?1.:.1;
    y[i]={rho,rho*boost,p/(g-1.)+.5*rho*boost*boost,rho*(left?.9:.025)};
  }
  const auto start=y;
  double t=0.,pmin=1.,rmin=1.,amax=0.,ymin=1.,ymax=0.;
  int steps=0,counts=0;
  for(;;) {
    double wave=0.;
    for(int i=0;i<n;++i) {
      const auto& v=y[i];
      const double u=v[1]/v[0],p=(g-1.)*(v[2]-.5*u*v[1]);
      scalar[i]=v[3]/v[0];
      check(v[0]>0. && p>0. && scalar[i]>=0. && scalar[i]<=1.,"physical trial");
      cells[i]=state(v[0],p,u,scalar[i]);
      pmin=std::min(pmin,p);rmin=std::min(rmin,v[0]);
      amax=std::max(amax,std::abs(u)/cells[i].sound_speed);
      ymin=std::min(ymin,scalar[i]);ymax=std::max(ymax,scalar[i]);
      wave=std::max(wave,std::abs(u)+cells[i].sound_speed);
    }
    if(t>=finish) break;
    const double dt=std::min(finish-t,.4*dx/wave);
    for(int j=0;j<=n;++j) {
      const auto& l=cells[std::max(j-1,0)];const auto& r=cells[std::min(j,n-1)];
      const double zi=l.density*l.sound_speed,zj=r.density*r.sound_speed;
      const double un=.5*(l.velocity.x+r.velocity.x)-(r.pressure_pa-l.pressure_pa)/(zi+zj);
      const auto v=face(l,r,1.,un,.5*(l.pressure_pa+r.pressure_pa));
      f[j]=v.flux;counts+=v.parts.diffusive;
    }
    for(int k=0;k<4;++k) {
      boundary[k]+=dt*(f[0][k]-f[n][k]);
      for(int i=0;i<n;++i) y[i][k]+=dt/dx*(f[i][k]-f[i+1][k]);
    }
    t+=dt;++steps;
  }
  double budget=0.;
  for(int k=0;k<4;++k) {
    double inv=0.;
    for(int i=0;i<n;++i) inv+=dx*(y[i][k]-start[i][k]);
    budget=std::max(budget,std::abs(inv-boundary[k]));
  }
  const double target=origin+finish*exact.shock;
  double front=0.,slope=0.,l1=0.;
  int sonic=0;
  for(int i=0;i<n;++i) {
    const auto& q=cells[i];const double pos=(i+.5)*dx;
    l1+=std::abs(q.pressure_pa-exact.pressure(pos))*dx;
    if(!i) continue;
    const auto& a=cells[i-1];
    sonic+=(q.velocity.x>q.sound_speed)!=(a.velocity.x>a.sound_speed);
    if(i*dx>origin+finish*exact.u && a.pressure_pa-q.pressure_pa>slope) {
      slope=a.pressure_pa-q.pressure_pa;front=i*dx;
    }
  }
  std::printf("shifted_Sod n=%d steps=%d exact_x=%.12g peak_x=%.12g dx_error=%.6g p_L1=%.8g "
       "max_M=%.6g sonic_crossings=%d rho_min=%.6g p_min=%.6g Y=[%.8g,%.8g] "
       "budget=%.6g hlle=%d\n",n,steps,target,front,(front-target)/dx,l1,amax,sonic,
       rmin,pmin,ymin,ymax,budget,counts);
  check(sonic==2 && amax>1. && budget<2.e-13,"transonic and budget");
  check(std::abs(front-target)<2.*dx && l1<.05,"shock position and pressure");
}
}  // namespace
int main() {pair();tube();}
