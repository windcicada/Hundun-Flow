// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Year.M: 2026.12
#include "flow_acoustic_detail.hpp"
#include "pdf_moment_detail.hpp"
#include "flow_impedance_detail.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>

using namespace hundun::detail;
namespace {
void check(bool ok) { if (!ok) std::abort(); }

void outlet_tangent() {
  constexpr double A=.003,back=100000.,rho=1.1,k=1.32;
  const double c=std::sqrt(k*back/rho);
  for(double u:{-45.,0.,75.})for(double p:{-5000.,0.,8000.}){
    const auto state=[&](double gauge){
      const double r=rho*std::pow(1.+gauge/back,1./k);
      const double a=std::sqrt(k*(back+gauge)/r);
      const double speed=u+2.*(a-c)/(k-1.);
      OutletTangent face;
      check(face.prepare(A,r,a,speed,gauge,back));
      return face;
    };
    const auto face=state(p);
    check(std::abs(face.reference.velocity-u)<1.e-10);
    check(std::abs(face.reference.weight-A*rho)<1.e-14);
    check(std::abs(face.reference.sound-c)<1.e-10);
    for(double shift:{0.,7.}){
      constexpr double dp=.1;
      const double deriv=(state(p+dp).mass(shift)-state(p-dp).mass(shift))/(2.*dp);
      check(face.valid(shift));
      check(std::abs(deriv/face.gain(shift)-1.)<1.e-8);
      if(p==0.)check(std::abs(face.mass(shift)-face.reference.mass(shift))<1.e-14);
    }
  }
}

void radiation_profile() {
  const std::array faces{
    RadiationFace::from_owner(.003,1.25,400.,80.,800.),
    RadiationFace::from_owner(.002,2.,500.,-40.,-1000.)};
  check(std::abs(faces[0].weight-.003*1.245)<1.e-15);
  check(std::abs(faces[0].velocity-78.4)<1.e-13);
  check(std::abs(faces[1].weight-.002*2.004)<1.e-15);
  check(std::abs(faces[1].velocity+39.)<1.e-13);
  const double weight=faces[0].weight+faces[1].weight;
  const double raw=faces[0].mass(0.)+faces[1].mass(0.);
  // The signed profile survives even at zero net supply. Only its
  // density-area weighted mean is prescribed, before pressure correction.
  check(raw>0.);
  const auto reverse=RadiationSupply::match(.1,.01,0.,-.2);
  check(std::abs(reverse.offset(-12.)-30.)<1.e-12);
  for(double supply:{0.,.12,.30}) {
    const auto profile=RadiationSupply::match(supply,weight,faces[0].mass(0.),faces[1].mass(0.));
    check(profile.scale>0. && profile.scale<=1. && profile.addition>=0.);
    const double first=profile.offset(faces[0].velocity);
    check(faces[0].mass(first)>0. && faces[1].mass(profile.offset(faces[1].velocity))<0.);
    double net=0.,deviation=0.;
    for(const auto& face:faces) {
      const double shift=profile.offset(face.velocity);
      const double u=face.velocity+shift,c=face.sound,rho=face.weight/face.area;
      check(face.valid(shift) && face.gain(shift)>0.);
      net+=face.mass(shift);
      deviation+=face.weight*(u-supply/weight);
      // Differentiate A*rho*u along the outgoing isentropic characteristic.
      // The symmetric perturbation cancels the quadratic rho' u' term.
      auto flux=[&](double dp) {
        return face.area*(rho+dp/(c*c))*(u+dp/(rho*c));
      };
      constexpr double dp=100.;
      check(std::abs(flux(0.)-face.mass(shift))<1.e-14);
      check(std::abs(flux(dp)-flux(-dp)-2.*dp*face.gain(shift))<1.e-14);
    }
    check(std::abs(net-supply)<1.e-14 && std::abs(deviation)<1.e-14);
    std::printf("radiation supply_kg_s=%.9g net=%.9g deviation=%.9g shift_m_s=%.9g\n",
                supply,net,deviation,first);
  }
}

// Linear, uniform, normal incidence only. Exact characteristic translation
// isolates the outlet law from bulk dispersion and the 3-D pressure solve.
void convected_pulse() {
  constexpr int n=192,source=32,probe=128;
  constexpr double area=.003,c=384.,u=128.,dx=1./256.,dt=dx/(c-u);
  static_assert((c+u)*dt==2.*dx && (c-u)*dt==dx);
  const auto face=RadiationFace::from_owner(area,1.25,c,u,0.);
  check(face.valid(0.));
  auto reflection=[&](double gain) {
    std::array<double,n+1> right{},left{};
    for(int j=0;j<=n;++j) {
      const double x=(j-source)/16.,window=std::max(0.,1.-x*x);
      right[j]=window*window;
    }
    double incident=0.,returned=0.;
    int arrival=0,echo=0;
    for(int step=1;step<=n;++step) {
      for(int j=n;j>=2;--j) right[j]=right[j-2];
      right[0]=right[1]=0.;
      for(int j=0;j<n;++j) left[j]=left[j+1];
      // p'=right+left, rho*u'= (right-left)/c and rho'=p'/c^2.
      // Solve A*(rho*u'+u*rho')=gain*p' for the incoming wave.
      const double pressure=2.*right[n]/(gain*c/area+1.-u/c);
      left[n]=pressure-right[n];
      const double sample=right[probe]+left[probe];
      check(std::isfinite(sample));
      if(step<(n-source)/2) {
        if(sample>incident) { incident=sample; arrival=step; }
      } else if(std::abs(sample)>std::abs(returned)) { returned=sample; echo=step; }
    }
    check(incident==1. && arrival==(probe-source)/2);
    if(std::abs(returned)>1.e-13) check(echo==(n-source)/2+n-probe);
    return returned/incident;
  };
  const double legacy=reflection(area/c),radiating=reflection(face.gain(0.));
  std::printf("convected pulse M=%.9g cells=%d probe=%d dt_s=%.12g R_old=%.12g R_new=%.12g\n",
              u/c,n,probe,dt,legacy,radiating);
  check(std::abs(legacy-.2)<1.e-13 && std::abs(radiating)<1.e-13);
}

// Use the production update with a boundary whose instantaneous speed
// differs from the supply. Only the pressure wave changes its reference.
void mean_outlet() {
  constexpr double C=2.e-9,M=.0015,Y=8.e-6,feed=.021;
  constexpr double dt=.01*C/Y,speed=feed/M;
  OutletMean outlet{C,M,Y,0.};
  double u{};
  check(outlet.advance(dt,speed,u) && u==speed);
  outlet.wave=Y*1000.;
  double pos{},neg{};
  check(outlet.advance(dt,u,pos));
  outlet.wave=-outlet.wave;
  check(outlet.advance(dt,u,neg));
  check(neg<u && u<pos && std::abs(pos+neg-2.*u)<1.e-13);
  // Resolve the coupled pressure response after a density change. Do
  // not prescribe mass balance at the first step or clip backflow.
  outlet.area_rho=1.25*M;
  double p=0.,worst=0.,balance=0.;
  for(int i=0;i<2800;++i) {
    const double old=p;
    p=(C*p+dt*(feed-outlet.area_rho*u))/(C+dt*Y);
    outlet.wave=Y*p;
    const double mismatch=outlet.area_rho*u+outlet.wave-feed;
    balance=std::max(balance,std::abs(C*(p-old)/dt+mismatch));
    worst=std::max(worst,std::abs(p));
    check(outlet.advance(dt,u,u));
  }
  check(worst>100. && std::abs(p)<.05 && balance<1.e-14);
  std::printf("mean outlet peak_Pa=%.9g final_Pa=%.9g residual=%.9g\n",worst,p,balance);
}

// One-dimensional linear pressure correction with a known right-running
// Gaussian solution. Rigid left end and outgoing acoustic impedance at right.
template<int N>
double wave(double c) {
  constexpr double dx=1./N;
  const double dt=.4*dx/c, k=dt/dx, b=c*k;
  std::array<double,N> p{},base{},rhs{},d{};
  std::array<double,N+1> mass{};
  auto pulse=[](double x){ return std::exp(-200.*(x-.3)*(x-.3)); };
  for(int j=0;j<N;++j)p[j]=pulse((j+.5)*dx);
  for(int j=1;j<=N;++j)mass[j]=pulse(j*dx)/c;
  double residual=0.,error=0.,ref=0.,remainder=0.;
  for(int t=1;t<=3*N;++t){
    base=p;
    mass[N]=0.;
    for(int j=0;j<N;++j){
      d[j]=1.+b*b*((j>0)+(j+1<N))+(j+1==N?b:0.);
      rhs[j]=p[j]-k*c*c*(mass[j+1]-mass[j]);
      if(j){double f=b*b/d[j-1];d[j]-=f*b*b;rhs[j]+=f*rhs[j-1];}
    }
    for(int j=N;j-->0;)p[j]=(rhs[j]+(j+1<N?b*b*p[j+1]:0.))/d[j];
    for(int j=1;j<N;++j)mass[j]-=k*(p[j]-p[j-1]);
    mass[N]=p[N-1]/c;
    for(int j=0;j<N;++j){
      residual=std::max(residual,std::abs((p[j]-base[j])/(c*c)+k*(mass[j+1]-mass[j])));
      if(t==N){
        double exact=pulse((j+.5)*dx-t*dt*c);
        error+=std::pow(p[j]-exact,2);ref+=exact*exact;
      }
      if(t==3*N)remainder=std::max(remainder,std::abs(p[j]));
    }
  }
  std::printf("pulse cells=%d relative_L2=%.9g max_balance=%.8g remaining=%.9g\n",
      N,std::sqrt(error/ref),residual,remainder);
  check(residual<1.e-17);
  if constexpr (N>=1024) check(remainder<.003);
  return std::sqrt(error/ref);
}
}
int main() {
  // At the last pressure correction an adjacent rounding boundary can
  // switch all four species samples. Never discard a resolved change,
  // the activation of a trace, or an actual zero.
  for(float low : {1.e-27f, 0.01f, 0.5f}){
    const auto high=std::nextafter(low,1.f);
    const double h=double(high)-low;
    check(moment_target(low+.75*h,low)==low);
    check(moment_target(low+.25*h,high)==high);
    check(moment_target(high,low)==high && moment_target(low,high)==low);
    check(moment_target(high+h,low)==high+h);
    check(moment_target(0.,low)==0.f && moment_target(low,0.f)==low);
  }
  // Isobaric mixing with constant cp and gas constant. A mass correction
  // carries the donor's specific volume. Re-evaluate the storage residual
  // independently, including the changing mass in the mixture denominator.
  for(double donor : {360.,900.,1800.}){
    const double resident=900., inlet=.16;
    auto temp=[&](double dm){return (resident+dm*donor)/(1.+dm);};
    const double trial=temp(inlet);
    auto residual=[&](double dm){return 1.+dm-(1.+inlet)*trial/temp(dm);};
    const double h=1.e-5;
    const double slope=(residual(inlet+h)-residual(inlet-h))/(2.*h);
    check(std::abs(slope-material_gain(donor,trial))<2.e-9);
    check(material_gain(resident,resident)==1.);
  }
  // Four equal-mass realizations. Subtraction from the largest leaves
  // only a few double ulps. A floating active count used to cycle 3,2,3.
  {
    constexpr float top=0x1.8p-8f, ulp=0x1p-60f;
    MomentCell::Moles mw{};
    mw.fill(1.);
    MomentCell::Ensemble q{};
    MomentCell::Scalar mean{};
    mean[0]=top/4;
    q[0][0]=4*ulp; q[1][0]=top; q[3][0]=3*ulp;
    check(match_moment(mean,q,mw,6,false));
    check(q[1][0]==top && q[2][0]==0.f);
    check(std::abs(q[0][0]/ulp-5./3.)<1.e-6 && std::abs(q[3][0]/ulp-2./3.)<1.e-6);
    for(const auto& x:q) check(x[0]>=0.f && x[6]>=0.f && x[0]+x[6]==1.f);
  }
  mean_outlet();
  radiation_profile();
  outlet_tangent();
  convected_pulse();
  PdfRecovery<1,4> model{};
  model.gas_constant=8314.;model.minimum_temperature=100.;
  auto& row=model.table[0];
  row.split=1000.;row.high=row.low={3.5,0.,0.,0.,0.,-2300.};
  std::array<std::array<double,2>,4> f{};
  constexpr double p=101325.,R=8314./29.,cp=3.5*R;
  for(int i=0;i<4;++i) f[i]={1./29.,cp*(300.+100.*i)-2300.*R};
  AcousticState<4> a{},z{},r{},l{};
  check(acoustic_state(model,f,p,0.,0.,0.,a));
  check(std::abs(a.sound-std::sqrt(1.4*R*450.))<1.e-9);
  check(acoustic_state(model,f,p,0.,500.,-50.,z));
  check(acoustic_state(model,f,p,0.,500.1,-50.,r));
  check(acoustic_state(model,f,p,0.,499.9,-50.,l));
  const double error=std::abs((r.density-l.density)/(.2*z.drhodp)-1.);
  check(error<1.e-8 && std::abs(z.energy_error)<1.e-7 && std::abs(z.mass_error)<1.e-14);
  const double heat=450./a.density;
  check(std::abs(heat-z.work)<1.e-9);
  // Projected total work depends on the same old-pressure harmonic
  // density as the separate pre-work evaluation, including the tangent.
  AcousticState<4> staged{},fused{};
  const double end_density=1.06*a.old_density, factor=a.old_density/end_density;
  check(acoustic_state(model,f,p,0.,500.,factor*470.-500.,staged,factor));
  check(acoustic_state(model,f,p,0.,500.,0.,fused,1.,[&](double rho,double& increment) {
    increment=(rho/end_density)*470.-500.;
    return rho/end_density;
  }));
  check(fused.h==staged.h && fused.rho==staged.rho && fused.t==staged.t);
  check(fused.drhodp==staged.drhodp && fused.work==staged.work);
  std::printf("EOS c=%.12g rho=%.12g derivative_error=%.8g work=%.9g err_h=%.9g\n",
     a.sound,a.density,error,z.work,z.energy_error);
  // A small expansive impulse can carry a cold realization below an old
  // archive floor. Keep its enthalpy and use the actual gas table limits.
  auto cold=f;
  auto table=model;
  table.minimum_temperature=200.;
  table.maximum_temperature=6000.;
  table.table_only=true;
  cold[0][1]=cp*273.15-2300.*R;
  double density{},temperature{};
  check(table.invert(cold[0],p,density,temperature));
  AcousticState<4> trial{};
  check(acoustic_state(table,cold,p,0.,0.,-310.,trial));
  check(trial.t[0]<273.15 && trial.t[0]>table.minimum_temperature);
  check(std::abs(trial.h[0]-cold[0][1]+310./density)<1.e-7);
  check(std::abs(trial.energy_error)<1.e-7);
  cold[0][1]=cp*199.-2300.*R;
  check(!table.invert(cold[0],p,density,temperature));
  check(!acoustic_state(table,cold,p,0.,0.,0.,trial));
  // Cross the cold knot in both directions using the same cached EOS.
  // A sloping heat capacity would reveal reuse of the wrong branch.
  table.table[0].low[1]=.002;
  constexpr double edge=273.15f;
  check(table.cold.set(table.table,0,edge));
  const double h0=R*(3.5*edge+.001*edge*edge-2300.);
  const double cp0=R*(3.5+.002*edge);
  cold[0][1]=h0-3.*cp0;
  const auto saved=cold[0];
  check(table.invert(cold[0],p,density,temperature));
  check(std::abs(temperature-(edge-3.))<1.e-8 && cold[0]==saved);
  acoustic::Mixture mix(table,cold[0]);
  double t=300.,capacity{},delta{};
  check(mix.prepare() && mix.invert(cold[0][1],t,capacity,delta));
  check(std::abs(t-temperature)<1.e-8 && std::abs(capacity-cp0)<1.e-9);
  check(mix.invert(R*(3.5*300.+90.-2300.),t,capacity,delta));
  check(std::abs(t-300.)<1.e-8 && std::abs(capacity-4.1*R)<1.e-9);
  std::printf("enthalpy recovery cold_K=%.10g warm_K=%.10g cp=%.10g\n",temperature,t,capacity);
  {
    using Bound=PdfEnthalpy<1,4>;
    const Bound bound(table);
    PdfRecovery<1,4>::Ensemble q{};
    const double lo=(h0+(table.minimum_temperature-edge)*cp0);
    double tail[4]{-.01,.02,0.,-.002};
    for (auto& x:q) x={float(1./29.),float(lo+5000.)};
    Bound::Transfer budget{};
    const auto original=q;
    check(bound.project(q,tail,budget) && q==original && budget.receivers==0);
    q[0][1]=float(lo-1000.);
    q[1][1]=float(lo+5.);
    q[3][1]=float(lo+9000.);
    const auto saved_q=q;
    check(bound.project(q,tail,budget));
    check(budget.receivers==1 && budget.gained>249. && budget.gained<251.);
    check(std::abs(budget.defect)<1.e-8 && budget.change<0.);
    std::printf("enthalpy redistribution gained_J_kg=%.9g net_J_kg=%.9g receivers=%u\n",
                budget.gained,budget.defect,budget.receivers);
    for (int i=0;i<4;++i) {
      check(q[i][0]==saved_q[i][0]);
      check(table.invert(q[i],p,density,temperature));
      std::array<double,2> whole={double(q[i][0]),q[i][1]+tail[i]};
      check(table.invert(whole,p,density,temperature));
    }
    const auto done=q;
    check(bound.project(q,tail,budget) && q==done && !budget.receivers);
    for (auto& x:q) x[1]=float(lo-5000.);
    const auto infeasible=q;
    check(!bound.project(q,tail,budget) && q==infeasible);
  }
  // One cold realization crosses the NASA range during expansion.
  // Hold total enthalpy fixed while changing the pressure derivative
  // of the free donors. Vary cp so that an uncorrected tangent fails.
  {
    auto work=f;
    for(int i=0;i<4;++i){
      const double t=i ? 350.+100.*i : 200.06;
      work[i][1]=t<edge ? h0+(t-edge)*cp0 : R*(3.5*t+.001*t*t-2300.);
    }
    AcousticState<4> base{},value{},left{},right{};
    check(acoustic_state(table,work,p,0.,0.,0.,base));
    check(!acoustic_state(table,work,p,0.,-300.,0.,value));
    PdfEnthalpy<1,4>::Transfer change{};
    auto solve=[&](double dp,AcousticState<4>& s) {
      return acoustic_state(table,work,p,0.,dp,0.,s,1.,nullptr,&change);
    };
    check(solve(-300.,value));
    check(change.receivers==1 && change.gained>0. && change.change<0.);
    check(value.t[0]>=200. && value.t[0]<200.001);
    double total=0.;
    for(int i=0;i<4;++i)total+=.25*(value.h[i]-work[i][1]);
    check(std::abs(total+300./base.density)<1.e-8 && std::abs(change.defect)<1.e-8);
    check(solve(-300.25,left) && solve(-299.75,right));
    const double err=std::abs((right.density-left.density)/(.5*value.drhodp)-1.);
    check(err<1.e-8);
    std::printf("constrained expansion derivative_error=%.10g energy_J_kg=%.10g\n",
                err,total+300./base.density);
    const auto projected=[](double,double& adv){adv=0.;return 1.;};
    check(acoustic_state(table,work,p,0.,-300.,0.,right,1.,projected,&change));
    check(value.h==right.h && value.drhodp==right.drhodp);
    for(int i=1;i<4;++i)work[i]=work[0];
    check(!solve(-300.,value));
  }
  const auto coarse=wave<256>(a.sound),fine=wave<512>(a.sound);
  const auto resolved=wave<1024>(a.sound),last=wave<2048>(a.sound);
  check(resolved<.65*fine && last<.65*resolved);
  check(fine<.65*coarse);
}
