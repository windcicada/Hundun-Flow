// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Year.M: 2026.12
#include "flow_acoustic_detail.hpp"
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>

using namespace hundun::detail;
namespace {
void check(bool ok) { if (!ok) std::abort(); }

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
  const auto coarse=wave<256>(a.sound),fine=wave<512>(a.sound);
  const auto resolved=wave<1024>(a.sound),last=wave<2048>(a.sound);
  check(resolved<.65*fine && last<.65*resolved);
  check(fine<.65*coarse);
}
