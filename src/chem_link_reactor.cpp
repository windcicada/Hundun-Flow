// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "chem_link_detail.hpp"

#ifdef HUNDUN_COAST_RUNTIME
#include "chem_dvode_detail.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <type_traits>

namespace hundun::detail {
extern "C" std::remove_pointer_t<JlVode::Entry> dvode_;
thread_local LinkGas* LinkGas::active_=nullptr;
namespace {
void unused_jacobian() {}  // MF=22 uses internal differences.
}

void LinkGas::rhs(int* n,double*,double* q,double* dq,double*,int*) noexcept {
  auto& gas=*active_;
  if (!gas.failed_ && gas.rates(q,dq)) return;
  gas.failed_=true;
  std::fill_n(dq,*n,0.);
}

bool LinkGas::react(double p,double h,const double* y,double dt,double* final,
                    double& heat,unsigned& steps) {
  GasPoint initial;
  if (active_ || !(dt>0.) || !ph(p,h,y,initial)) return false;
  const auto& wm=id_.molecular_weights_kg_per_kmol;
  int n=int(wm.size());
  for (int i=0;i<n;++i) start_[i]=y[i]/wm[i];
  if (!prepare(initial.t,initial.rho,p,start_.data(),trial_.data())) return false;
  steps=0;
  for (int attempt=0;attempt<2;++attempt) {
    const double atol=attempt ? 1.e-14 : GasPhase::molar_tolerance;
    std::fill(tolerance_.begin(),tolerance_.end(),atol);
    trial_=start_;
    double time=0.,relative=0.,param=0.;
    int state=1,task=1,opt=0,method=22,it=2,lr=int(work_.size()),li=int(iw_.size()),index=0;
    failed_=false;
    active_=this;
    dvode_(rhs,&n,trial_.data(),&time,&dt,&it,&relative,tolerance_.data(),&task,&state,&opt,
           work_.data(),&lr,iw_.data(),&li,unused_jacobian,&method,&param,&index);
    active_=nullptr;
    if (failed_ || state!=2 || time!=dt) {
      std::fprintf(stderr,"reactor status=%d time=%.12g dt=%.12g T=%.10g p=%.10g\n",
                   state,time,dt,initial.t,p);
      return false;
    }
    steps+=unsigned(iw_[10]);
    double repair=0.,total=0.;
    for (int i=0;i<n;++i) {
      if (!std::isfinite(trial_[i])) return false;
      repair+=std::max(-trial_[i],0.);
      final[i]=wm[i]*std::max(0.,trial_[i]);
      total+=final[i];
    }
    // Retry only the affected reactor when a trace species crosses zero
    // by more than the local molar resolution. Always start at t=0.
    if (repair>8.*GasPhase::molar_tolerance || std::abs(total-1.)>1.e-6) {
      if (!attempt) continue;
      std::fprintf(stderr,"reactor endpoint repair_kmol_kg=%.12g mass=%.12g T=%.9g\n",
                   repair,total,initial.t);
      return false;
    }
    negative_=std::max(negative_,repair);
    mass_=std::max(mass_,std::abs(total-1.));
    if (final[inert_]+1.-total>=0.) final[inert_]+=1.-total;
    else for (int i=0;i<n;++i) final[i]/=total;
    heat=0.;
    std::fill(element_sum_.begin(),element_sum_.end(),0.);
    for (int i=0;i<n;++i) {
      const double delta=(final[i]-y[i])/wm[i];
      heat-=delta*formation_[i];
      const auto ne=element_sum_.size();
      for (std::size_t j=0;j<ne;++j) element_sum_[j]+=delta*id_.element_counts[i*ne+j];
    }
    for (double amount:element_sum_) element_=std::max(element_,std::abs(amount));
    heat*=initial.rho;
    return std::isfinite(heat);
  }
  return false;
}

} // namespace hundun::detail
#endif
