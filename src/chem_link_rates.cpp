// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "chem_link_detail.hpp"

#ifdef HUNDUN_COAST_RUNTIME
#include <algorithm>
#include <cmath>

namespace hundun::detail {

// Temperatures are held fixed during the molar reactor solve. Cache only
// temperature-dependent factors. Third-body concentrations, reduced
// pressures and the Troe shape are recomputed on every trial composition.
bool LinkGas::prepare(double t,double rho,double p,const double* q,double* scratch) {
  if (!(t>0. && rho>0. && p>0.)) return false;
  t_=t; rho_=rho; p_=p;
  if (provider_) return provider_(int(c_.size()),t,rho,p,q,scratch,1)==0;
  const double log_t=std::log(t);
  const auto arrhenius=[&](const Rate& r) {
    return r.a*std::exp(r.b*log_t-r.e/t);
  };
  // Standard state in mol/cm^3, not the local hydrodynamic pressure.
  const double ref=std::log(1.01325e6/(8.314e7*t));
  for (std::size_t k=0;k<c_.size();++k) {
    const auto& a=equilibrium_[k].at(t);
    potential_[k]=a[6]+a[0]*(log_t-1.)-a[5]/t+
        t*(a[1]*.5+t*(a[2]/6.+t*(a[3]/12.+t*a[4]/20.)));
  }
  for (auto& r:rows_) {
    r.f=arrhenius(r.fwd);
    if (r.explicit_reverse) r.r=arrhenius(r.rev);
    else if (r.reversible) {
      double ln_k=r.degree*ref;
      for (int j=0;j<r.nr;++j) ln_k+=potential_[r.right[j]];
      for (int j=0;j<r.nf;++j) ln_k-=potential_[r.left[j]];
      r.r=r.f*std::exp(-ln_k);
    }
    if (r.fall) {
      r.ratio=arrhenius(r.low)/r.f;
      if (r.fall==4) {
        const auto& a=r.broad;
        const double center=(1.-a[0])*std::exp(-t/a[1])+a[0]*std::exp(-t/a[2])+std::exp(-a[3]/t);
        r.log_center=std::log10(std::max(1.e-300,center));
      }
    }
    if (!std::isfinite(r.f+r.r+r.ratio)) return false;
  }
  return true;
}

bool LinkGas::rates(const double* q,double* dq) {
  const int n=int(c_.size());
  if (provider_) return provider_(n,t_,rho_,p_,q,dq,0)==0;
  const double density=rho_*1.e-3; // kg/m^3 -> g/cm^3
  double total=0.;
  for (int k=0;k<n;++k) {
    // The archive uses its thermal weights to form Y, then the mechanism
    // weights to evaluate concentrations. Do not renormalize an ODE trial.
    c_[k]=q[k]*density*ratio_[k];
    total+=c_[k]; dq[k]=0.;
  }
  for (std::size_t j=0;j<bodies_.size();++j) {
    double m=total;
    for (auto [k,delta]:bodies_[j]) m+=c_[k]*delta;
    mix_[j]=m;
  }
  for (const auto& r:rows_) {
    double forward=r.f,reverse=r.r;
    for (int j=0;j<r.nf;++j) forward*=c_[r.left[j]];
    if (r.reversible) for (int j=0;j<r.nr;++j) reverse*=c_[r.right[j]];
    double net=forward-reverse;
    if (r.body>=0) {
      const double m=mix_[r.body];
      if (!r.fall) net*=m;
      else {
        const double reduced=m*r.ratio;
        net*=reduced/(1.+reduced);
        if (r.fall==4) {
          const double center=r.log_center;
          const double x=std::log10(std::max(1.e-300,reduced))-.4-.67*center;
          const double width=.75-1.27*center-.14*x;
          net*=std::exp(2.302585092994045684*center*width*width/(width*width+x*x));
        }
      }
    }
    for (int j=0;j<r.nf;++j) dq[r.left[j]]-=net;
    for (int j=0;j<r.nr;++j) dq[r.right[j]]+=net;
  }
  for (int k=0;k<n;++k) {
    dq[k]/=density;
    if (!std::isfinite(dq[k])) return false;
  }
  return true;
}

bool LinkGas::observe(const GasPoint& state,double p,const double* q,double* dq) {
  return prepare(state.t,state.rho,p,q,dq) && rates(q,dq);
}

} // namespace hundun::detail
#endif
