// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "pdf_shared_root_detail.hpp"
#include "pdf_shared_detail.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace hundun::detail::shared {
namespace {
constexpr double eps=std::numeric_limits<float>::epsilon();
constexpr double tol=64*std::numeric_limits<double>::epsilon();
constexpr double small_rate=1.e-12;

struct Candidates {
  double k[2]{},s[2]{};
  int n{};
  Candidates(double e,double r) {
    const double a=1.-e, c=e*r, d=1.-4.*a*c;
    if (r<0. || !std::isfinite(r) || d<0.) return;
    const double z=std::sqrt(d);
    // Rationalize the lower root close to zero.
    const double roots[]={2.*c/(1.+z),(1.+z)/(2.*a)};
    for (int i=0;i<2;++i) {
      double x=roots[i];
      if (x< -tol || x>1.+tol || (n && std::abs(x-k[0])<=tol)) continue;
      if (std::abs(a*x*x-x+c)>tol*std::max(1.,std::abs(c))) continue;
      k[n]=std::clamp(x,0.,1.);
      s[n++]=i ? z : -z;
    }
  }
};
double maximum_ratio(double e) {return e<.5 ? .25/(e*(1.-e)) : 1.;}
void saturated(Root& value,double e) {
  value.flag=high;
  value.k=std::min(1.,.5/(1.-e));
  value.s=2.*(1.-e)*value.k-1.;
}
}  // namespace

Root jet_root(const Observation& obs,const Prediction& pred) {
  const double a=obs.mean_rate,b=obs.resolved_rate,e=obs.eta;
  Root value;
  if (!std::isfinite(e) || !std::isfinite(a) || !std::isfinite(b)) return value;
  if (std::max(std::abs(a),std::abs(b))<=1.e-8) {value.flag=weak;return value;}
  if (e<=0. || e>=1.) return value;
  const double den=2.*(1.-e);
  auto hold=[&](Status flag) {
    value.flag=flag;
    const double k=(1.+pred.s)/den;
    if (pred.usable && !pred.was_held && k>=0. && k<=1.)
      value={k,pred.s,value.r,held,pred.branch,false};
    return value;
  };
  if (std::abs(b)<=1.e-8) return hold(small_denominator);
  value.r=a/b;
  if (a<0. || b<0.) return hold(invalid);
  const double d=1.-4.*e*(1.-e)*value.r;
  if (d>=0.) {
    const double z=std::sqrt(d),lo=(1.-z)/den,hi=(1.+z)/den;
    const bool l=lo>=0. && lo<=1.,h=hi>=0. && hi<=1.;
    if (l!=h) return {l ? lo : hi,l ? -z : z,value.r,unique,l ? -1 : 1,true};
    if (l && h) {
      if (d<=1.e-12) return {lo,0.,value.r,fold,pred.branch,false};
      if (pred.usable && pred.s!=0.) {
        const int sign=pred.s>0. ? 1 : -1;
        return {sign>0 ? hi : lo,sign*z,value.r,dual,sign,true};
      }
      value.flag=pending;
      return value;
    }
  }
  hold(invalid);
  if (value.flag!=held && value.r>maximum_ratio(e)) saturated(value,e);
  return value;
}

// The input pairs are consecutive antithetic fields. Combine their
// covariance before estimating a standard deviation. Time correlation
// determines eligibility, not the size of a single-step uncertainty.
bool rate_quality(Observation& obs,float* pairs,float& count,int head,bool distinct) {
  constexpr int n=SharedMix::window;
  const auto& x=obs.field;
  const double a=.5*(x[0]+x[1]), b=.5*(x[2]+x[3]);
  pairs[2*head]=float(a);
  pairs[2*head+1]=float(b);
  count=std::min(float(n),count+1.f);
  if (!std::isfinite(pairs[2*head]) || !std::isfinite(pairs[2*head+1])) return false;
  obs.quality=false;
  if (!distinct || count<n) return true;
  double mean=0.,scale=small_rate;
  std::array<double,n> signal;
  for (int i=0;i<n;++i) {
    const int j=2*((head+i+1)%n);
    const double u=pairs[j],v=pairs[j+1];
    if (!std::isfinite(u) || !std::isfinite(v)) return true;
    scale=std::max({scale,std::abs(u),std::abs(v)});
    signal[i]=.5*(u+v);
    mean+=signal[i]/n;
  }
  double variance=0.,corr=0.,diff=0.;
  for (int i=0;i<n;++i) {
    const double y=signal[i]-mean;
    variance+=y*y;
    if (i>0) corr+=y*(signal[i-1]-mean);
    diff+=i<n/2 ? y : -y;
  }
  const double floor=64.*eps*scale;
  if (variance<=floor*floor) return true;
  const double r=std::clamp(corr/variance,0.,1.);
  const double count_eff=n*(1.-r)/(1.+r);
  if (count_eff<32.) return true;
  const double rms=std::sqrt(variance/(n-1));
  if (std::abs(diff)/(n/2)>2.*rms/std::sqrt(.5*count_eff)) return true;
  obs.spread=std::max(std::abs(a-b)*.5,rms);
  obs.quality=true;
  return true;
}

Root bluff_root(const Observation& obs,const Prediction& pred) {
  const double e=obs.eta,a=obs.mean_rate,b=obs.resolved_rate;
  Root value;
  if (!std::isfinite(e) || e<0. || e>1. || !std::isfinite(a) || !std::isfinite(b)) return value;
  value.s=1.-2.*e;
  if (std::max(std::abs(a),std::abs(b))<=small_rate) {value.flag=weak;return value;}
  if (e==0.) return {1.,1.,0.,endpoint,1,true};
  if (b!=0.) value.r=a/b;
  auto hold=[&](Status flag) {
    value.flag=flag;
    if (pred.usable && !pred.was_held && std::isfinite(pred.s) && pred.branch &&
        (pred.branch<0 || e<.5)) {
      value.s=pred.branch<0 ? std::clamp(pred.s,-1.,std::min(0.,1.-2.*e)) :
                             std::clamp(pred.s,0.,1.-2.*e);
      value.k=(1.+value.s)/(2.*(1.-e));
      value.flag=held;
      value.branch=pred.branch;
    }
    return value;
  };
  if (!std::isfinite(obs.error) || obs.error<0.) return value;
  if (std::abs(b)<=std::max(small_rate,obs.error)) return hold(small_denominator);
  if (!std::isfinite(value.r)) return value;
  if (e==1.) {
    if (value.r>=0.) return {std::min(1.,value.r),-1.,value.r,endpoint,-1,true};
    return value;
  }
  if (!obs.quality) return hold(collecting);
  double low=value.r,high_value=value.r;
  for (double u:{a-1.96*obs.spread,a+1.96*obs.spread})
    for (double v:{b-obs.error,b+obs.error}) {
      low=std::min(low,u/v);
      high_value=std::max(high_value,u/v);
    }
  const Candidates mid(e,value.r),lo(e,low),hi(e,high_value);
  if (mid.n && lo.n==mid.n && hi.n==mid.n) {
    if (mid.n==1) {
      const double s=mid.s[0];
      const int branch=std::abs(s)>std::sqrt(64.*eps) ? (s>0. ? 1 : -1) : pred.branch;
      return {mid.k[0],s,value.r,std::abs(s)<=tol ? fold : unique,branch,true};
    }
    if (std::max(lo.k[0],hi.k[0])>=std::min(lo.k[1],hi.k[1])) return hold(unresolved);
    if (!pred.usable || !pred.branch) {value.flag=pending;return value;}
    const int i=pred.branch>0;
    return {mid.k[i],mid.s[i],value.r,dual,pred.branch,true};
  }
  hold(mid.n || lo.n || hi.n ? unresolved : invalid);
  if (value.flag!=held && low>maximum_ratio(e)) {
    saturated(value,e);
    value.branch=pred.branch;
  }
  return value;
}
}  // namespace hundun::detail::shared
