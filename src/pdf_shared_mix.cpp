// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "pdf_shared_filter_detail.hpp"
#include "pdf_shared_observe_detail.hpp"
#include <cstdio>

namespace hundun::detail {
namespace shared {
namespace {

// Constrain the transported amounts, then use the inert remainder
// for the four physical states only. The auxiliary still carries its
// own transport and subsequently receives the ensemble reaction delta.
bool bound(CoastBlock& a,const Observer& observer,double& worst) {
  const int n=a.n,ns=observer.ns,nc=observer.nc;
  const auto& w=observer.w;
  const int inert=int(observer.mix.phase.closure());
  auto* f=a.f("f")+a.pdf.flow*n;
  bool ok=true;
  a.each([&](int p,int,int,int) {
    for (int j=0;j<=4;++j) {
      auto* x=f+p+j*nc*n;
      double sum=0.;
      for (int k=0;k<ns;++k) {
        float& c=x[k*n];
        if (!std::isfinite(c)) {ok=false;return;}
        if (c<0.f) {worst=std::max(worst,-w[k]*c);c=0.f;}
        sum+=c*w[k];
      }
      if (sum>1.) {
        worst=std::max(worst,sum-1.);
        for (int k=0;k<ns;++k) x[k*n]=float(x[k*n]/sum);
      }
      if (j) {
        double left=1.;
        for (int k=0;k<ns;++k) if (k!=inert) left-=w[k]*x[k*n];
        if (left< -Observer::eps) {ok=false;return;}
        x[inert*n]=float(std::max(0.,left)/w[inert]);
      }
    }
  });
  return a.minimum(ok ? 1.f : 0.f)>0.f;
}

struct History {
  Filter& filter;
  bool bluff;
  int n;
  double dt;
  const float* velocity;
  float *prior,*s,*eta,*ratio,*valid,*branch,*status;
  History(Filter& op,bool body)
      : filter(op),bluff(body),n(op.n),dt(op.a.dt),velocity(op.a.f("f")),
        prior(op.a.f("mix_history")),s(op.complete+n),eta(s+n),ratio(eta+n),
        valid(ratio+n),branch(valid+n),status(op.a.f("tcr_view")) {
    std::fill_n(s,5*n,0.f);
    filter.halo(prior,body ? 12 : 13);
  }

  Prediction predict(int p) const {
    const float* sign=prior+(bluff ? 4 : 12)*n;
    const float* flag=prior+(bluff ? 3 : 4)*n;
    auto donor=[&](int i) {
      if (bluff) return prior[11*n+i]>0.f;
      return flag[i]==unique || flag[i]==dual || flag[i]==fold || flag[i]==held;
    };
    bool ok=donor(p) && sign[p]!=0.f;
    for (int d:filter.grid.stride) for (int i:{p-d,p+d})
      ok=ok && donor(i) && sign[i]*sign[p]>0.f;
    double pred=prior[p]-dt*filter.convection(p,velocity,prior);
    if (bluff) {
      ok=ok && filter.complete[p]>0.f;
      if (prior[7*n+p]>0.f) {
        ok=ok && prior[9*n+p]>0.f;
        pred+=dt*prior[6*n+p];
      }
    } else {
      if (ok && flag[p]==fold) pred=sign[p]*1.e-12;
      ok=ok && pred*sign[p]>0.;
    }
    return {pred,int(sign[p]),ok,flag[p]==held};
  }

  bool put(int p,const Observation& obs,const Root& root) {
    if (!std::isfinite(float(root.r)) || !std::isfinite(root.s) || !std::isfinite(obs.eta) ||
        !(root.k>=0. && root.k<=1.)) return false;
    s[p]=float(root.s);
    eta[p]=float(obs.eta);
    ratio[p]=(bluff && !root.valid) ? 0.f : float(root.r);
    valid[p]=float(root.valid);
    branch[p]=float(root.branch);
    status[p]=float(root.flag);
    status[n+p]=eta[p];
    status[2*n+p]=float(root.r);
    return true;
  }

  bool commit() {
    filter.halo(s,5);
    bool ok=true;
    filter.a.each([&](int p,int,int,int) {
      const double x=s[p],e=eta[p],r=ratio[p];
      bool use=valid[p]>0.f;
      if (bluff) use=use && prior[5*n+p]>0.f && filter.complete[p]>0.f &&
          std::abs(x)>std::sqrt(64.*Observer::eps) && prior[4*n+p]*branch[p]>0.f;
      else use=use && prior[5*n+p]>=2.f && std::abs(x)>1.e-4;
      const auto* sign=bluff ? branch : s;
      for (int d:filter.grid.stride) for (int i:{p-d,p+d})
        use=use && valid[i]>0.f && sign[p]*sign[i]>0.f;
      const double adv=-filter.convection(p,velocity,s);
      double ds=0.;
      if (use) {
        const double de=(e-prior[n+p])/dt+filter.convection(p,velocity,eta);
        const double dr=(r-prior[2*n+p])/dt+filter.convection(p,velocity,ratio);
        ds=-2.*((1.-2.*e)*r*de+e*(1.-e)*dr)/x;
      }
      if (!std::isfinite(float(adv)) || !std::isfinite(float(ds))) {ok=false;return;}
      auto old=[&](int j)->float&{return prior[j*n+p];};
      old(0)=s[p];old(1)=eta[p];old(2)=ratio[p];
      if (bluff) {
        old(3)=status[p];old(4)=branch[p];old(5)=valid[p];
        old(6)=float(ds);old(7)=float(use);
        old(8)=float(x+dt*(adv+ds));
        old(9)=float(use && std::abs(dt*ds)<=std::abs(x));
        old(10)=float(x+dt*adv);
        old(11)=float(valid[p]>0.f || status[p]==held || status[p]==fold);
      } else {
        const double rhs=use ? ds+adv : 0.,limit=.25*std::abs(x);
        old(6)=float(x+dt*adv);
        old(7)=float(x+dt*rhs);
        old(8)=float(x+dt*rhs+.5*dt*(rhs-old(3)));
        old(9)=float(x+std::clamp(dt*rhs,-limit,limit));
        old(10)=float(use && old(11)>0.f);
        old(11)=float(use);
        old(3)=float(rhs);
        old(4)=status[p];
        old(5)=valid[p]>0.f ? old(5)+1.f : 0.f;
        old(12)=branch[p];
      }
    });
    return filter.a.minimum(ok ? 1.f : 0.f)>0.f;
  }
};

// All species and h see the same relaxation, so their four-field
// arithmetic means must be invariant up to transport-storage precision.
bool relax(const Observer& obs,float* f,int n,double factor,double* peaks,double* totals) {
  double mass[4]{};
  for (int k=0;k<obs.nc;++k) {
    const double mean=obs.q[k];
    double scale=1.e-30,recovered=0.;
    for (int j=1;j<=4;++j) {
      const int index=k+j*obs.nc;
      const double x=obs.q[index];
      const float y=float(factor*x+(1.-factor)*mean);
      if (!std::isfinite(y)) return false;
      f[index*n]=y;
      recovered+=.25*y;
      scale=std::max(scale,std::abs(x));
      if (k<obs.ns) mass[j-1]+=obs.w[k]*(y-x);
      if (k==obs.mix.fuel) {
        totals[0]+=(x-mean)*(x-mean);
        totals[1]+=(y-mean)*(y-mean);
      }
    }
    peaks[0]=std::max(peaks[0],std::abs(recovered-mean)/scale);
  }
  for (double x:mass) peaks[1]=std::max(peaks[1],std::abs(x));
  return peaks[0]<=8.*Observer::eps && peaks[1]<=16.*Observer::eps;
}
}  // namespace
}  // namespace shared

bool SharedMix::apply(CoastBlock& a) {
  const int step=*a.i("istep"),n=a.n;
  if (step!=*a.i("last_mix")+1 || a.dt!=control.dt) return false;
  shared::Observer observer(*this);
  double maxima[3]{},totals[2]{};
  if (!shared::bound(a,observer,maxima[2])) return false;
  shared::Filter filter(a,*this);
  const int fitted=filter.compute(*this);
  shared::History history(filter,bluff());
  auto* f=a.f("f")+a.pdf.flow*n;
  const auto *p=a.f("p"),*rho=a.f("rho"),*vol=a.f("ajc");
  const auto *mu=a.f("visc"),*eddy=a.f("gam_sgs");
  float* kappa=a.f("tcr_kappa");
  float* pairs=bluff() ? a.f("rate_history") : nullptr;
  float* count=bluff() ? a.f("rate_count") : nullptr;
  const int head=(step-control.first)%window;
  long long counts[18]{};
  counts[0]=fitted;
  bool ok=true;
  a.each([&](int cell,int,int,int) {
    if (!ok) return;
    auto fail=[&](const char* where) {
      std::fprintf(stderr,"shared rank=%d cell=%d step=%d %s p=%g rho=%g\n",
                   a.rank,cell,step,where,p[cell],rho[cell]);
      ok=false;
    };
    shared::Observation sample;
    if (!observer.sample(sample,f+cell,n,p[cell])) return fail("observation");
    const auto pred=history.predict(cell);
    shared::Root result;
    if (!observer.defined) ++counts[13];
    else if (bluff()) {
      if (!shared::rate_quality(sample,pairs+cell*2*window,count[cell],head,
                                observer.distinct())) return fail("rate history");
      result=shared::bluff_root(sample,pred);
    } else result=shared::jet_root(sample,pred);
    if (!history.put(cell,sample,result)) return fail("root state");
    ++counts[result.flag];
    counts[14]+=int(result.valid);
    counts[15]+=int(filter.complete[cell]);
    ++counts[16];
    counts[17]+=int(pred.usable);
    const double frequency=control.tcr ? filter.cd[cell]*std::cbrt(result.k) : 2.;
    kappa[cell]=control.tcr ? float(result.k) : 1.f;
    const double g=frequency*(double(mu[cell])+eddy[cell])/
                   (.7*rho[cell]*std::pow(std::abs(double(vol[cell])),2./3.));
    if (!(g>=0. && std::isfinite(g))) return fail("mixing frequency");
    if (!shared::relax(observer,f+cell,n,1./(1.+.5*a.dt*g),maxima,totals))
      return fail("mixing balance");
  });
  if (a.minimum(ok ? 1.f : 0.f)<=0.f || !history.commit()) return false;
  *a.i("last_mix")=step;
  MPI_Allreduce(MPI_IN_PLACE,counts,18,MPI_LONG_LONG,MPI_SUM,a.comm);
  MPI_Allreduce(MPI_IN_PLACE,maxima,3,MPI_DOUBLE,MPI_MAX,a.comm);
  MPI_Allreduce(MPI_IN_PLACE,totals,2,MPI_DOUBLE,MPI_SUM,a.comm);
  if (!a.rank) {
    std::printf("SHARED step=%d cells=%lld mask=%lld dynamic=%lld defined_roots=%lld "
                "no_reference=%lld donors=%lld mean_error=%.6g mass_error=%.6g bound=%.6g "
                "fuel_variance_ratio=%.10g states=",step,counts[16],counts[15],counts[0],
                counts[14],counts[13],counts[17],maxima[0],maxima[1],maxima[2],
                totals[0]>0. ? totals[1]/totals[0] : 1.);
    for (int i=1;i<=12;++i) std::printf("%s%lld",i==1 ? "" : ",",counts[i]);
    std::puts("");
  }
  return true;
}
}  // namespace hundun::detail
