// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include "pdf_shared_root_detail.hpp"
#include "pdf_shared_detail.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace hundun::detail::shared {

// Single workspace per rank. The observer samples the instantaneous
// chemical RHS at five states without advancing the actual reactor.
struct Observer {
  SharedMix& mix;
  const std::vector<double>& w;
  int ns,nc;
  std::vector<double> q,y,dq;
  bool defined{};
  double denom{};
  static constexpr double eps=std::numeric_limits<float>::epsilon();

  explicit Observer(SharedMix& model)
      : mix(model),w(mix.phase.identity().molecular_weights_kg_per_kmol),
        ns(int(w.size())),nc(ns+1),q(5*nc),y(ns),dq(ns) {}

  // Derive both the scalar direction and the consumed-species mask
  // from the same two-stream reference at the *mean* composition.
  bool reference(double& eta) {
    const double total=std::accumulate(q.begin(),q.begin()+ns,0.);
    if (!(total>0.)) return false;
    if (!mix.paired()) {
      eta=(q[mix.fuel]+q[mix.oxygen])/total;
      return true;
    }
    double z=mix.offset;
    for (int k=0;k<ns;++k) z+=q[k]*mix.z[k];
    double extent=std::numeric_limits<double>::infinity();
    for (int k=0;k<ns;++k) {
      y[k]=z*mix.rich[k]+(1.-z)*mix.lean[k];
      if (!(y[k]>=0.)) return false;
      if (mix.reaction[k]<0.) extent=std::min(extent,y[k]/w[k]/(-mix.reaction[k]));
    }
    if (!(extent>0.) || !std::isfinite(extent)) return false;
    double u=0.,b=0.,used=0.;
    denom=0.;
    bool found=false;
    for (int k=0;k<ns;++k) {
      double dy=extent*mix.reaction[k]*w[k];
      if (dy< -mix.consumed) {
        used+=q[k];
        found=true;
      }
      denom+=mix.weights[k]*dy;
      u+=std::abs(mix.weights[k]*y[k]);
      b+=std::abs(mix.weights[k]*(y[k]+dy));
    }
    if (!found || std::abs(denom)<=64.*std::numeric_limits<double>::epsilon()*std::max(u,b))
      return false;
    eta=used/total;
    return true;
  }

  double source() const {
    if (!mix.paired()) return -dq[mix.fuel]*mix.basis;
    double net=0.;
    for (int k=0;k<ns;++k) net+=mix.weights[k]*w[k]*dq[k];
    return net/denom;
  }

  bool sample(Observation& obs,const float* x,int pitch,double p) {
    for (int k=0;k<nc;++k) {
      double total=0.;
      for (int i=1;i<=4;++i) {
        double v=x[(i*nc+k)*pitch];
        if (!std::isfinite(v) || (k<ns && v<0.)) return false;
        total+=v;
        q[i*nc+k]=v;
      }
      q[k]=total*.25;
    }
    defined=reference(obs.eta);
    if (!defined) return mix.paired();
    for (int i=0;i<=4;++i) {
      const auto* c=q.data()+i*nc;
      for (int k=0;k<ns;++k) y[k]=c[k]*w[k];
      GasPoint point;
      if (!mix.phase.ph(p,c[ns],y.data(),point) ||
          !mix.phase.observe(point,p,c,dq.data())) return false;
      double rate=source();
      if (!std::isfinite(rate)) return false;
      if (i) {
        obs.field[i-1]=rate;
        obs.mean_rate+=.25*rate;
      } else {
        obs.resolved_rate=rate;
        if (mix.bluff()) {
          obs.error=std::max(1.e-12,32.*eps*std::abs(rate));
          for (double step:{-.01,.01}) {
            GasPoint perturbed=point;
            perturbed.t+=step;
            perturbed.rho*=point.t/perturbed.t;
            if (!mix.phase.observe(perturbed,p,c,dq.data())) return false;
            obs.error=std::max(obs.error,std::abs(rate-source()));
          }
        }
      }
    }
    return true;
  }
  bool distinct() const {
    for (int k=0;k<nc;++k) {
      const double x=q[nc+k],u=q[2*nc+k],y=q[3*nc+k],v=q[4*nc+k];
      const double scale=std::max({1.e-30,std::abs(x),std::abs(y),std::abs(u),std::abs(v)});
      if (std::max(std::abs(x-y),std::abs(u-v))>64.*eps*scale) return true;
    }
    return false;
  }
};

}  // namespace hundun::detail::shared
