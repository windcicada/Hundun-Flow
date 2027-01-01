// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "discrete_gradient_detail.hpp"
#include "supersonic_face_detail.hpp"
#include "supersonic_recover_detail.hpp"
#include "thermo_trace_detail.hpp"

#include <algorithm>

namespace hundun::detail::metric {

// Bounds on physical increments. A full-stage implicit iteration needs
// continuity as a transverse jump changes sign: a nearly flat direction
// must not switch off the entire normal slope in another direction.
struct TraceRange {
  double lower{},upper{},vertex{1.};
  double apply(double x) const noexcept { return std::clamp(vertex*x,lower,upper); }
};

// Convection uses fluid neighbours only. A wall temperature, port value
// or ghost centre on the dry side is not a second observation of the gas.
struct WetFit {
  std::array<int,6> cell{};
  std::array<Real3,6> row{},offset{};
  int count{};

  bool build(const Block& b,int p) noexcept {
    count=0;
    Fit fit;
    for (int s=0;s<6;++s) {
      const int q=p+b.step(s);
      if (!b.wet[q]) continue;
      const auto d=difference(b.centre[q],b.centre[p]);
      const double h=dot(d,d);
      if (!(h>0.) || !std::isfinite(h)) return false;
      const auto x=difference(midpoint(b.quad(p,s)),b.centre[p]);
      if (!finite(x)) return false;
      cell[count]=q;
      offset[count]=x;
      row[count++]={d.x/h,d.y/h,d.z/h};
      fit.add(d,0.);
    }
    if (count<3) return false;
    for (int j=0;j<count;++j) {
      fit.rhs=row[j];
      if (!fit.solve(row[j])) return false;
    }
    return true;
  }

  // Use a single slope per cell for all wet targets. Limit at the
  // physical bilinear midpoints, including the remote interface.
  template<class Value>
  double limit(double base,Value value,Real3& g,double tolerance=0.,TraceRange* range=nullptr) const noexcept {
    double low{},high{};
    g={};
    for (int j=0;j<count;++j) {
      const double jump=value(cell[j])-base;
      low=std::min(low,jump);
      high=std::max(high,jump);
      g.x+=jump*row[j].x;
      g.y+=jump*row[j].y;
      g.z+=jump*row[j].z;
    }
    if (range) {
      *range={low,high};
      return 1.;  // bound the increment at the actual face, below
    }
    double scale=1.;
    for (int j=0;j<count;++j) {
      const double delta=dot(offset[j],g);
      if (delta>high+tolerance) scale=std::min(scale,high/delta);
      if (delta<low-tolerance) scale=std::min(scale,low/delta);
    }
    return scale;
  }
};

// Storage order: rho, p, u, v, w and the independent mass fractions.
// Centre states are already recovered. Exchange them before this call,
// then exchange gradients in global xyz and the per-cell validity bit.
// Supply an empty gradient span for any rank-deficient donor.
// The optional array has 5+ns+1 entries, ending with the implicit species.
[[nodiscard]] inline bool gas_slopes(const Block& b,int p,const GasFace* v,
                                     Span<Real3> g,TraceRange* range=nullptr) noexcept {
  const auto ns=v[p].fractions.size;
  WetFit fit;
  if (!b.wet[p] || g.size!=5+ns || !g.data || !fit.build(b,p)) return false;
  auto scale=[](Real3& a,double t) { a={t*a.x,t*a.y,t*a.z}; };
  auto scalar=[&](std::size_t k,auto value) {
    auto& a=g.data[k];
    const double t=fit.limit(value(p),value,a,0.,range?range+k:nullptr);
    scale(a,t);
  };
  scalar(0,[&](int q){return v[q].density;});
  scalar(1,[&](int q){return v[q].pressure_pa;});
  for (unsigned d=0;d<3;++d)
    scalar(2+int(d),[&](int q){return component(v[q].velocity,d);});

  // Bound all donors at vertices, including the omitted species. An
  // empty donor must not export mass even with a one-sided stencil.
  if (ns) {
    auto rest=[&](int q) {
      point::FractionSum sum;
      for (std::size_t k=0;k<ns;++k) sum.add(v[q].fractions.data[k]);
      return 1.-sum.value();
    };
    const VertexLoss loss(b,p);
    if (range) {
      Real3 closure{};
      for (std::size_t k=0;k<ns;++k) {
        const auto y=[&](int q){return v[q].fractions.data[k];};
        scalar(5+k,y);
        range[5+k].vertex=loss.factor(y(p),g.data[5+k]);
        closure=difference(closure,g.data[5+k]);
      }
      Real3 balance{};
      fit.limit(rest(p),rest,balance,0.,range+5+ns);
      range[5+ns].vertex=loss.factor(std::max(0.,rest(p)),closure);
    } else {
      Real3 closure{};
      double t=1.;
      for (std::size_t k=0;k<ns;++k) {
        auto y=[&](int q){return v[q].fractions.data[k];};
        auto& slope=g.data[5+k];
        t=std::min(t,fit.limit(y(p),y,slope));
        t=std::min(t,loss.factor(y(p),slope));
        closure=difference(closure,slope);
      }
      t=std::min(t,loss.factor(std::max(0.,rest(p)),closure));
      Real3 balance{};
      t=std::min(t,fit.limit(rest(p),rest,balance,2.*std::numeric_limits<double>::epsilon()));
      for (std::size_t k=0;k<ns;++k) scale(g.data[5+k],t);
    }
  }
  for (std::size_t k=0;k<g.size;++k) if (!finite(g.data[k])) return false;
  return true;
}

// Clip increments at this face, not on unrelated transverse faces.
// Rebalance their positive and negative sums including the omitted species.
// Only the excess side contracts, so no component can leave its local interval.
inline void trace_fractions(const GasFace& q,Real3 dx,Span<const Real3> g,Span<double> y,
                            const TraceRange* bounds,double scale) noexcept {
  double remainder{};
  point::FractionSum plus,minus;
  auto count=[&](double jump) {
    if (jump>0.) plus.add(jump);
    else minus.add(-jump);
  };
  for (std::size_t k=0;k<y.size;++k) {
    const double jump=dot(dx,g.data[5+k]);
    remainder-=jump;
    y.data[k]=bounds[5+k].apply(jump);
    count(y.data[k]);
  }
  count(bounds[5+y.size].apply(remainder));
  const double gain=plus.value(),loss=minus.value();
  const double rise=gain>loss?loss/gain:1.;
  const double fall=loss>gain?gain/loss:1.;
  for (std::size_t k=0;k<y.size;++k) {
    const double jump=y.data[k];
    y.data[k]=q.fractions.data[k]+scale*(jump>0.?rise:fall)*jump;
  }
}

// Contract all increments of one trace together. Formation energy may
// be negative. Require a state on the original mixture caloric curve.
inline unsigned gas_trace(const ThermodynamicsPlan& plan,const GasFace& q,Real3 dx,
                          Span<const Real3> g,Span<double> y,GasFace& out,
                          const TraceRange* range=nullptr,TraceHeat* heat=nullptr) noexcept {
  if (!g.data || g.size!=5+y.size || y.size!=q.fractions.size ||
      (y.size && !y.data)) return 8;
  const bool certified=heat && heat->permits(plan);
  double scale=1.;
  for (unsigned cut=0;cut<8;++cut,scale*=.5) {
    auto increment=[&](std::size_t k) {
      const double value=dot(dx,g.data[k]);
      return scale*(range?range[k].apply(value):value);
    };
    const double rho=q.density+increment(0),p=q.pressure_pa+increment(1);
    if (!(rho>0. && p>0.)) continue;
    const Real3 u{q.velocity.x+increment(2),q.velocity.y+increment(3),q.velocity.z+increment(4)};
    if (range && y.size) trace_fractions(q,dx,g,y,range,scale);
    else for (std::size_t k=0;k<y.size;++k) y.data[k]=q.fractions.data[k]+increment(5+k);
    const Span<const double> composition{y.data,y.size};
    double h{},cp{},r{},t{};
    // The face composition fixes R for both temperatures. A failed sample
    // retains no R, so a repaired composition is validated from scratch.
    CaloricCurve<ThermodynamicsPlan> curve{plan,composition};
    if (!certified || !curve.trace_sample(q.temperature_k,p,rho,t,h,cp,r)) {
      if (!curve.sample(q.temperature_k,h,cp,r) &&
          (!point::close_remainder(y) || !curve.sample(q.temperature_k,h,cp,r))) continue;
      t=p/(rho*r);
      if (t!=q.temperature_k && !curve.sample(t,h,cp,r)) continue;
    }
    if (!(cp>r && r>0.)) continue;
    const double gamma=cp/(cp-r);
    const double c=std::sqrt(gamma*p/rho);
    const double e=rho*((h-r*t)+.5*dot(u,u));
    if (!std::isfinite(e) || !(c>0.) || !std::isfinite(c)) continue;
    out={rho,p,t,u,e,c,gamma,composition};
    return cut;
  }
  return 8;
}

// Only for wet/wet panels. Scratch spans must be disjoint from each
// other and from the immutable centre states. On either side's failure
// the owner uses both original donors for this face. Do not recompute
// the opposite flux on another rank.
[[nodiscard]] inline GasTraces face_pair(const ThermodynamicsPlan& plan,const Block& b,
                                         const Panel& f,const GasFace* v,
                                         Span<const Real3> left,Span<const Real3> right,
                                         Span<double> yl,Span<double> yr,
                                         const TraceRange* a_range=nullptr,
                                         const TraceRange* c_range=nullptr,
                                         TraceHeat* heat=nullptr) noexcept {
  const auto& a=v[f.p];
  const auto& c=v[f.q];
  GasTraces out{a,c};
  const auto l=gas_trace(plan,a,difference(f.face.centre,b.centre[f.p]),left,yl,out.left,a_range,heat);
  const auto r=gas_trace(plan,c,difference(f.face.centre,b.centre[f.q]),right,yr,out.right,c_range,heat);
  if (l==8 || r==8) return {a,c,l+r,true,l};
  out.cuts=l+r;
  out.left_cuts=l;
  return out;
}

}  // namespace hundun::detail::metric
