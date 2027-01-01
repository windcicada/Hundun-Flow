// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "thermo_caloric_detail.hpp"
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>
#include <vector>

namespace hundun::detail {

// Independent per-species operations can be evaluated together when all
// polynomials have the same split. Keep the scalar table for every other case.
struct ProbeTable {
  static constexpr std::size_t count=7;
  static constexpr std::size_t width=count+1;
  struct Coefficients { double a[6][width]{}; };
  Coefficients low,high;
  double gas[width]{},split{};

  bool bind(const GasCaloric::Polynomial* p,double upper) noexcept {
    split=p[0].split;
    if(!(std::isfinite(split) && upper>0. && std::isfinite(upper))) return false;
    // Even a zero-weight species is evaluated. Avoid new overflowing
    // intermediates if a gas has exceptional polynomial coefficients.
    double limit=std::numeric_limits<double>::max()/64.;
    for(unsigned i=0;i<5;++i) limit/=std::max(1.,upper);
    if(!(limit>=1.)) return false;
    for(std::size_t k=0;k<count;++k) {
      if(p[k].split!=split || !(p[k].gas>0. && std::isfinite(p[k].gas))) return false;
      gas[k]=p[k].gas;
      const double bound=limit/std::max(1.,gas[k]);
      for(unsigned i=0;i<6;++i) {
        if(!(std::abs(p[k].low[i])<=bound && std::abs(p[k].high[i])<=bound)) return false;
        low.a[i][k]=p[k].low[i];
        high.a[i][k]=p[k].high[i];
      }
    }
    return true;
  }

  struct Values { double h[width],cp[width]; };
  void evaluate(double t,Values& v) const noexcept {
    const auto& a=t<=split ? low.a : high.a;
    const double t2=t*t,t3=t2*t,t4=t3*t;
    // Preserve GasCaloric::sample operation order. The final column is
    // unused padding, never a member of the mixture or its reduction.
    for(std::size_t k=0;k<width;++k) {
      v.cp[k]=gas[k]*((((a[4][k]*t+a[3][k])*t+a[2][k])*t+a[1][k])*t+a[0][k]);
      v.h[k]=gas[k]*(a[0][k]*t+a[1][k]*t2*.5+a[2][k]*t3/3.+a[3][k]*t4*.25+a[4][k]*t4*t*.2+a[5][k]);
    }
  }
};

// Private to one certified inversion. The polynomial table is in scalar
// order with the balance species last, independent of mechanism order.
struct ProbeMixture {
  static constexpr std::size_t count=ProbeTable::count;
  const GasCaloric::Polynomial* data;
  double lo,hi,dependent{};
  std::size_t reference{};
  const ProbeTable* table{};
  double minimum_temperature() const noexcept { return lo; }
  double maximum_temperature() const noexcept { return hi; }
};

template<>
struct CaloricCurve<ProbeMixture> {
  const ProbeMixture& mix;
  Span<const double> y;
  double gas{};

  Status sample(double t,double& h,double& cp,double& r) noexcept {
    // The host has separate endpoint tables. Defer a rounded endpoint,
    // failed sample or other exceptional state to its ordinary inversion.
    if(!(t>mix.lo && t<mix.hi)) return point::kInversion;
    return mix.table ? mixture<true>(t,h,cp,r) : mixture<false>(t,h,cp,r);
  }

  template<bool packed>
  Status mixture(double t,double& h,double& cp,double& r) noexcept {
    ProbeTable::Values v;
    if constexpr(packed) {
      mix.table->evaluate(t,v);
      h=v.h[mix.reference];
      cp=v.cp[mix.reference];
      r=mix.table->gas[mix.reference];
    } else GasCaloric::sample(mix.data[mix.reference],t,h,cp,r);
    // GasCaloric supplies ONLY the scalar polynomials. Match the host
    // affine accumulation, including extended precision and scalar order.
    long double dh{},dc{},dr{};
    for(std::size_t k=0;k<ProbeMixture::count;++k) {
      const double w=k+1==ProbeMixture::count ? mix.dependent : y.data[k];
      if(k==mix.reference || w==0.) continue;
      double a,b,c;
      if constexpr(packed) {
        a=v.h[k];
        b=v.cp[k];
        c=mix.table->gas[k];
      } else GasCaloric::sample(mix.data[k],t,a,b,c);
      dh+=w*(static_cast<long double>(a)-h);
      dc+=w*(static_cast<long double>(b)-cp);
      if(gas==0.) dr+=w*(static_cast<long double>(c)-r);
    }
    h=static_cast<double>(h+dh);
    cp=static_cast<double>(cp+dc);
    if(gas==0.) gas=static_cast<double>(r+dr);
    r=gas;
    return std::isfinite(h) && std::isfinite(cp) && std::isfinite(r) &&
           cp>r && r>0. ? Status{} : point::kState;
  }
};

// A sufficient interior test for a *hinted* constant-volume RHS only.
// All entries are derived from the actual scalar-ordered plan, including
// its dependent species, formation reference and admitted temperatures.
struct ReactionBracket {
  const ThermodynamicsPlan* plan{};
  PlanFingerprint identity{};
  std::vector<double> slope;
  std::vector<GasCaloric::Polynomial> probes;
  double tolerance{},base{},width{},scale{},factor{};
  std::uint32_t iterations{};
  bool enabled{};
  ProbeTable columns;
  bool packed{};

  std::size_t independent_species_count() const noexcept { return slope.size(); }
  PlanFingerprint fingerprint() const noexcept { return enabled ? identity : 0; }

  static constexpr double ceiling=std::numeric_limits<double>::max()/64.;

  void bind(const SupersonicGas& gas) noexcept {
    plan=&gas.thermo();
#if defined(__FAST_MATH__) || defined(_M_FP_FAST)
    enabled=false;
    return;
#endif
    if(std::fegetround()!=FE_TONEAREST) { enabled=false; identity=0; return; }
    if(identity==plan->fingerprint() && slope.size()==plan->independent_species_count()) return;
    enabled=false;
    probes.clear();
    packed=false;
    identity=plan->fingerprint();
    const auto n=plan->species_count();
    if(!identity || n<2 || plan->kernel()!=ThermodynamicsKernel::nasa7 ||
       !std::numeric_limits<double>::is_iec559) return;
    factor=256.*(double(n)+2.)*std::numeric_limits<double>::epsilon();
    if(!(factor<1./2048.)) return;
    try {
      std::vector<GasCaloric::Polynomial> storage;
      const auto table=GasCaloric::export_table(gas,storage);
      tolerance=table.tolerance;
      iterations=table.iterations;
      slope.resize(n-1);
      std::vector<double> y(n-1);
      width=std::numeric_limits<double>::max();
      scale=1.;
      double heat=1.,least=ceiling;
      for(std::size_t k=0;k<n;++k) {
        // A pure component is the reference. These two calls read the
        // original cached endpoint values, without a second NASA fit.
        if(k+1<n) y[k]=1.;
        const Span<const double> pure{y.data(),n-1};
        double low{},high{},cl{},ch{},r{},rh{};
        if(!plan->mixture_enthalpy(table.lower,pure,low,cl,r) ||
           !plan->mixture_enthalpy(table.upper,pure,high,ch,rh) || r!=rh) return;
        if(table.upper>1. && r>=ceiling/table.upper) return;
        heat=std::max({heat,cl,ch,r});
        least=std::min({least,r,cl-r,ch-r});
        scale=std::max({scale,std::abs(low),std::abs(high),r*table.upper});
        if(!(heat<ceiling && scale<ceiling)) return;
        const double e=low-r*table.lower;
        width=std::min(width,(high-r*table.upper)-e);
        if(k+1<n) { slope[k]=e; y[k]=0.; }
        else base=e;
      }
      if(!(least>factor*heat && width>2.*factor*scale)) return;
      for(double& v:slope) v-=base;
      if(n==ProbeMixture::count) {
        probes.swap(storage);
        packed=table.lower>0. && columns.bind(probes.data(),table.upper);
      }
      enabled=true;
    } catch(...) {
      // Failure to build an optional certificate cannot reject a cell.
      enabled=false;
    }
  }

  // For nonnegative Y, the span of the mixture interval is at least
  // min_i(e_hi[i]-e_lo[i]). Reserve 256 (n+2) eps of the largest scale
  // for the closure, change of anchor, both endpoint sums and energy noise.
  bool inside(Span<const double> y,double e,double kinetic,
              ProbeMixture* mix=nullptr) const noexcept {
    if(!enabled || !y.data || y.size!=slope.size() ||
       !(kinetic>=0. && kinetic<ceiling && std::abs(e)<ceiling)) return false;
    double lower=base,sum=0.,largest=0.;
    for(std::size_t k=0;k<y.size;++k) {
      const double value=y.data[k];
      if(!(value>=0.)) return false;
      sum+=value;
      if(!(sum<=1.)) return false;
      lower+=value*slope[k];
      if(mix && value>largest) {
        largest=value;
        mix->reference=k;
      }
    }
    const double size=std::max({scale,std::abs(e),kinetic});
    const double pad=factor*size;
    if(!(e>lower+pad && e<(lower+width)-pad)) return false;
    if(mix) {
      // Nonnegative prefix sums <= 1 already certify the host composition.
      // A tied balance species wins; otherwise take the first maximum.
      mix->table=packed && mix->data==probes.data() ? &columns : nullptr;
      mix->dependent=1.-sum;
      if(largest<=mix->dependent) mix->reference=y.size;
    }
    return true;
  }
};
} // namespace hundun::detail

namespace hundun::detail::point {
// This specialization is instantiated only by the reactor. The caller
// retains the original conserved-state conversion and closure retry.
template<>
inline Status invert<ReactionBracket>(const ReactionBracket& b,double tolerance_,
                  std::uint32_t iterations_,double energy,double kinetic,
                  Span<const double> fractions,double hint,
                  GasRecovery& out,double& r) noexcept {
  const auto& plan=*b.plan;
  ProbeMixture mix{b.probes.data(),plan.minimum_temperature(),plan.maximum_temperature()};
  const bool compact=b.probes.size()==ProbeMixture::count && fractions.size==ProbeMixture::count-1;
  if(hint>mix.lo && hint<mix.hi && b.inside(fractions,energy,kinetic,compact?&mix:nullptr)) {
    if(compact) {
      const auto trial=invert_energy<true>(mix,tolerance_,iterations_,energy,kinetic,
                                           fractions,hint,out,r);
      if(trial) return trial;
    }
    const auto status=invert_energy<true>(plan,tolerance_,iterations_,energy,kinetic,
                                          fractions,hint,out,r);
    if(status) return status;
  }
  return invert(plan,tolerance_,iterations_,energy,kinetic,fractions,hint,out,r);
}
} // namespace hundun::detail::point
