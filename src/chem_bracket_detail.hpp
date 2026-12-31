// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "thermo_caloric_detail.hpp"
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>
#include <vector>

namespace hundun::detail {

// A sufficient interior test for a *hinted* constant-volume RHS only.
// All entries are derived from the actual scalar-ordered plan, including
// its dependent species, formation reference and admitted temperatures.
struct ReactionBracket {
  const ThermodynamicsPlan* plan{};
  PlanFingerprint identity{};
  std::vector<double> slope;
  double tolerance{},base{},width{},scale{},factor{};
  std::uint32_t iterations{};
  bool enabled{};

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
      enabled=true;
    } catch(...) {
      // Failure to build an optional certificate cannot reject a cell.
      enabled=false;
    }
  }

  // For nonnegative Y, the span of the mixture interval is at least
  // min_i(e_hi[i]-e_lo[i]). Reserve 256 (n+2) eps of the largest scale
  // for the closure, change of anchor, both endpoint sums and energy noise.
  bool inside(Span<const double> y,double e,double kinetic) const noexcept {
    if(!enabled || !y.data || y.size!=slope.size() ||
       !(kinetic>=0. && kinetic<ceiling && std::abs(e)<ceiling)) return false;
    double lower=base,sum=0.;
    for(std::size_t k=0;k<y.size;++k) {
      const double value=y.data[k];
      if(!(value>=0.)) return false;
      sum+=value;
      if(!(sum<=1.)) return false;
      lower+=value*slope[k];
    }
    const double size=std::max({scale,std::abs(e),kinetic});
    const double pad=factor*size;
    return e>lower+pad && e<(lower+width)-pad;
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
  if(hint>plan.minimum_temperature() && hint<plan.maximum_temperature() &&
     b.inside(fractions,energy,kinetic)) {
    // Validate composition again with the ordinary host curve. Its first
    // sample computes R in exactly the same order, independent of T.
    const auto status=invert_energy<true>(plan,tolerance_,iterations_,energy,kinetic,
                                          fractions,hint,out,r);
    if(status) return status;
  }
  return invert(plan,tolerance_,iterations_,energy,kinetic,fractions,hint,out,r);
}
} // namespace hundun::detail::point
