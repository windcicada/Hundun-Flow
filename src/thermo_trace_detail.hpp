// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "supersonic_recover_detail.hpp"

#include <algorithm>
#include <cfloat>
#include <cfenv>
#include <cmath>
#include <limits>

namespace hundun::detail {

// The normal first call evaluates h, cp and R at the centre temperature
// for the NEW trace composition. Only R enters the trace temperature.
// Skipping h and cp needs a sufficient test that the old call cannot fail.
inline bool CaloricCurve<ThermodynamicsPlan>::trace_bounds(const ThermodynamicsPlan& p) noexcept {
#if defined(__FAST_MATH__) || defined(_M_FP_FAST) || FLT_EVAL_METHOD != 0
  (void)p;
  return false;
#else
  using FP=std::numeric_limits<double>;
  const auto n=p.species_count();
  if(!FP::is_iec559 || FP::digits!=53 || !p.fingerprint() || n<3 ||
     p.kernel()!=ThermodynamicsKernel::nasa7) return false;
  // A generous exponent bound covers each intermediate of h as well as
  // its result: at most seven factors (R, coefficient and T^5), then six
  // terms. The absolute sum is below 2^900 even before the divisors.
  constexpr double cap=0x1p128;
  if(!(p.minimum_temperature_>=1./cap && p.maximum_temperature_<=cap)) return false;
  double floor=cap,scale=0.;
  // Widen through zero without nextafter(0, ...), which raises underflow.
  const auto outward=[](double x,double to) {
    return std::abs(x)<0x1p-600?std::copysign(0x1p-600,to):std::nextafter(x,to);
  };
  const auto segment=[&](const auto& a,double start,double end,double gas) {
    for(int k=0;k<=5;++k) if(!(std::abs(a[k])<=cap)) return false;
    // Bound the actual Horner evaluation, outward after both multiplication
    // and addition. Closed adjoining pieces include every switch value.
    constexpr int pieces=64;
    double l=start;
    for(int j=1;j<=pieces;++j) {
      const double u=j==pieces?end:start+(end-start)*(double(j)/pieces);
      if(!(l>0. && l<=u && u<=end)) return false;
      double low=a[4],high=low;
      for(int k=3;k>=0;--k) {
        low=outward(outward(low*(low<0.?u:l),-FP::infinity())+a[k],-FP::infinity());
        high=outward(outward(high*(high<0.?l:u),FP::infinity())+a[k],FP::infinity());
      }
      if(!(low>1.)) return false;
      const double cp=std::nextafter(gas*low,-FP::infinity());
      if(!(cp>gas)) return false;
      floor=std::min(floor,std::min(gas,cp-gas));
      scale=std::max(scale,std::nextafter(gas*high,FP::infinity()));
      l=u;
    }
    return true;
  };
  for(std::size_t j=0;j<n;++j) {
    const double gas=p.universal_gas_constant_*p.inverse_molecular_weight_[j];
    const double cut=p.temperature_switch_[j];
    if(!(gas>=1./cap && gas<=cap) ||
       !segment(p.nasa_low_[j],p.minimum_temperature_,cut,gas) ||
       !segment(p.nasa_high_[j],cut,p.maximum_temperature_,gas)) return false;
  }
  // The weights sum to one up to the ordinary composition sum and the
  // final subtraction. Allow for both affine sums, including reference,
  // subtractions, weighted products, accumulation and final conversions.
  // This also covers platforms where long double has only double precision.
  const double margin=64.*(double(n)+2.)*FP::epsilon();
  return margin<1./1024. && floor>margin*scale;
#endif
}

// Use only after trace_bounds and only for one unmodified composition.
// Match mixture_properties<false> in scalar order, balance last. One-
// and two-species plans use their original branches throughout.
inline bool CaloricCurve<ThermodynamicsPlan>::trace_sample(
    double centre,double pressure,double density,double& t,double& h,double& cp,double& r) noexcept {
  if(!(centre>plan.minimum_temperature_ && centre<plan.maximum_temperature_) ||
     !plan.composition(fractions,dependent)) return false;
  reference=plan.mixture_reference(fractions,dependent);
  const auto gas=[&](std::size_t i) {
    return plan.universal_gas_constant_*plan.inverse_molecular_weight_[i];
  };
  const auto base=gas(reference);
  long double delta{};
  for(std::size_t i=0;i<=fractions.size;++i) {
    const auto k=i==fractions.size?plan.dependent_species_:plan.independent_to_species_[i];
    const double weight=i==fractions.size?dependent:fractions.data[i];
    if(k==reference || weight==0.) continue;
    delta+=weight*(static_cast<long double>(gas(k))-base);
  }
  r=static_cast<double>(base+delta);
  if(!(r>0. && std::isfinite(r))) return false;
  t=pressure/(density*r);
  // Use precisely the original template branch at the retained temperature.
  // Do not seed gas_constant: on failure the ordinary first sample, closure
  // repair and slope contraction must all run from their original state.
  if(t==centre)
    return bool(plan.mixture_properties<false>(t,reference,fractions,dependent,h,cp,r));
  return bool(plan.mixture_properties<true>(t,reference,fractions,dependent,h,cp,r));
}

// Per convection workspace. Never hold species data or a pointer to a plan.
// Recheck the rounding mode once per gradient sweep and bind lazily at
// its first usable pair, including after a plan change or a cold restart.
class TraceHeat {
  PlanFingerprint id_{};
  bool enabled_{},nearest_{};
public:
  void prepare() noexcept { nearest_=std::fegetround()==FE_TONEAREST; }
  bool permits(const ThermodynamicsPlan& plan) noexcept {
    if(!nearest_) return false;
    if(id_!=plan.fingerprint()) {
      id_=plan.fingerprint();
      enabled_=CaloricCurve<ThermodynamicsPlan>::trace_bounds(plan);
    }
    return enabled_;
  }
};

}  // namespace hundun::detail
