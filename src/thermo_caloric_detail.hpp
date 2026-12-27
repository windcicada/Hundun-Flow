// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "supersonic_recover_detail.hpp"

namespace hundun::detail {

// Evaluate the compiled plan in scalar order. The dependent component is
// last. Do not derive offsets or temperature limits from a fuel name.
struct GasCaloric {
  struct Polynomial {
    double gas,split,low[7],high[7];
  };
  const Polynomial* data{};
  std::size_t count{};
  double lower{},upper{},tolerance{};
  std::uint32_t iterations{};
  PlanFingerprint id{};
  Span<const double> switches{};
  HUNDUN_POINT Span<const double> temperature_breaks() const { return switches; }

  static GasCaloric export_table(const SupersonicGas& gas,std::vector<Polynomial>& out) {
    const auto& t=gas.thermo_;
    const auto n=t.independent_species_count();
    out.resize(n+1);
    for(std::size_t k=0;k<=n;++k) {
      const auto j=k<n?t.independent_to_species_[k]:t.dependent_species_;
      auto& entry=out[k];
      entry.gas=t.universal_gas_constant_*t.inverse_molecular_weight_[j];
      entry.split=t.temperature_switch_[j];
      std::copy_n(t.nasa_low_[j].data(),7,entry.low);
      std::copy_n(t.nasa_high_[j].data(),7,entry.high);
    }
    return {out.data(),n,t.minimum_temperature(),t.maximum_temperature(),
            gas.tolerance_,gas.iterations_,t.fingerprint()};
  }

  HUNDUN_POINT std::size_t independent_species_count() const { return count; }
  HUNDUN_POINT PlanFingerprint fingerprint() const { return id; }
  HUNDUN_POINT double minimum_temperature() const { return lower; }
  HUNDUN_POINT double maximum_temperature() const { return upper; }

  HUNDUN_POINT static void sample(const Polynomial& s,double t,
                                 double& h,double& cp,double& r) {
    const double* a=t<=s.split?s.low:s.high;
    const double t2=t*t,t3=t2*t,t4=t3*t;
    r=s.gas;
    cp=r*((((a[4]*t+a[3])*t+a[2])*t+a[1])*t+a[0]);
    h=r*(a[0]*t+a[1]*t2*.5+a[2]*t3/3.+a[3]*t4*.25+a[4]*t4*t*.2+a[5]);
  }

  HUNDUN_POINT Status mixture_enthalpy(double t,Span<const double> y,
                                       double& h,double& cp,double& r) const {
    constexpr Status invalid{StatusCode::numerical_failure,891U};
    if(y.size!=count || !(t>=lower && t<=upper)) return invalid;
    double sum{};
    for(std::size_t k=0;k<count;++k) {
      if(!(y.data[k]>=0. && y.data[k]<=1.)) return invalid;
      sum+=y.data[k];
    }
    if(sum>1.) return invalid;
    std::size_t anchor=count;
    double maximum=1.-sum;
    for(std::size_t k=0;k<count;++k)
      if(y.data[k]>maximum) {maximum=y.data[k];anchor=k;}
    sample(data[anchor],t,h,cp,r);
    double dh{},dc{},dr{};
    for(std::size_t k=0;k<=count;++k) {
      const double w=k==count?1.-sum:y.data[k];
      if(!w || k==anchor) continue;
      double a,b,c;
      sample(data[k],t,a,b,c);
      dh+=w*(a-h);
      dc+=w*(b-cp);
      dr+=w*(c-r);
    }
    h+=dh;
    cp+=dc;
    r+=dr;
    return point::finite_value(h) && point::finite_value(cp) && cp>r && r>0.?Status{}:invalid;
  }
};
}  // namespace hundun::detail
