// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "supersonic_step.hpp"
#include "discrete_inline_detail.hpp"

#include <cmath>

namespace hundun::detail {

// Time of the input to this stage, convex update weight and time integral
// of a flux accepted at this stage. Retry with a fresh clock at the same t.
struct GasStage {
  double time_s, dt, weight, quadrature;
  HUNDUN_POINT double value(double base,double current,double rate) const noexcept {
    return base+weight*((current-base)+dt*rate);
  }
  HUNDUN_POINT double integral_s() const noexcept { return dt*quadrature; }
};
inline constexpr GasStage gas_stage(unsigned s,double t,double dt) noexcept {
  constexpr double time[]{0.,1.,.5},weight[]{1.,.25,2./3.},sum[]{1./6.,1./6.,2./3.};
  return {t+dt*time[s],dt,weight[s],sum[s]};
}
HUNDUN_POINT double gas_rate(Int3 n,Real3 h,Real3 v,double a) noexcept {
  return (n.x>1?(std::abs(v.x)+a)/h.x:0.)+
         (n.y>1?(std::abs(v.y)+a)/h.y:0.)+
         (n.z>1?(std::abs(v.z)+a)/h.z:0.);
}
inline bool gas_retry(unsigned pass,GasScheme scheme,bool blocked) noexcept {
  return pass<2 && scheme!=GasScheme::hlle && (!pass || !blocked);
}

}  // namespace hundun::detail
