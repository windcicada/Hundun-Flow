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
inline void update_gas(const GasConserved& base, const GasConserved& stage,
            const double* rate, GasStage stage_time, GasConserved& out) noexcept {
  auto value = [&](double x,double y,std::size_t k) {return stage_time.value(x,y,rate[k]);};
  out.density = value(base.density, stage.density, 0);
  const auto a = base.momentum_density, b = stage.momentum_density;
  out.momentum_density = {value(a.x,b.x,1), value(a.y,b.y,2), value(a.z,b.z,3)};
  out.energy_density = value(base.energy_density, stage.energy_density, 4);
  for (std::size_t k = 0; k < out.species_density.size; ++k)
    out.species_density.data[k] = value(base.species_density.data[k],
                                         stage.species_density.data[k], 5+k);
}

HUNDUN_POINT double gas_rate(Int3 n,Real3 h,Real3 v,double a) noexcept {
  return (n.x>1?(::fabs(v.x)+a)/h.x:0.)+
         (n.y>1?(::fabs(v.y)+a)/h.y:0.)+
         (n.z>1?(::fabs(v.z)+a)/h.z:0.);
}
// Static quasi-one-dimensional duct. The pressure load on the side
// wall cancels the flux divergence at constant pressure and zero speed.
struct GasDuct {
  const double* area{};
  double dx{};
  HUNDUN_POINT double volume(int i) const noexcept {
    return dx*.5*(area[i]+area[i+1]);
  }
  HUNDUN_POINT double rate(int i,double wave) const noexcept {
    return wave*point::larger(area[i],area[i+1])*dx/volume(i);
  }
  HUNDUN_POINT double load(int i,double pressure) const noexcept {
    return pressure*(area[i+1]-area[i]);
  }
};

inline bool gas_retry(unsigned pass,GasScheme scheme,bool blocked) noexcept {
  return pass<2 && scheme!=GasScheme::hlle && (!pass || !blocked);
}

}  // namespace hundun::detail
