// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "portable.hpp"
#include <cmath>

namespace hundun::spray::detail {

// One gas/condensed pair in the mechanism's absolute enthalpy convention.
// Only the injected species is needed during a drop's temperature solve.
struct PhaseHeat {
  portable::IdealGasNasa7Species vapor{};
  double specific_gas_constant{};
  double reference_temperature{}, liquid_reference{}, liquid_cp{};

  double liquid_enthalpy(double t) const noexcept {
    return liquid_reference + (t-reference_temperature)*liquid_cp;
  }

  bool latent(double t,double& value,double& derivative) const noexcept {
    const auto& a=t<=vapor.temperature_switch_k?vapor.low:vapor.high;
    const double h=specific_gas_constant*
        (a[5]+t*(a[0]+t*(a[1]/2.+t*(a[2]/3.+t*(a[3]/4.+t*a[4]/5.)))));
    const double cp=specific_gas_constant*
        (a[0]+t*(a[1]+t*(a[2]+t*(a[3]+t*a[4]))));
    value=h-liquid_enthalpy(t);
    derivative=cp-liquid_cp;
    return std::isfinite(value) && value>0. && std::isfinite(derivative) && cp>0.;
  }
};

}  // namespace hundun::spray::detail
