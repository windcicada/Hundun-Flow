// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "portable.hpp"
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>

namespace hundun::spray::detail {

// Polynomial correlations use theta = T - reference_temperature_k and are
// evaluated by Horner's rule.  A constant correlation consumes only c[0].
enum class TemperatureCorrelationKind : std::uint8_t {
  constant,
  polynomial_cubic,
  // Fixed Rachner saturated-liquid coefficients; density only. c[] stays zero.
  kerosene_density_v1,
  // Fixed phase correlations, used only for cp and latent heat respectively.
  // Their four user coefficients stay zero.
  kerosene_cp_v1,
  kerosene_latent_v1,
  critical_power,
  density_exponential
};

struct TemperatureCorrelation {
  TemperatureCorrelationKind kind{TemperatureCorrelationKind::constant};
  double reference_temperature_k{};
  std::array<double, 4U> c{};
};

// The integral and its derivative must use the same liquid reference in the
// film query, the integrator, the accepted inventory and the restart reader.
bool sensible_heat(const TemperatureCorrelation&, double t, double reference,
                   double& increment, double& capacity) noexcept;

// One gas/condensed pair in the mechanism's absolute enthalpy convention.
// Only the injected species is needed during a drop's temperature solve.
struct PhaseHeat {
  portable::IdealGasNasa7Species vapor{};
  double specific_gas_constant{};
  double reference_temperature{}, liquid_reference{};
  TemperatureCorrelation capacity{};

  double liquid_enthalpy(double t) const noexcept {
    double delta{}, cp{};
    if (!sensible_heat(capacity,t,reference_temperature,delta,cp))
      return std::numeric_limits<double>::quiet_NaN();
    return liquid_reference + delta;
  }

  bool sample(double t, double& liquid_h, double& liquid_cp,
              double& value, double& derivative) const noexcept {
    double delta{};
    if (!sensible_heat(capacity,t,reference_temperature,delta,liquid_cp)) return false;
    liquid_h=liquid_reference+delta;
    const auto& a=t<=vapor.temperature_switch_k?vapor.low:vapor.high;
    const double h=specific_gas_constant*
        (a[5]+t*(a[0]+t*(a[1]/2.+t*(a[2]/3.+t*(a[3]/4.+t*a[4]/5.)))));
    const double cp=specific_gas_constant*
        (a[0]+t*(a[1]+t*(a[2]+t*(a[3]+t*a[4]))));
    value=h-liquid_h;
    derivative=cp-liquid_cp;
    return std::isfinite(value) && value>0. && std::isfinite(derivative) && cp>0.;
  }

  bool latent(double t, double& value, double& derivative) const noexcept {
    double liquid_h{}, liquid_cp{};
    return sample(t,liquid_h,liquid_cp,value,derivative);
  }
};

}  // namespace hundun::spray::detail
