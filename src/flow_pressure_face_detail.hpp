// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <algorithm>
#include <cmath>

namespace hundun::detail {

// Return metric*gamma for compress. Gradients are (p_i-p_{i-1})/distance,
// (p_{i+1}-p_i)/distance and (p_{i+2}-p_{i+1})/distance. Preserve vls's
// positive-flow IBM fallback to the upper gradient. Thresholds are explicit:
// REFERENCE uses small=1e-30 and epsilon of its REAL kind for uround.
inline double cold_pressure_limiter_diffusion(
    double lower_gradient, double face_gradient, double upper_gradient,
    double lower_weight, double density_flux, bool lower_stencil_allowed,
    double small, double roundoff) noexcept {
  const bool use_lower = density_flux > 0 && lower_stencil_allowed;
  const double upstream = use_lower ? lower_gradient : upper_gradient;
  const double epsilon = std::max(
      small, roundoff * std::max(std::abs(upstream), std::abs(face_gradient)));
  double ratio =
      upstream / (face_gradient + std::copysign(epsilon, face_gradient));
  if (!std::isfinite(ratio)) ratio = 0;
  const double limiter = 1 - std::max(std::min(2 * ratio, 1.0), 0.0);
  return (use_lower ? 1 - lower_weight : lower_weight) *
         std::abs(density_flux) * limiter;
}

// Integrated pressure response in the direction P -> Q, in kg/(s Pa).
// The other cell consumes the same mass flux with opposite orientation.
struct PressureResponse {
  double owner{},neighbor{};
  double change(double p,double q) const noexcept {
    return owner*p-neighbor*q;
  }
};

inline PressureResponse pressure_response(double projection,double w,double flux,
                                          double diffusion) noexcept {
  return {projection+0.5*(diffusion+w*flux),
          projection+0.5*(diffusion-(1-w)*flux)};
}

}  // namespace hundun::detail
