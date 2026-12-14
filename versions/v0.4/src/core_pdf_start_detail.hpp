// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG
#pragma once

#include "hundun/v04_physics.hpp"

#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <limits>

namespace hundun::v04::detail {

// The same step is bound to the plan for import and all later restarts.
// Zero means disabled. Reserve the largest value for malformed settings.
inline std::uint64_t pdf_start_step(const char* text) noexcept {
  if (!text) return 0;
  if (*text < '1' || *text > '9') return UINT64_MAX;
  std::uint64_t result = 0;
  while (*text) {
    if (*text < '0' || *text > '9') return UINT64_MAX;
    const auto digit = static_cast<unsigned>(*text++ - '0');
    if (result > (UINT64_MAX - digit) / 10) return UINT64_MAX;
    result = result * 10 + digit;
  }
  return result;
}

inline std::uint64_t pdf_start_step() noexcept {
  return pdf_start_step(std::getenv("HF_P8_PDF_START_STEP"));
}

// Specific volume averaged over equally weighted stochastic fields.
// The derivatives hold composition fixed and shift all field enthalpies
// together. Only the imported layer has these material derivatives.
struct PdfStartState {
  double volume{}, pressure{}, enthalpy{};
  double rho{}, psi{}, chi{};
  std::size_t count{};

  void add(const ThermoState& field) noexcept {
    const double v = 1. / field.rho;
    volume += v;
    pressure += field.drho_dp_hY * v * v;
    enthalpy += field.drho_dh_pY * v * v;
    ++count;
  }

  bool finish() noexcept {
    if (!count || !(volume > 0.) || !std::isfinite(volume)) return false;
    rho = static_cast<double>(count) / volume;
    psi = (rho / volume) * pressure;
    chi = (rho / volume) * enthalpy;
    return rho > 0. && psi > 0. && chi < 0. &&
           std::isfinite(rho) && std::isfinite(psi) && std::isfinite(chi);
  }
};

inline double pdf_start_momentum(double dl, double dr, double left_rho,
                                 double right_rho, double left_velocity,
                                 double right_velocity) noexcept {
  const double w = dl / (dl + dr);
  return ((1. - w) * left_rho + w * right_rho) *
         ((1. - w) * left_velocity + w * right_velocity);
}

} // namespace hundun::v04::detail
