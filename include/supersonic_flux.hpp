// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "supersonic.hpp"

namespace hundun {

// A cell or reconstructed trace, in SI units. Normal points from L to R.
// Species are independent mass fractions in the compiled scalar order.
struct GasFace {
  double density{}, pressure_pa{}, temperature_k{};
  Real3 velocity{};
  double energy_density{}, sound_speed{}, gamma{};
  Span<const double> fractions{};
};

enum class GasWave { hllc, hlle, all_speed };
enum class GasFallback { none, wave, pressure, energy };

struct GasFlux {
  double mass{};
  Real3 momentum{};
  double energy{};
  Span<double> species{};  // caller-owned. The balance flux is mass - sum(species).
  double left_speed{}, right_speed{};
  GasFallback fallback{};
};

GasFace gas_face(const GasConserved& state, const GasRecovery& recovered) noexcept;

// A subcell split represents the conserved cell mean by two resolved states.
// right_volume is measured from the right edge, not a mass fraction.
struct GasContact {
  double right_volume{};
  double mean_pressure_pa{}, mean_temperature_k{};
  double relative_defect{};
};

// For a sharp inviscid contact, pressure and normal velocity must agree.
// The homogeneous EOS of the mean remains available through recover.
bool resolve_contact(const GasFace& left, const GasFace& cell, const GasFace& right,
                     unsigned axis, GasContact& split) noexcept;

// Per unit area, with no dt or face metric applied. Inputs are consistent
// traces of the same mixture. On a failed star state, returns HLLE and why.
Status gas_flux(const SupersonicGas& gas, GasWave wave, Real3 unit_normal,
                const GasFace& left, const GasFace& right, GasFlux& flux) noexcept;

}  // namespace hundun
