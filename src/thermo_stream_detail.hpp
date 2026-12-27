// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "supersonic_flux.hpp"

#include <array>
#include <vector>

namespace hundun::detail {

// Two materials in mechanical equilibrium, each with its own fixed
// composition and caloric law. The reference pair only seeds Newton.
struct GasFeed {
  std::vector<double> y;
  double gas_constant{},cv{},offset{};
};

// Two masses per total volume and two volume fractions. Carry both
// complements to avoid losing the smaller material by subtraction.
struct StreamState {
  double mass[2]{},volume[2]{},temp[2]{},weight[2]{};
};

using StreamPair=std::array<GasFeed,2>;

// Validate the primitive copy only. Partial densities are never changed.
bool stream_fractions(Span<double>) noexcept;

// The cell average has one velocity and pressure, two temperatures.
// GasFace::temperature_k is the volume mean for mesh tagging only.
bool stream_pressure(const ThermodynamicsPlan&,const StreamPair&,StreamState&,GasFace&) noexcept;
bool stream_energy(const ThermodynamicsPlan&,const StreamPair&,StreamState&,GasFace&,
                   Span<double>) noexcept;

}  // namespace hundun::detail
