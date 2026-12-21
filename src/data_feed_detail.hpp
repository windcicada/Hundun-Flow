// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "case.hpp"
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace hundun::detail {

// Called during case binding only. Weights are kg/kmol in the same order as
// names. The closure species participates even if it has no transport equation.
inline bool feed_mass(const FuelStream& stream,
                      const std::vector<std::string>& names,
                      const std::vector<double>& weights,
                      std::vector<double>& mass) {
  const bool molar = stream.basis == "mole";
  if ((!molar && stream.basis != "mass") || weights.size() != names.size() ||
      stream.composition.empty() || stream.composition.size() > names.size() ||
      stream.combustibles.empty() ||
      stream.combustibles.size() > stream.composition.size()) return false;
  mass.assign(names.size(), 0.);
  std::vector<bool> seen(names.size());
  double total = 0.;
  for (const auto& [name, amount] : stream.composition) {
    const auto it = std::find(names.begin(), names.end(), name);
    if (it == names.end() || name.empty() || !std::isfinite(amount) || amount < 0.)
      return false;
    const auto k = static_cast<std::size_t>(it - names.begin());
    if (seen[k] || !std::isfinite(weights[k]) || weights[k] <= 0.) return false;
    seen[k] = true;
    mass[k] = molar ? amount * weights[k] : amount;
    total += mass[k];
  }
  if (!std::isfinite(total) || total <= 0.) return false;
  for (double& y : mass) y /= total;
  for (const auto& name : stream.combustibles) {
    const auto it = std::find(names.begin(), names.end(), name);
    if (it == names.end()) return false;
    const auto k = static_cast<std::size_t>(it - names.begin());
    if (!seen[k] || mass[k] <= 0.) return false;
    seen[k] = false;
  }
  return true;
}

// Share stream identity across the case archive and model-owned histories.
// No bytes are added to legacy inputs without an explicit selection.
template<class Text,class Integer,class Real>
inline bool feed_identity(const ReactionSpec& r,Text text,Integer integer,Real real) {
  if (!r.fuels.empty() || r.generated_rates || r.unscreened) {
    text("gas-streams");
    integer(static_cast<std::uint8_t>(r.generated_rates));
    integer(static_cast<std::uint8_t>(r.unscreened));
    integer(r.fuels.size());
    for (const auto& feed : r.fuels) {
      text(feed.basis);
      text(feed.face);
      integer(feed.patch);
      integer(static_cast<std::uint8_t>(feed.bilger_reference));
      if (!feed.minimum_kmol_per_kg) return false;
      real(*feed.minimum_kmol_per_kg);
      integer(feed.composition.size());
      for (const auto& [name, amount] : feed.composition) {
        text(name);
        real(amount);
      }
      integer(feed.combustibles.size());
      for (const auto& name : feed.combustibles) text(name);
    }
  }
  return true;
}

}  // namespace hundun::detail
