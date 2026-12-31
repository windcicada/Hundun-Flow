// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "case.hpp"
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace hundun::detail {

// Relative amounts include the closure species. Molecular weights in
// kg/kmol follow names. No fuel or oxidizer role is inferred from a name.
inline bool mixture_mass(const std::string& basis,
                      const std::vector<std::pair<std::string,double>>& composition,
                      const std::vector<std::string>& names,
                      const std::vector<double>& weights,
                      std::vector<double>& mass) {
  const bool molar = basis == "mole";
  if ((!molar && basis != "mass") || weights.size() != names.size() ||
      composition.empty() || composition.size() > names.size()) return false;
  mass.assign(names.size(), 0.);
  std::vector<bool> seen(names.size());
  double total = 0.;
  for (const auto& [name, amount] : composition) {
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
  return true;
}

// Additional fuel-only requirements for the chemical activation screen.
inline bool feed_mass(const FuelStream& stream,
                      const std::vector<std::string>& names,
                      const std::vector<double>& weights,
                      std::vector<double>& mass) {
  if (stream.combustibles.empty() || stream.combustibles.size() > stream.composition.size() ||
      !mixture_mass(stream.basis, stream.composition, names, weights, mass)) return false;
  std::vector<bool> seen(names.size());
  for (const auto& name : stream.combustibles) {
    const auto it = std::find(names.begin(), names.end(), name);
    if (it == names.end()) return false;
    const auto k = static_cast<std::size_t>(it - names.begin());
    if (seen[k] || mass[k] <= 0.) return false;
    seen[k] = true;
  }
  return true;
}

// Share stream identity across the case archive and model-owned histories.
// No bytes are added to legacy inputs without an explicit selection.
template<class Text,class Integer,class Real>
inline bool feed_identity(const ReactionSpec& r,Text text,Integer integer,Real real) {
  if (r.min_explicit || r.max_explicit) {
    text("gas-reaction-temperature");
    integer(static_cast<std::uint8_t>(r.min_explicit));
    integer(static_cast<std::uint8_t>(r.max_explicit));
    real(r.reaction_range.minimum_k);
    real(r.reaction_range.maximum_k);
  }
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
