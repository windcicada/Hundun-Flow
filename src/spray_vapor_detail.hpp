// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "supersonic.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>

namespace hundun::detail::metric {
// Borrowed for one preparation only, after transport and before deposition.
// Each physical sample receives the same density increment. Root moments and
// the sample energy are not material. A single carrier has no deviations.
struct VaporInventory {
  Span<const GasConserved> cells{};
  Span<const double> deviations{};
  std::size_t fields{}, stride{};

  bool valid(std::size_t count, std::size_t independent) const noexcept {
    if (cells.size != count || (count && !cells.data)) return false;
    if (!fields) return !stride && !deviations.size;
    return stride && independent < stride && fields <= stride / (independent + 1) &&
           deviations.size / stride == count && deviations.size % stride == 0 &&
           (!count || deviations.data);
  }

  // The minimum is an unweighted, whole-cell equivalent in kg/m^3. The
  // common 1/N cancels between sample inventory and withdrawal. The mean
  // must also be able to supply the exchange in its own representation.
  bool available(std::size_t i, std::size_t ns, std::size_t slot,
                 double& limit) const noexcept {
    if (i >= cells.size || !cells.data) return false;
    const auto& u = cells.data[i];
    if (slot > ns || u.species_density.size != ns || (ns && !u.species_density.data) ||
        !(u.density > 0.) || !std::isfinite(u.density)) return false;
    const auto amount = [&](const double* offset) {
      const auto species = [&](std::size_t k) {
        return u.species_density.data[k] + (offset ? offset[k] : 0.);
      };
      if (slot < ns) return species(slot);
      double value = u.density;
      for (std::size_t k = 0; k < ns; ++k) value -= species(k);
      return value;
    };
    limit = amount(nullptr);
    if (!(limit >= 0. && limit <= u.density)) return false;
    for (std::size_t f = 0; f < fields; ++f) {
      const auto value = amount(deviations.data + i * stride + f * (ns + 1));
      if (!(value >= 0. && value <= u.density)) return false;
      limit = std::min(limit, value);
    }
    return true;
  }
};
}  // namespace hundun::detail::metric
