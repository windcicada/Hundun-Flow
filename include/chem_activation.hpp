// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <limits>

namespace hundun {

// Kelvin at the entrance to one gas reaction interval. The upper endpoint
// is inclusive only when reproducing a checkpoint with that convention.
struct ReactionRange {
  double minimum_k{800.};
  double maximum_k{3200.};
  bool upper_inclusive{};

  constexpr bool valid() const noexcept {
    return minimum_k>0. && minimum_k<maximum_k &&
           maximum_k<=std::numeric_limits<double>::max();
  }
  constexpr bool enabled(double t) const noexcept {
    return t>=minimum_k && (upper_inclusive?t<=maximum_k:t<maximum_k);
  }
};

}  // namespace hundun
