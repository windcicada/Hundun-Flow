// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "portable.hpp"

namespace hundun::detail {

// kmol of oxygen atoms needed per kg for the C/H/O Bilger convention.
// k is a mechanism slot, not a transported-scalar slot. Keep the operation
// order of the reaction screen and the original stochastic-field model.
inline double oxygen_demand(const portable::GasIdentity& gas, std::size_t k) noexcept {
  const auto n=gas.element_names.size();
  double value=0;
  for (std::size_t j=0;j<n;++j) {
    const auto& e=gas.element_names[j];
    const double factor=e=="C" ? 2. : e=="H" ? .5 : e=="O" ? -1. : 0.;
    value+=factor*gas.element_counts[k*n+j]/gas.molecular_weights_kg_per_kmol[k];
  }
  return value;
}

}  // namespace hundun::detail
