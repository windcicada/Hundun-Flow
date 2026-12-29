// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "types.hpp"

namespace hundun::detail {

// Half-open level-zero indices. Geometry protection and initial material
// regions are independent: selecting a refinement box never resets a state.
struct FineBox {
  Int3 lower{},upper{};
  bool keep{};
};

}  // namespace hundun::detail
