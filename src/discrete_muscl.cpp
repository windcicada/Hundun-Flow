// SPDX-License-Identifier: Apache-2.0
#include "discrete_trace_detail.hpp"

namespace hundun::detail {

unsigned muscl_trace(const SupersonicGas& gas, const GasStencil& stencil,
                     bool from_left, Span<double> y, GasFace& out) noexcept {
  return point::trace(gas.thermo(),stencil,from_left,y,out);
}

}  // namespace hundun::detail
