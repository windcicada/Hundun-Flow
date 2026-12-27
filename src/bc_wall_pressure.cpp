// SPDX-License-Identifier: Apache-2.0
#include "bc_wall_detail.hpp"

namespace hundun::detail {
Status wall_flux(const ThermodynamicsPlan* gas,const GasFace& q,unsigned d,int side,
                 GasFlux& f,std::uint64_t& tails) noexcept {
  return point::wall(gas,q,d,side,f,tails);
}
}  // namespace hundun::detail
