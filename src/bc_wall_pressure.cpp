// SPDX-License-Identifier: Apache-2.0
#include "bc_wall_detail.hpp"
#include "discrete_flux_detail.hpp"

namespace hundun::detail {
Status wall_flux(const ThermodynamicsPlan* gas,const GasFace& q,unsigned d,int side,
                 GasFlux& f,std::uint64_t& tails) noexcept {
  return point::wall(gas,q,d,side,f,tails);
}

Status wall_flux(const ThermodynamicsPlan* gas,const GasFace& q,Real3 outward,
                 GasFlux& f,std::uint64_t& tails) noexcept {
  const double n2=point::dot(outward,outward);
  if(!std::isfinite(n2) || std::abs(n2-1.)>1.e-12) return point::kWall;
  double p{},speed{};
  auto status=point::wall_pressure(gas,q,point::dot(q.velocity,outward),p,speed,tails);
  if(!status) return status;
  point::wall_stress({p*outward.x,p*outward.y,p*outward.z},speed,f);
  return {};
}
}  // namespace hundun::detail
