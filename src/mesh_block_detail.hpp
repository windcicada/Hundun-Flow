// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "supersonic_step.hpp"

namespace hundun::detail {

// Global indices, half-open valid and storage boxes. The native halo is a
// separate face packet, so its storage box describes the compact cells only.
struct MeshBlock {
  Int3 begin, cells, lower, extent;
  Real3 origin, spacing;
  std::size_t stride(unsigned d) const noexcept {
    return d==0?1U:d==1?std::size_t(extent.x):std::size_t(extent.x)*extent.y;
  }
  std::size_t offset(Int3 i) const noexcept {
    return std::size_t(i.x-lower.x)+stride(1)*(i.y-lower.y)+stride(2)*(i.z-lower.z);
  }
  Int3 index(std::size_t i) const noexcept {
    return {begin.x+int(i%cells.x),begin.y+int(i/cells.x%cells.y),
            begin.z+int(i/cells.x/cells.y)};
  }
  Real3 centre(Int3 i) const noexcept {
    return {origin.x+(i.x+.5)*spacing.x,origin.y+(i.y+.5)*spacing.y,
            origin.z+(i.z+.5)*spacing.z};
  }
  double volume() const noexcept { return spacing.x*spacing.y*spacing.z; }
  double area(unsigned d) const noexcept {
    return volume()/(d==0?spacing.x:d==1?spacing.y:spacing.z);
  }
  static constexpr Real3 normal(unsigned d,int sign=1) noexcept {
    return {d==0?double(sign):0.,d==1?double(sign):0.,d==2?double(sign):0.};
  }
};

// All conserved slots are cell averages in binary64. Passives require a
// separate declaration: never infer a new quantity from a spare component.
enum class Transfer { conservative, rebuild, history, fixed };
struct GasField {
  const char* name;
  const char* units;
  Transfer transfer;
  bool restart;
};
inline constexpr GasField gas_fields[]{
  {"density","kg/m^3",Transfer::conservative,true},
  {"momentum_x","kg/(m^2 s)",Transfer::conservative,true},
  {"momentum_y","kg/(m^2 s)",Transfer::conservative,true},
  {"momentum_z","kg/(m^2 s)",Transfer::conservative,true},
  {"energy","J/m^3",Transfer::conservative,true},
  {"species","kg/m^3",Transfer::conservative,true}
};
inline constexpr std::size_t gas_width(std::size_t ns) noexcept {
  return sizeof(gas_fields)/sizeof(GasField)-1+ns;
}
inline constexpr unsigned gas_halo(GasScheme scheme) noexcept {
  return scheme==GasScheme::sharp || scheme==GasScheme::teno?3U:scheme==GasScheme::muscl?2U:1U;
}

}  // namespace hundun::detail
