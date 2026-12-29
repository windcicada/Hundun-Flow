// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "case.hpp"

#include <algorithm>
#include <string_view>
#include <vector>

namespace hundun::detail {

// Direction is the outward normal of the gas, in x-, x+, y-, y+, z-, z+ order.
// A solid cell can have different temperatures on its two sides.
struct WallFace {
  std::uint32_t key{}, region{};
};

struct WallMap {
  // All ranks retain the same ordered list of regions, even if no face
  // belongs to this patch. Only gas owners retain links.
  std::vector<WallHeat> zones;
  std::vector<WallFace> faces;
  bool read(std::string_view input, std::string_view mask, const CartesianMeshSpec& mesh,
            double minimum, double maximum, Int3 begin, Int3 cells);

  const WallFace* find(std::size_t cell, unsigned side) const noexcept {
    const auto key = 6 * cell + side;
    const auto it = std::lower_bound(faces.begin(), faces.end(), key,
        [](const WallFace& f, std::size_t k) { return f.key < k; });
    return it == faces.end() || it->key != key ? nullptr : &*it;
  }
};

// Sparse gas inlets use the same fluid-side indexing and areas as wall heat.
// A side of 6 denotes an external patch excluded from this map.
double wet_area(const CartesianMeshSpec& mesh,std::uint32_t key);
bool inlet_links(std::string_view input,const CartesianMeshSpec& mesh,
                 const std::vector<unsigned>& sides,std::vector<WallFace>& out,
                 std::string_view mask={},const WallMap* walls=nullptr);

// Resolved stationary wall, sampled with the gas-side composition at Tw.
// Positive flux heats the gas. Conductance is per area, in W/(m^2 K).
struct WallConduction {
  double conductance{}, inward_w_m2{};
};
inline WallConduction wall_conduction(double lambda, double distance_m,
                                      double gas_k, double wall_k) noexcept {
  const double g = lambda / distance_m;
  return {g, g * (wall_k - gas_k)};
}

}  // namespace hundun::detail
