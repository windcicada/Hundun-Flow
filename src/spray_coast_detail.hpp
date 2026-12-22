// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "chem_coast_kerosene_detail.hpp"
#include "io_coast_spray_detail.hpp"

namespace hundun::detail {

// Original injector point numbers and one-halo, one-based spray cells.
// Keep the archived coordinates instead of sampling another ring.
struct CoastInjectionPoint {
  int rank{-1}, cell{};
  std::array<float,3> position_m{};
};

struct CoastSprayPlan {
  int ranks{}, diameter_classes{}, multiplicity{}, initial_slots{}, work{}, packet{}, max_added{};
  float c0{}, cv{}, csb{}, shape{}, smd_m{}, temperature_k{};
  std::array<float,3> center_m{}, axis{};
  float radius_m{}, deflection_rad{}, spread_rad{}, rate_kg_s{}, speed_m_s{}, relaxation_s{};
  std::vector<CoastInjectionPoint> ring;  // Native point i at ring[i-1]
  // Counter-based Hundun parcel stream. No intrinsic RNG image exists
  // in the four physical COAST checkpoint streams.
  std::uint64_t seed{};
};

// Restricted to a single archived hollow ring, stochastic vaporization
// and breakup, fixed injection source, two-way mass and momentum exchange.
CoastSprayPlan read_coast_spray_plan(const std::filesystem::path& root, int ranks);

struct CoastDropRef {
  std::size_t slot, gas;
  double diameter_m;
};

struct CoastSpraySource {
  std::size_t gas;
  double vapor_kg_s, vapor_kmol_s;  // Positive into the gas. Already relaxed.
  float heat_w;
  std::array<float,3> force_n;
  float dfdv_kg_s;
};

struct CoastSprayMap {
  // Zero-based gas buffer indices, with two halo layers. PDF slot zero
  // in this list is the auxiliary field, then one entry per physical field.
  std::vector<int> vapor_slots;
  std::vector<CoastDropRef> drops;
  std::vector<CoastSpraySource> sources;
  // Sum of positive diameter/weight slots in the archive. This includes
  // stale slots and cannot recover unarchived capacity used by screen.
  // Traverse drops for the owned, live population.
  float represented{}, evaporation_kg_s{};
};

// Stage owned cells only. The flow assembler applies its IBM guard and
// volume scaling. Heat, force and DFDV keep their native signs. The map
// is transient. Only the full CoastSprayState is restartable.
void map_coast_spray(const CoastRestartLayout& layout, const CoastKerosene& gas,
                     const CoastSprayPlan& plan, const CoastSprayState& state,
                     CoastSprayMap& map);

}  // namespace hundun::detail
