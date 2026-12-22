// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "spray_coast_detail.hpp"
#include "spray_coast_random_detail.hpp"
#include "io_coast_grid_detail.hpp"

namespace hundun::detail {
struct CoastBlock;

// Global count and exchange ledger. Includes the stored injection carry,
// pending daughters and signed transfer rates (positive into the gas).
struct CoastSprayReport {
  int restored{}, deferred{}, parked{};
  double deferred_kg{};
  int injected{}, crossed{}, reflected{}, escaped{}, daughters{}, active{}, evaporated{};
  int breakups{}, depleted_daughters{}; // two generated per breakup, daughters = retained
  double initial_kg{}, injected_kg{}, escaped_kg{}, final_kg{}, liquid_residual_kg{};
  double target_kg_s{};
  // Mass, thermochemical enthalpy, momentum (x,y,z), drag derivative.
  std::array<double,6> imported{}, delivered{}, expected{}, l1{}, peak{};
  double vapor_w{}, latent_w{}, sensible_w{};
  std::array<double,3> vapor_n{}, drag_n{}, fluctuation_n{};
};

// Collective on a.comm. Sample the prepared start state once, before PDF transport.
// The resulting exchange is fixed over all gas sweeps. A failure leaves the caller's state intact.
// Recreates a fresh rank-seeded start, not a continuous RNG checkpoint.
bool advance_spray(CoastBlock& a, const CoastGrid& grid, const CoastDecomp& layout,
                   const CoastSprayPlan& plan, CoastSprayState& state,
                   const CoastKerosene& gas, double pressure_pa,
                   CoastSprayReport& report);

namespace coast_drops {
inline constexpr float vanish_um=10.f; // archived disappearance threshold
struct Drop {
  std::array<float,22> data{};
  std::array<float,3> position{};
  int cell{};  // one-based, one-halo
  int previous{}; // zero for new or received drops
  std::array<double,3> logical{}; // coordinates in the final owner, not restart state
};
struct Transfer {
  int cell{}; // destination owner compact cell
  std::array<double,6> gas{}, loss{};
};
struct Injection {
  int count{};
  std::vector<int> points;
  std::vector<float> diameter;
};
void select_injection(const CoastSprayPlan&,float,float,ParcelStream&,Injection&);
float inject(const CoastSprayPlan&,const Injection&,int,ParcelStream&,CoastSprayState&,
             std::vector<Drop>&,CoastSprayReport&);
double liquid_density(float t);
double mass(const Drop& p);
struct Receivers {
  std::vector<float> rank, cell; // two-layer layout, including shared edge and corner owners
  std::vector<std::vector<Transfer>> bins;
};
void move(CoastBlock& a, const CoastGrid& grid, const CoastSprayPlan& plan,
          const CoastKerosene& gas, double pressure_pa, const std::vector<Drop>& drops,ParcelStream& random,
          CoastSprayState& next, CoastSprayReport& local, Receivers& receivers);
}  // namespace coast_drops
}  // namespace hundun::detail
