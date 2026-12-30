// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "spray_coast_detail.hpp"
#include "spray_coast_random_detail.hpp"
#include "io_coast_grid_detail.hpp"

namespace hundun::detail {
struct CoastBlock;

// Optional independent observation of weighted liquid states. Column h
// uses the same vapor reference as the film, evaluated at the stored T.
// Keep pV separate so that h and internal energy are not conflated.
struct CoastLiquidBudget {
  enum Sample { initial, injected, escaped, relocated, final, samples };
  static constexpr int width=7; // m, h, K, pV, px, py, pz
  enum Term { rebase=samples*width, carried, drag, fluctuation, terms };
  std::array<double,terms> values{};
  PdfSpecies vapor{};
  double pressure_pa{}, molar_mass{};

  bool active() const { return pressure_pa>0.; }
  double reference(double temperature) const;
  void observe(Sample which,double kg,const float* parcel);
  void print() const;
};

// Global count and exchange ledger. Includes the stored injection carry,
// pending daughters and signed transfer rates (positive into the gas).
struct CoastSprayReport {
  CoastLiquidBudget liquid;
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
// Commit the rank's parcel stream together with the accepted liquid state.
bool advance_spray(CoastBlock& a, const CoastGrid& grid, const CoastDecomp& layout,
                   const CoastSprayPlan& plan, CoastSprayState& state,
                   const CoastKerosene& gas, double pressure_pa,
                   CoastSprayReport& report, coast_drops::ParcelStream& stream, bool trace);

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
  int cell{}; // zero-based one-halo offset
  std::array<double,6> gas{}, loss{};
  double kinetic{}; // parcel kinetic energy loss, W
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
void move(CoastBlock& a, const CoastGrid& grid, const CoastSprayPlan& plan,
          const CoastKerosene& gas, double pressure_pa, const std::vector<Drop>& drops,ParcelStream& random,
          CoastSprayState& next, CoastSprayReport& local, std::vector<Transfer>& transfer);
}  // namespace coast_drops
}  // namespace hundun::detail
