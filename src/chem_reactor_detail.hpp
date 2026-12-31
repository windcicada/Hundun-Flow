// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "chem_rates_detail.hpp"
#include "chem_coast_range_detail.hpp"
#include "pdf_state_detail.hpp"
#include "app_mode_detail.hpp"

namespace hundun::detail {

// JL4 carries signed total species enthalpy. Chemical heat release [W/m^3]
// is a diagnostic evaluated before rounding the solution to field storage.
struct JlReactor {
  JlMechanism mechanism;
  std::array<double,7> formation;  // J/kmol
  double dt;
  // A one-component fuel repeats its species index. For blends either
  // injected reactant can activate integration at the original mole floor.
  std::array<std::size_t,2> fuel{0,0};
  CoastActivation activation;

  template<std::size_t Fields, class Integrator>
  bool advance(SolverMode mode, typename PdfState<7,Fields>::Scalar& auxiliary,
               typename PdfState<7,Fields>::Ensemble& fields,
               const std::array<float,Fields+1>& temperature,
               const std::array<float,Fields+1>& density,
               std::array<float,Fields+1>& heat, float pressure, bool eligible,
               Integrator& integrate, std::array<double,8>& source,
               long long* temperature_skips=nullptr) const {
    using State = PdfState<7,Fields>;
    if (mode!=SolverMode::coast || !(dt>0 && std::isfinite(dt))) return false;
    auto trial = fields;
    auto release = heat;
    bool reacted=false;
    if (!eligible && !activation.legacy) release.fill(0.f);
    for (std::size_t i=0; i<Fields && eligible; ++i) {
      const auto reactant = fields[i][fuel[1]]>fields[i][fuel[0]] ? fuel[1] : fuel[0];
      const auto input = State::input(fields[i],temperature[i+1],density[i+1],
                                      pressure,eligible,reactant,activation.range);
      release[i+1] = 0.f;
      if (!input.active) {
        if (temperature_skips && !activation.range.enabled(input.temperature)) ++*temperature_skips;
        continue;
      }
      reacted=true;
      if (!(input.density>0 && std::isfinite(input.density))) return false;
      const JlRates rates(mechanism,input.temperature,input.density);
      auto y = input.moles;
      if (!integrate(i+1,input,rates,y,dt)) return false;
      double sum = 0.;
      for (std::size_t j=0; j<y.size(); ++j) {
        sum += (y[j]-input.moles[j])*formation[j];
        trial[i][j] = float(y[j]);
        if (!std::isfinite(trial[i][j])) return false;
      }
      release[i+1] = float(-sum*input.density/dt);
      if (!std::isfinite(release[i+1])) return false;
    }

    // The auxiliary increment uses the integrated solution prior to the
    // second mass closure. The closure applies only to physical fields.
    // Inactive ensembles have no chemical increment, even if an ordered
    // subtraction and addition of four widely separated traces would round.
    const auto delta = (reacted || activation.legacy) ? State::increment(auxiliary,fields,trial) :
                                                        typename State::Moles{};
    for (std::size_t j=0; j<delta.size(); ++j) source[j] = delta[j]/dt;
    source[7] = 0.;  // no additional source for signed enthalpy
    State::close(trial,mechanism.weight,6);
    fields = trial;
    heat = release;
    return true;
  }
};

}  // namespace hundun::detail
