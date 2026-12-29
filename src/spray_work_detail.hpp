// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "spray_exchange_batch_detail.hpp"
#include <cmath>

namespace hundun::detail {

struct TabEnergy {
  double surface_j{}, deformation_j{};

  void add(const TabEnergy& other) noexcept {
    surface_j += other.surface_j;
    deformation_j += other.deformation_j;
  }
};

// Extensive energies of N identical physical drops. The same oscillator
// stiffness and energy coefficient are used by the TAB daughter closure.
inline TabEnergy tab_energy(double r, double count, double sigma, double rho,
                            double y, double rate) noexcept {
  constexpr double pi = 3.141592653589793238462643383279502884;
  const double stiffness = 8.*sigma/(rho*r*r*r);
  return {4.*pi*sigma*r*r*count,
          count*(10./3.)*pi/5.*rho*std::pow(r,5)*(rate*rate+stiffness*y*y)};
}

// Flight includes evaporation and drag. Breakup is a transfer between
// liquid reservoirs at one instant, with no second source to the gas.
struct TabWork {
  bool active{};
  TabEnergy initial{}, final{}, injection{}, outlet{};
  double flight_j{};
  portable::BreakupEnergyLedger conversion{};
};

} // namespace hundun::detail
