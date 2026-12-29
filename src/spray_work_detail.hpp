// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "spray_exchange_batch_detail.hpp"
#include "breakup_parcel_detail.hpp"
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

// At the instant of breakup, deformation supplies surface and kinetic
// energy. The conversion is internal to the liquid, in joules.
inline bool record_breakup(const spray::detail::BreakupConservationReport& b,
                           double absolute, double relative,
                           portable::BreakupEnergyLedger& out) noexcept {
  const double residual = b.surface_energy_increase_j +
                          b.bulk_kinetic_energy_residual_j -
                          b.supplied_deformation_energy_j;
  if (!std::isfinite(residual) ||
      std::abs(residual) > absolute + relative *
          (std::abs(b.surface_energy_increase_j) +
           std::abs(b.bulk_kinetic_energy_residual_j) +
           std::abs(b.supplied_deformation_energy_j)))
    return false;
  out.deformation_consumed_j += b.supplied_deformation_energy_j;
  out.surface_increase_j += b.surface_energy_increase_j;
  out.bulk_kinetic_increase_j += b.bulk_kinetic_energy_residual_j;
  out.residual_j += residual;
  ++out.event_count;
  return std::isfinite(out.deformation_consumed_j) &&
         std::isfinite(out.surface_increase_j) &&
         std::isfinite(out.bulk_kinetic_increase_j) &&
         std::isfinite(out.residual_j);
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
