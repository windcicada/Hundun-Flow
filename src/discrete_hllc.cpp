// SPDX-License-Identifier: Apache-2.0
#include "discrete_flux_detail.hpp"

namespace hundun {

GasFace gas_face(const GasConserved& state, const GasRecovery& recovered) noexcept {
  const auto& q = recovered.primitive;
  return {state.density, q.pressure_pa, q.temperature_k, q.velocity,
          state.energy_density, recovered.sound_speed, recovered.gamma,
          {q.fractions.data, q.fractions.size}};
}

Status gas_flux(const SupersonicGas& gas, GasWave wave, Real3 n, const GasFace& l,
                const GasFace& r, GasFlux& f) noexcept {
  return detail::point::flux(gas.thermo(),wave,n,l,r,f);
}

}  // namespace hundun
