// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "physics.hpp"

namespace hundun {

// SI units. Spans refer to caller-owned storage in transported species order.
// The species omitted by the scalar catalog closes the mixture.
struct GasPrimitive {
  double pressure_pa{};
  double temperature_k{};
  Real3 velocity{};
  Span<double> fractions{};
};

struct GasConserved {
  double density{};
  Real3 momentum_density{};
  double energy_density{};  // J/m^3, including kinetic and formation energy
  Span<double> species_density{};
};

struct GasRecovery {
  GasPrimitive primitive{};
  double internal_energy{};  // J/kg in the compiled reference, possibly negative
  double enthalpy{};         // J/kg with the same reference
  double cp{};
  double gamma{};
  double sound_speed{};
  double mach{};
};

struct GasBatch {
  Status status{};
  std::size_t completed{};  // first failed cell on failure
};

class SupersonicGas {
 public:
  static Status compile(const ThermophysicalSpec& spec,
                        Span<const TransportedScalarSpec> scalars,
                        SupersonicGas& out) noexcept;

  const ThermodynamicsPlan& thermo() const noexcept { return thermo_; }

  // Outputs are trial buffers. Keep them disjoint from inputs and commit only
  // on success. Recovery uses the destination fractions as scratch.
  Status conserve(const GasPrimitive& in, GasConserved& out) const noexcept;
  Status recover(const GasConserved& in, GasRecovery& out,
                 double temperature_hint_k = 0.0) const noexcept;
  GasBatch conserve(Span<const GasPrimitive> in, Span<GasConserved> out) const noexcept;
  GasBatch recover(Span<const GasConserved> in, Span<GasRecovery> out) const noexcept;

 private:
  Status invert(double energy, double kinetic, Span<const double> fractions,
                double hint, GasRecovery& out, double& gas_constant) const noexcept;
  ThermodynamicsPlan thermo_;
  double tolerance_{};
  std::uint32_t iterations_{};
};

}  // namespace hundun
