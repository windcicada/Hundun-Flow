// SPDX-License-Identifier: Apache-2.0
#include "supersonic.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace hundun {
namespace {

constexpr Status kLayout{StatusCode::invalid_plan, 841U};
constexpr Status kState{StatusCode::numerical_failure, 842U};
constexpr Status kEnergyRange{StatusCode::numerical_failure, 843U};
constexpr Status kInversion{StatusCode::numerical_failure, 844U};

bool positive(double value) noexcept {
  return value > 0.0 && std::isfinite(value);
}

double kinetic_energy(Real3 u) noexcept {
  return 0.5 * (u.x * u.x + u.y * u.y + u.z * u.z);
}

bool valid_span(Span<double> s, std::size_t count) noexcept {
  return s.size == count && (!count || s.data);
}

// Division by rho and accumulation can put the dependent fraction a few
// ulps below zero in a nearly pure stream. Change only the primitive copy,
// preserving every trace and the transported partial densities.
bool close_remainder(Span<double> y) noexcept {
  if (y.size < 2) return false;
  double sum = 0.0;
  std::size_t major = 0;
  for (std::size_t k = 0; k < y.size; ++k) {
    const double value = y.data[k];
    if (!(value >= 0.0 && value <= 1.0)) return false;
    if (value > y.data[major]) major = k;
    sum += value;
  }
  const double excess = sum - 1.0;
  if (!(excess > 0.0 && excess <= 2.0 * std::numeric_limits<double>::epsilon()))
    return false;
  y.data[major] -= excess;
  return true;
}

template <class Input, class Output, class Convert>
GasBatch convert_cells(Span<const Input> in, Span<Output> out, Convert convert) noexcept {
  if (in.size != out.size || (in.size && (!in.data || !out.data)))
    return {kLayout, 0};
  for (std::size_t cell = 0; cell < in.size; ++cell) {
    const auto status = convert(in.data[cell], out.data[cell]);
    if (!status) return {status, cell};
  }
  return {{}, in.size};
}

}  // namespace

Status SupersonicGas::compile(const ThermophysicalSpec& spec,
                              Span<const TransportedScalarSpec> scalars,
                              SupersonicGas& out) noexcept {
  // A fixed EOS pressure would discard compressible density fluctuations.
  if (spec.fixed_pressure_pa != 0.0) return kLayout;
  SupersonicGas gas;
  auto status = ThermodynamicsPlan::compile(spec, scalars, gas.thermo_);
  if (!status) return status;
  gas.tolerance_ = spec.temperature_relative_tolerance;
  gas.iterations_ = spec.maximum_temperature_iterations;
  out = std::move(gas);
  return {};
}

Status SupersonicGas::conserve(const GasPrimitive& in, GasConserved& out) const noexcept {
  const auto count = thermo_.independent_species_count();
  if (!valid_span(in.fractions, count) || !valid_span(out.species_density, count))
    return kLayout;
  if (!positive(in.pressure_pa)) return kState;
  double h{}, cp{}, r{};
  auto status = thermo_.mixture_enthalpy(in.temperature_k,
      {in.fractions.data, count}, h, cp, r);
  if (!status) return status;
  const double rt = r * in.temperature_k;
  const double rho = in.pressure_pa / rt;
  const auto u = in.velocity;
  const double energy = rho * ((h - rt) + kinetic_energy(u));
  const Real3 momentum{rho * u.x, rho * u.y, rho * u.z};
  if (!positive(rho) || !std::isfinite(energy) || !std::isfinite(momentum.x) ||
      !std::isfinite(momentum.y) || !std::isfinite(momentum.z)) return kState;
  out = {rho, momentum, energy, out.species_density};
  for (std::size_t i = 0; i < count; ++i)
    out.species_density.data[i] = rho * in.fractions.data[i];
  return {};
}

Status SupersonicGas::invert(double energy, double kinetic,
                            Span<const double> fractions, double hint,
                            GasRecovery& out, double& r) const noexcept {
  double lo = thermo_.minimum_temperature();
  double hi = thermo_.maximum_temperature();
  double h{}, cp{};
  auto sample = [&](double t, double& e) {
    const auto status = thermo_.mixture_enthalpy(t, fractions, h, cp, r);
    if (!status) return status;
    e = h - r * t;
    return positive(cp - r) && std::isfinite(e) ? Status{} : kState;
  };
  double lower{}, upper{};
  auto status = sample(lo, lower);
  if (!status) return status;
  status = sample(hi, upper);
  if (!status) return status;
  if (!(upper > lower)) return kInversion;

  // The conserved energy and momenta have already been rounded. Allow only
  // representational error at an endpoint, never a physical energy floor.
  const double noise = 16.0 * std::numeric_limits<double>::epsilon() *
      std::max({kinetic, std::abs(energy), r * lo, 1.0});
  if (energy < lower - noise || energy > upper + noise) return kEnergyRange;
  if (noise >= upper - lower) return kInversion;
  double t = hint > lo && hint < hi ? hint :
      lo + (hi - lo) * ((energy - lower) / (upper - lower));
  t = energy <= lower ? lo : energy >= upper ? hi : std::clamp(t, lo, hi);
  for (std::uint32_t i = 0; i < iterations_; ++i) {
    double e{};
    status = sample(t, e);
    if (!status) return status;
    const double residual = e - energy;
    const double cv = cp - r;
    // Scale by thermal sensitivity, not by the (possibly dominant) kinetic
    // energy or NASA formation offset.
    const double thermal_roundoff = 16.0 * std::numeric_limits<double>::epsilon() *
        std::max({std::abs(energy), std::abs(h), r * t});
    const bool at_bound = (energy <= lower && t == thermo_.minimum_temperature()) ||
                          (energy >= upper && t == thermo_.maximum_temperature());
    if (at_bound || std::abs(residual) <= tolerance_ * cv * t + thermal_roundoff) {
      out.primitive.temperature_k = t;
      out.internal_energy = e;
      out.enthalpy = h;
      out.cp = cp;
      out.gamma = cp / cv;
      out.sound_speed = std::sqrt(out.gamma * r * t);
      return positive(out.sound_speed) ? Status{} : kState;
    }
    if (residual > 0.0) hi = t;
    else lo = t;
    const double next = t - residual / cv;
    t = next > lo && next < hi ? next : lo + 0.5 * (hi - lo);
  }
  return kInversion;
}

Status SupersonicGas::recover(const GasConserved& in, GasRecovery& out,
                             double temperature_hint_k) const noexcept {
  const double rho = in.density;
  const auto count = thermo_.independent_species_count();
  const auto fractions = out.primitive.fractions;
  if (!thermo_.fingerprint() || !valid_span(fractions, count) ||
      !valid_span(in.species_density, count)) return kLayout;
  if (!positive(rho) || !std::isfinite(in.energy_density)) return kState;
  for (std::size_t i = 0; i < count; ++i)
    fractions.data[i] = in.species_density.data[i] / rho;
  const auto m = in.momentum_density;
  const Real3 u{m.x / rho, m.y / rho, m.z / rho};
  const double kinetic = kinetic_energy(u);
  const double e = in.energy_density / rho - kinetic;
  if (!std::isfinite(e)) return kState;
  GasRecovery candidate;
  candidate.primitive.fractions = fractions;
  candidate.primitive.velocity = u;
  double r{};
  auto status = invert(e, kinetic, {fractions.data, count},
                       temperature_hint_k, candidate, r);
  // The original composition check and thermal bounds also apply on retry.
  if (!status && close_remainder(fractions))
    status = invert(e, kinetic, {fractions.data, count},
                    temperature_hint_k, candidate, r);
  if (!status) return status;
  candidate.primitive.pressure_pa = rho * (r * candidate.primitive.temperature_k);
  candidate.mach = std::sqrt(2.0 * kinetic) / candidate.sound_speed;
  if (!positive(candidate.primitive.pressure_pa) || !std::isfinite(candidate.mach))
    return kState;
  out = candidate;
  return {};
}

GasBatch SupersonicGas::conserve(Span<const GasPrimitive> in,
                                Span<GasConserved> out) const noexcept {
  return convert_cells(in, out, [this](const auto& p, auto& u) { return conserve(p, u); });
}

GasBatch SupersonicGas::recover(Span<const GasConserved> in,
                               Span<GasRecovery> out) const noexcept {
  return convert_cells(in, out, [this](const auto& u, auto& p) { return recover(u, p); });
}

}  // namespace hundun
