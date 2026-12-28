// SPDX-License-Identifier: Apache-2.0
#include "supersonic_recover_detail.hpp"

namespace hundun {
namespace detail {
template<>
struct CaloricCurve<ThermodynamicsPlan> {
  const ThermodynamicsPlan& plan;
  Span<const double> fractions;
  double dependent{},gas_constant{};
  std::size_t reference{};

  Status sample(double t,double& h,double& cp,double& r) noexcept {
    if(gas_constant>0.) {
      r=gas_constant;
      return plan.mixture_properties<true>(t,reference,fractions,dependent,h,cp,r);
    }
    auto status=plan.composition(fractions,dependent);
    if(!status) return status;
    reference=plan.mixture_reference(fractions,dependent);
    status=plan.mixture_properties<false>(t,reference,fractions,dependent,h,cp,r);
    if(status) gas_constant=r;
    return status;
  }
};
}  // namespace detail
namespace {
using detail::point::kLayout;
using detail::point::kState;
using detail::point::positive;
using detail::point::valid_span;
using detail::point::kinetic_energy;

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

Status SupersonicGas::recover(const GasConserved& in, GasRecovery& out,
                             double temperature_hint_k) const noexcept {
  return detail::point::recover(thermo_,tolerance_,iterations_,in,out,temperature_hint_k);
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
