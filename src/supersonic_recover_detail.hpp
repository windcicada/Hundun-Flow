// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "discrete_inline_detail.hpp"
#include "supersonic.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace hundun::detail {

// Keep a curve local to one inversion or one side of one trace attempt.
// Its composition must stay fixed after the first successful sample.
template<class Plan>
struct CaloricCurve {
  const Plan& plan;
  Span<const double> fractions;
  HUNDUN_POINT Status sample(double t,double& h,double& cp,double& r) noexcept {
    return plan.mixture_enthalpy(t,fractions,h,cp,r);
  }
};

template<>
struct CaloricCurve<ThermodynamicsPlan> {
  const ThermodynamicsPlan& plan;
  Span<const double> fractions;
  double dependent{},gas_constant{};
  std::size_t reference{};

  // Optional fixed-block face reconstruction only (thermo_trace_detail.hpp).
  static inline bool trace_bounds(const ThermodynamicsPlan&) noexcept;
  inline bool trace_sample(double,double,double,double&,double&,double&,double&) noexcept;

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
}  // namespace hundun::detail

namespace hundun::detail::point {

constexpr Status kLayout{StatusCode::invalid_plan, 841U};
constexpr Status kState{StatusCode::numerical_failure, 842U};
constexpr Status kEnergyRange{StatusCode::numerical_failure, 843U};
constexpr Status kInversion{StatusCode::numerical_failure, 844U};

HUNDUN_POINT bool positive(double value) noexcept {
  return value > 0.0 && finite_value(value);
}

HUNDUN_POINT double kinetic_energy(Real3 u) noexcept {
  return 0.5 * (u.x * u.x + u.y * u.y + u.z * u.z);
}

HUNDUN_POINT bool valid_span(Span<double> s, std::size_t count) noexcept {
  return s.size == count && (!count || s.data);
}

// Division by rho and accumulation can put the dependent fraction a few
// ulps below zero in a nearly pure stream. Change only the primitive copy,
// preserving every trace and the transported partial densities.
HUNDUN_POINT bool close_remainder(Span<double> y) noexcept {
  if (y.size < 2) return false;
  FractionSum total{};
  std::size_t major = 0;
  for (std::size_t k = 0; k < y.size; ++k) {
    const double value = y.data[k];
    if (!(value >= 0.0 && value <= 1.0)) return false;
    if (value > y.data[major]) major = k;
    total.add(value);
  }
  // Apply the two-ulp gate to the compensated result. The public caloric
  // plan sums in field order, so make this primitive copy representable
  // in that order, without zeroing an independent trace species.
  const double excess=total.sum-1.;
  if(!(excess>0.) || total.value()-1.>2.*std::numeric_limits<double>::epsilon())
    return false;
  y.data[major]-=excess;
  double check{};
  for(std::size_t k=0;k<y.size;++k) check+=y.data[k];
  if(check>1.) y.data[major]-=check-1.;
  return true;
}

// The default path evaluates both bounds. Only a proven strict interior
// with an in-range hint can omit those samples. Composition admission,
// the actual temperature bracket and every Newton update stay common.
template<bool interior, class Plan>
HUNDUN_POINT Status invert_energy(const Plan& thermo_,double tolerance_,std::uint32_t iterations_,
                            double energy, double kinetic,
                            Span<const double> fractions, double hint,
                            GasRecovery& out, double& r) noexcept {
  double lo = thermo_.minimum_temperature();
  double hi = thermo_.maximum_temperature();
  double h{}, cp{};
  CaloricCurve<Plan> curve{thermo_,fractions};
  auto sample = [&](double t, double& e) {
    const auto status = curve.sample(t,h,cp,r);
    if (!status) return status;
    e = h - r * t;
    return positive(cp - r) && finite_value(e) ? Status{} : kState;
  };
  double t = hint;
  bool at_bound = false;
  if constexpr (!interior) {
    double lower{}, upper{};
    auto status = sample(lo, lower);
    if (!status) return status;
    status = sample(hi, upper);
    if (!status) return status;
    if (!(upper > lower)) return kInversion;

    // The conserved energy and momenta have already been rounded. Allow only
    // representational error at an endpoint, never a physical energy floor.
    const double noise = 16.0 * std::numeric_limits<double>::epsilon() *
        larger(kinetic, ::fabs(energy), r * lo, 1.0);
    if (energy < lower - noise || energy > upper + noise) return kEnergyRange;
    if (noise >= upper - lower) return kInversion;
    t = hint > lo && hint < hi ? hint :
        lo + (hi - lo) * ((energy - lower) / (upper - lower));
    t = energy <= lower ? lo : energy >= upper ? hi : smaller(larger(t, lo), hi);
    // An endpoint seed is accepted on the very first successful sample.
    at_bound = energy <= lower || energy >= upper;
  }
  for (std::uint32_t i = 0; i < iterations_; ++i) {
    double e{};
    const auto status = sample(t, e);
    if (!status) return status;
    const double residual = e - energy;
    const double cv = cp - r;
    // Scale by thermal sensitivity, not by the (possibly dominant) kinetic
    // energy or NASA formation offset.
    const double thermal_roundoff = 16.0 * std::numeric_limits<double>::epsilon() *
        larger(::fabs(energy), ::fabs(h), r * t);
    if (at_bound || ::fabs(residual) <= tolerance_ * cv * t + thermal_roundoff) {
      out.primitive.temperature_k = t;
      out.internal_energy = e;
      out.enthalpy = h;
      out.cp = cp;
      out.gamma = cp / cv;
      out.sound_speed = ::sqrt(out.gamma * r * t);
      return positive(out.sound_speed) ? Status{} : kState;
    }
    if (residual > 0.0) hi = t;
    else lo = t;
    const double next = t - residual / cv;
    t = next > lo && next < hi ? next : lo + 0.5 * (hi - lo);
  }
  return kInversion;
}

template<class Plan>
HUNDUN_POINT Status invert(const Plan& thermo_,double tolerance_,std::uint32_t iterations_,
              double energy, double kinetic,
                            Span<const double> fractions, double hint,
                            GasRecovery& out, double& r) noexcept {
  return invert_energy<false>(thermo_,tolerance_,iterations_,energy,kinetic,
                              fractions,hint,out,r);
}

template<class Plan>
HUNDUN_POINT Status recover(const Plan& thermo_,double tolerance_,std::uint32_t iterations_,
               const GasConserved& in, GasRecovery& out,
                             double temperature_hint_k) noexcept {
  const double rho = in.density;
  const auto count = thermo_.independent_species_count();
  const auto fractions = out.primitive.fractions;
  if (!thermo_.fingerprint() || !valid_span(fractions, count) ||
      !valid_span(in.species_density, count)) return kLayout;
  if (!positive(rho) || !finite_value(in.energy_density)) return kState;
  for (std::size_t i = 0; i < count; ++i)
    fractions.data[i] = in.species_density.data[i] / rho;
  const auto m = in.momentum_density;
  const Real3 u{m.x / rho, m.y / rho, m.z / rho};
  const double kinetic = kinetic_energy(u);
  const double e = in.energy_density / rho - kinetic;
  if (!finite_value(e)) return kState;
  GasRecovery candidate;
  candidate.primitive.fractions = fractions;
  candidate.primitive.velocity = u;
  double r{};
  auto status = invert(thermo_,tolerance_,iterations_,e, kinetic, {fractions.data, count},
                       temperature_hint_k, candidate, r);
  // The original composition check and thermal bounds also apply on retry.
  if (!status && close_remainder(fractions))
    status = invert(thermo_,tolerance_,iterations_,e, kinetic, {fractions.data, count},
                    temperature_hint_k, candidate, r);
  if (!status) return status;
  candidate.primitive.pressure_pa = rho * (r * candidate.primitive.temperature_k);
  candidate.mach = ::sqrt(2.0 * kinetic) / candidate.sound_speed;
  if (!positive(candidate.primitive.pressure_pa) || !finite_value(candidate.mach))
    return kState;
  out = candidate;
  return {};
}

}  // namespace hundun::detail::point
