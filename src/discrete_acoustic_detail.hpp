// SPDX-License-Identifier: Apache-2.0
#pragma once

namespace hundun::detail::ark {

// Giraldo, Kelly & Constantinescu (2013), eq. (3.10), ARK2(2,3,2).
// Stages are numbered 0, 1, 2. Rates include the sign of the divergence.
inline constexpr double root_two = 1.4142135623730950488;
inline constexpr double gamma_ark = 1. - .5 * root_two;
inline constexpr double alpha = (3. + 2. * root_two) / 6.;
inline constexpr double d = .25 * root_two;

constexpr double weight(unsigned stage) { return stage == 2 ? gamma_ark : d; }
constexpr double diagonal(unsigned stage) { return stage == 0 ? 0. : gamma_ark; }
constexpr double abscissa(unsigned stage) {
  return stage == 0 ? 0. : (stage == 1 ? 2. * gamma_ark : 1.);
}

// Fixed base for an implicit stage. Add h * (full - slow) once, from
// this base, for each trial. No sign assumption on the split coefficients.
template <class T>
constexpr T known(unsigned stage, T start, double dt, T full0, T slow0,
                  T full1, T slow1) {
  if (stage == 0) return start;
  if (stage == 1) return start + (dt * gamma_ark) * (full0 + slow0);
  return start + dt * (d * (full0 + full1) + (1. - alpha - d) * slow0 +
                       (alpha - d) * slow1);
}

// Equal implicit/explicit weights allow accumulation of the physical
// flux. In the additive method the last stage is not the accepted state.
template <class T>
constexpr T accept(T start, double dt, T full0, T full1, T full2) {
  return start + dt * (d * (full0 + full1) + gamma_ark * full2);
}

constexpr double upwind(double flow, double left, double right) {
  return flow * (flow >= 0. ? left : right);
}

// Algebraic reference on a uniform line. Arguments are velocities,
// pressure jumps and a positive face acoustic impedance. Includes stage 0.
constexpr double normal(double left, double right, double jump,
                        double integrated_gradient, double impedance) {
  return .5 * (left + right) - .5 * (jump - integrated_gradient) / impedance;
}

}  // namespace hundun::detail::ark
