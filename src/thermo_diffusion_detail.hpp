// SPDX-License-Identifier: Apache-2.0
#pragma once

namespace hundun::detail {

// rho D_eff in kg/(m s). The caller supplies *eddy* viscosity, not
// total viscosity, at the point used by its own spatial discretization.
inline double schmidt_coefficient(double mu, double mu_t, double sc, double sc_t) noexcept {
  return mu / sc + mu_t / sc_t;
}

template<class Scalar>
inline double schmidt_coefficient(double mu, double mu_t, const Scalar& s) noexcept {
  return schmidt_coefficient(mu, mu_t, s.molecular_schmidt, s.turbulent_schmidt);
}

}  // namespace hundun::detail
