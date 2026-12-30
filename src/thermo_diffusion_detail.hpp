// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <algorithm>
#include <cstddef>
#include <limits>

namespace hundun::detail {

// Sensible heat only, W/(m K). Species enthalpy belongs to the species
// diffusion flux. Each scheme supplies cp and eddy viscosity at its stencil.
inline double eddy_conductivity(double cp, double mu_t, double pr_t) noexcept {
  return cp * mu_t / pr_t;
}

// rho D_eff in kg/(m s). The caller supplies *eddy* viscosity, not
// total viscosity, at the point used by its own spatial discretization.
inline double schmidt_coefficient(double mu, double mu_t, double sc, double sc_t) noexcept {
  return mu / sc + mu_t / sc_t;
}

template<class Scalar>
inline double schmidt_coefficient(double mu, double mu_t, const Scalar& s) noexcept {
  return schmidt_coefficient(mu, mu_t, s.molecular_schmidt, s.turbulent_schmidt);
}

// The transport order is independent species followed by one closure.
// Neither the discrete gas state nor its thermodynamic backend is owned here.
struct DiffusionSide {
  const double* mass;
  double pressure_pa;
};

inline double mixture_weight(std::size_t ns, const double* y, const double* weights) noexcept {
  double total{}, inverse{};
  for (std::size_t k=0; k<ns; ++k) {
    total+=y[k];
    inverse+=y[k]/weights[k];
  }
  return 1./(inverse+(1.-total)/weights[ns]);
}

// Interpolate already admissible compositions. Account only for rounding
// of the convex mean; never change either cell or a trace species.
inline bool diffusion_composition(std::size_t ns, const double* a, const double* b,
                                  double right, double* y) noexcept {
  double sum{};
  for (std::size_t k=0; k<ns; ++k) {
    y[k]=right==.5?.5*(a[k]+b[k]):(1.-right)*a[k]+right*b[k];
    sum+=y[k];
  }
  if (sum>1.) {
    if (sum-1.>(ns+2)*std::numeric_limits<double>::epsilon()) return false;
    auto& major=*std::max_element(y,y+ns);
    major-=sum-1.;
    sum=0.;
    for (std::size_t k=0; k<ns; ++k) sum+=y[k];
    if (sum>1. || major<0.) return false;
  }
  y[ns]=1.-sum;
  return true;
}

// Raw mixture-averaged diffusion in kg/(m^2 s), positive toward b.
// diff supplies the physical normal derivative on mapped grids. For a
// Cartesian face retain the jump until the final division by spacing.
// The result is the mass drift BEFORE barycentric correction; turbulent
// fluxes are independently conservative and may be added to raw.
template<class Derivative>
inline double mixture_diffusion_flux(
    std::size_t ns, const double* weights, const double* diffusion,
    DiffusionSide a, DiffusionSide b, const Derivative& diff, double rho,
    double right, const double* y, double* raw) noexcept {
  const double wa=mixture_weight(ns,a.mass,weights);
  const double wb=mixture_weight(ns,b.mass,weights);
  const double w=right==.5?2.*wa*wb/(wa+wb):1./((1.-right)/wa+right/wb);
  const double jump=b.pressure_pa-a.pressure_pa;
  const double dp=(diff.mapped()?diff(ns+1,jump):jump)/
      ((1.-right)*a.pressure_pa+right*b.pressure_pa);
  double sum{}, dxsum{};
  for (std::size_t k=0; k<=ns; ++k) {
    const double x=y[k]*w/weights[k];
    double delta=-dxsum;
    if (k<ns) {
      delta=(b.mass[k]*wb-a.mass[k]*wa)/weights[k];
      if (diff.mapped()) delta=diff(k+1,delta);
    }
    dxsum+=delta;
    raw[k]=-rho*diffusion[k]*(weights[k]/w)*(delta+(x-y[k])*dp)/(diff.mapped()?1.:diff.spacing);
    sum+=raw[k];
  }
  return sum;
}

inline double barycentric_flux(double raw, double y, double sum) noexcept {
  return raw-y*sum;
}

}  // namespace hundun::detail
