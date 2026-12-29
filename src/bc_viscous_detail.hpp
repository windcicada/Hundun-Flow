// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "bc_solid_detail.hpp"
#include "supersonic_viscous_detail.hpp"

#include <algorithm>
#include <cmath>

namespace hundun::detail::metric {

struct WallDiffusion {
  Real3 traction_pa{};  // viscous force on gas per area, including normal stress
  double heat_in_w_m2{},rate_m_s{}; // heat into gas, one-sided rate before A/V
};

// Append to the outward pressure flux of a stationary, impermeable,
// noncatalytic no-slip wall. Wall temperature zero denotes insulation.
// Construct the metric from the gas centre to the face, never a ghost.
[[nodiscard]] inline Status add_no_slip(const Face& face,const ViscousCell& cell,
                                        double wall_k,const FaceMaterial& material,
                                        GasFlux& flux,WallDiffusion& out) noexcept {
  constexpr Status failure{StatusCode::numerical_failure,870U};
  const auto& q=cell.state;
  const double area=std::sqrt(dot(face.area,face.area));
  const double mu=material.molecular.viscosity;
  const double lambda=material.molecular.conductivity;
  if (!(area>0. && face.coefficient>0. && wall_k>=0. && q.density>0. &&
        q.pressure_pa>0. && q.temperature_k>0. && q.gamma>1. && mu>=0. && lambda>=0.) ||
      !std::isfinite(area) || !std::isfinite(face.coefficient) ||
      !std::isfinite(wall_k) || !std::isfinite(lambda)) return failure;
  const double h=area/face.coefficient;
  const Real3 n{face.area.x/area,face.area.y/area,face.area.z/area};
  // Constant wall data have no tangential derivatives. Stokes' law
  // then gives mu (I + nn^T/3) du/dn, with du/dn = -u_P/h.
  const auto u=q.velocity;
  const double third=dot(u,n)/3.,scale=-mu/h;
  const Real3 tau{scale*(u.x+third*n.x),scale*(u.y+third*n.y),scale*(u.z+third*n.z)};
  const double heat=wall_k>0.?wall_conduction(lambda,h,q.temperature_k,wall_k).inward_w_m2:0.;
  // Gas-side rho cv even when transport properties are evaluated at Tw.
  const double thermal=wall_k>0.?lambda*(q.gamma-1.)*q.temperature_k/q.pressure_pa:0.;
  const double rate=std::max((4./3.)*mu/q.density,thermal)/h;
  const auto momentum=difference(flux.momentum,tau);
  if (!finite(momentum) || !std::isfinite(flux.energy-heat) ||
      !std::isfinite(rate) || !std::isfinite(h)) return failure;
  flux.momentum=momentum;
  flux.energy-=heat; // zero wall velocity, no viscous work or species transport
  out={tau,heat,rate};
  return {};
}

[[nodiscard]] inline Status add_no_slip(const Face& face,const ViscousCell& cell,
                                        double wall_k,const GasTransport& tr,
                                        GasFlux& flux,WallDiffusion& out) noexcept {
  if (!(wall_k>=0.) || !std::isfinite(wall_k)) return {StatusCode::numerical_failure,870U};
  const auto& q=cell.state;
  FaceMaterial m{};
  const auto status=tr.properties(q.pressure_pa,wall_k>0.?wall_k:q.temperature_k,
                                  q.fractions,m.molecular,m.density);
  if (!status) return status;
  return add_no_slip(face,cell,wall_k,m,flux,out);
}

}  // namespace hundun::detail::metric
