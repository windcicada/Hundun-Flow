// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "flow_block_inlet_detail.hpp"
#include "flow_block_tangent_detail.hpp"

#include <cmath>
#include <limits>

namespace hundun::detail::block_tangent {

// One mass inlet per cell, identity interior block. The state column y
// already includes h/V and the face area. Its density and species are zero.
struct Impedance {
  Real3 momentum{},velocity{}; // y_m and du(y), per Pa of boundary pressure
  double energy{},eos{},sound{}; // y_E, dp_EOS(y), dc(y)
  double divisor{};
  double trial{},density{},acoustic{}; // inlet pressure row divided by D
  Real3 mid{};

  // dmid is the free change relative to the velocity used in the root.
  // Include u - mid_old when a previous predictor lift is being replaced.
  [[nodiscard]] double known(double dr,double da,Real3 dmid) const noexcept {
    return density*dr+acoustic*da+metric::dot(mid,dmid);
  }

  // extra is the new free velocity correction, e.g. from the pressure
  // gradient change. Exclude the response to y, already in the divisor.
  [[nodiscard]] double pressure(double origin,double dp,Real3 extra={}) const noexcept {
    return origin+trial*dp+metric::dot(mid,extra);
  }

  // Add only the local Schur response to a kg/s row with its free EOS
  // defect already present. Nonlocal gradient coefficients stay external.
  [[nodiscard]] bool adjust(double storage,double origin,double& diagonal,double& rhs,
                            Real3 extra_per_pa={}) const noexcept {
    if(!(divisor>0. && storage>0.)) return false;
    const double scale=storage*eos;
    const double d=diagonal+scale*(trial+metric::dot(mid,extra_per_pa));
    const double b=rhs-scale*origin;
    if(!(d>0.) || !std::isfinite(d) || !std::isfinite(b)) return false;
    diagonal=d;
    rhs=b;
    return true;
  }

  // Apply once to disposable free momentum and energy (or increments).
  // The caller retains the true conservative trial for residual checks.
  [[nodiscard]] bool recover(double dpb,Real3& m,double& e) const noexcept {
    const Real3 v{m.x-momentum.x*dpb,m.y-momentum.y*dpb,m.z-momentum.z*dpb};
    const double w=e-energy*dpb;
    if(!(divisor>0.) || !metric::finite(v) || !std::isfinite(w)) return false;
    m=v;
    e=w;
    return true;
  }
};

// q is the recovered physical gas, not the cell with its pressure replaced
// by the stage iterate. A declined near-sonic root supplies an empty row.
// Count all mass openings on the wet cell before selecting this shortcut.
[[nodiscard]] inline bool impedance(const ThermodynamicsPlan& thermo,const GasCaloric& table,
                                    const GasFace& q,const Inlet& row,unsigned openings,
                                    double h_over_v,Impedance& out) noexcept {
  out={};
  if(openings!=1 || !(row.trial>0. && h_over_v>0.) ||
     row.species!=q.fractions.size) return false;
  Impedance z;
  const auto m=row.momentum;
  z.momentum={h_over_v*m.x,h_over_v*m.y,h_over_v*m.z};
  z.energy=h_over_v*row.energy;
  if(!state(thermo,q,0.,z.momentum,z.energy,[](std::size_t){return 0.;},
            z.eos,z.velocity,&table,&z.sound)) return false;

  // D = 1 + a^T y. Scale the cancellation test by the terms before summing.
  const double a=row.sound*z.sound;
  const Real3 v{row.mid.x*z.velocity.x,row.mid.y*z.velocity.y,row.mid.z*z.velocity.z};
  const double scale=1.+std::abs(a)+std::abs(v.x)+std::abs(v.y)+std::abs(v.z);
  const double d=1.+a+metric::dot(row.mid,z.velocity);
  if(!(d>std::sqrt(std::numeric_limits<double>::epsilon())*scale) ||
     !std::isfinite(d)) return false;
  z.divisor=d;
  z.trial=row.trial/d;
  z.density=row.density/d;
  z.acoustic=row.sound/d;
  z.mid={row.mid.x/d,row.mid.y/d,row.mid.z/d};
  if(!(z.trial>0.) || !std::isfinite(z.trial) || !std::isfinite(z.density) ||
     !std::isfinite(z.acoustic) || !metric::finite(z.mid)) return false;
  out=z;
  return true;
}

}  // namespace hundun::detail::block_tangent
