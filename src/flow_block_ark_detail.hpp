// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "discrete_acoustic_detail.hpp"
#include "discrete_inline_detail.hpp"
#include "supersonic.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace hundun::detail::block_ark {

// Per-cell rates are signed divergences divided by volume, in the order
// rho, momentum[3], rho E, independent partial densities. Stage arrays and
// the start of the transport substep remain immutable, even after failure.
inline bool finite_flow(const GasConserved& u) noexcept {
  const auto m=u.momentum_density;
  return std::isfinite(u.density) && std::isfinite(m.x) && std::isfinite(m.y) &&
         std::isfinite(m.z) && std::isfinite(u.energy_density) &&
         (!u.species_density.size || u.species_density.data);
}

// A cheap precheck only. Formation energy can be negative. Apply the same
// two-ulp eligibility gate as point::close_remainder only to the omitted
// fraction. The original gas.recover must still validate the EOS and any
// roundoff repair in its primitive scratch. Never edit conserved species.
[[nodiscard]] inline bool admissible(const GasConserved& u) noexcept {
  if(!(u.density>0.) || !finite_flow(u)) return false;
  const auto y=u.species_density;
  point::FractionSum sum;
  for(std::size_t k=0;k<y.size;++k) {
    const double partial=y.data[k];
    if(!(partial>=0. && partial<=u.density)) return false;
    sum.add(partial/u.density);
  }
  return sum.sum<=1. ||
         (y.size>=2 && sum.value()-1.<=2.*std::numeric_limits<double>::epsilon());
}

// The caller supplies a distinct trial buffer, including its species span.
// A failed trial can contain a partial result and must be discarded.
template<class Value>
inline bool write_trial(const GasConserved& from,GasConserved& out,Value value) noexcept {
  const auto src=from.species_density,dst=out.species_density;
  if(&from==&out || src.size!=dst.size ||
     (src.size && (!src.data || !dst.data || src.data==dst.data))) return false;
  const auto m=from.momentum_density;
  out.density=value(from.density,0);
  out.momentum_density={value(m.x,1),value(m.y,2),value(m.z,3)};
  out.energy_density=value(from.energy_density,4);
  for(std::size_t k=0;k<src.size;++k) dst.data[k]=value(src.data[k],5+k);
  return finite_flow(out);
}

// B is an algebraic right-hand side. A negative component of B need not
// imply a negative component of the physical state B+h*(full-slow).
[[nodiscard]] inline bool known(unsigned level,double dt,const GasConserved& from,
                                const double* full0,const double* slow0,
                                const double* full1,const double* slow1,
                                GasConserved& out) noexcept {
  if(level>2 || !(dt>0.) || !std::isfinite(dt) || (level && (!full0 || !slow0)) ||
     (level==2 && (!full1 || !slow1))) return false;
  if(!write_trial(from,out,[&](double x,std::size_t k) {
    if(!level) return x;
    return ark::known(level,x,dt,full0[k],slow0[k],
                      level==2?full1[k]:0.,level==2?slow1[k]:0.);
  })) return false;
  const auto y=out.species_density;
  for(std::size_t k=0;k<y.size;++k) if(!std::isfinite(y.data[k])) return false;
  return true;
}

// Equal explicit and implicit output weights multiply each full physical
// rate once. No extra correction and no dependence on a saved last stage.
[[nodiscard]] inline bool accept(double dt,const GasConserved& from,const double* full0,
                                 const double* full1,const double* full2,
                                 GasConserved& out) noexcept {
  if(!(dt>0.) || !std::isfinite(dt) || !full0 || !full1 || !full2) return false;
  return write_trial(from,out,[&](double x,std::size_t k) {
    return ark::accept(x,dt,full0[k],full1[k],full2[k]);
  }) && admissible(out);
}

// Dimensionless max for reporting only. Use last-stage sound speed and
// absolute pressure. Include the change of the omitted partial density.
[[nodiscard]] inline double difference(const GasConserved& last,const GasConserved& accepted,
                                       double sound,double pressure) noexcept {
  constexpr double bad=std::numeric_limits<double>::infinity();
  const double rho=last.density;
  const auto a=last.species_density,b=accepted.species_density;
  if(!(rho>0. && accepted.density>0. && sound>0. && pressure>0.) ||
     !std::isfinite(sound) || !std::isfinite(pressure) || a.size!=b.size ||
     !finite_flow(last) || !finite_flow(accepted)) return bad;
  const auto m=last.momentum_density,n=accepted.momentum_density;
  const double dm=std::hypot(n.x-m.x,n.y-m.y,n.z-m.z);
  const double de=std::abs(accepted.energy_density-last.energy_density);
  double balance=accepted.density-rho;
  double mass=std::abs(balance);
  for(std::size_t k=0;k<a.size;++k) {
    const double dy=b.data[k]-a.data[k];
    if(!std::isfinite(dy)) return bad;
    mass=std::max(mass,std::abs(dy));
    balance-=dy;
  }
  return std::max({std::max(mass,std::abs(balance))/rho,(dm/rho)/sound,
                   de/std::max(pressure,std::abs(last.energy_density))});
}

}  // namespace hundun::detail::block_ark
