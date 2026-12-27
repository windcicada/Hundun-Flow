// SPDX-License-Identifier: Apache-2.0
#include "supersonic_face_detail.hpp"
#include "supersonic_sweep_detail.hpp"

#include <cmath>

namespace hundun::detail {
namespace {
constexpr Status kPort{StatusCode::numerical_failure,857U};
}  // namespace

// Symmetric Riemann problem in the local frame of an impermeable plane.
// Freeze gamma only for this normal pressure estimate. No gas state is
// constructed outside the material table. See Hindenlang et al., Eq. (45).
Status wall_flux(const GasFace& q,unsigned d,int side,GasFlux& f) noexcept {
  const double g=q.gamma, a=q.sound_speed;
  if(!(g>1. && a>0. && q.pressure_pa>0.)) return kPort;
  const double m=side*component(q.velocity,d)/a;
  double ratio{}, speed{};
  if(m>0.) {
    // Flow into the wall. The incident shock travels into the gas.
    const double x=.25*(g+1.)*m;
    const double shock=x+std::sqrt(1.+x*x);
    ratio=1.+g*m*shock;
    speed=a*(shock-m);
  } else {
    // Flow away from the wall. A limiting vacuum exerts no pressure.
    const double x=.5*(g-1.)*m;
    ratio=x<=-1.?0.:std::exp((2.*g/(g-1.))*std::log1p(x));
    speed=a*(1.-m);
  }
  const double p=q.pressure_pa*ratio;
  if(!(p>=0. && speed>0.) || !std::isfinite(p) || !std::isfinite(speed)) return kPort;
  // All face fluxes point along the positive axis. The volume update
  // applies the side sign once. Tangential stresses are added separately.
  f.mass=f.energy=0.;
  f.momentum={};
  (d==0?f.momentum.x:d==1?f.momentum.y:f.momentum.z)=p;
  for(std::size_t k=0;k<f.species.size;++k) f.species.data[k]=0.;
  f.left_speed=-speed;
  f.right_speed=speed;
  f.fallback=GasFallback::none;
  return {};
}

}  // namespace hundun::detail
