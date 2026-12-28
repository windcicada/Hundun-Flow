// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "supersonic_face_detail.hpp"
#include "supersonic_recover_detail.hpp"

#include <algorithm>
#include <cmath>

namespace hundun::detail::point {

// Monotonized central slope on one Cartesian line.
HUNDUN_POINT double limited(double back, double ahead, double dx) noexcept {
  if ((back <= 0. && ahead >= 0.) || (back >= 0. && ahead <= 0.)) return 0.;
  const double magnitude = smaller(2.*::fabs(back), 2.*::fabs(ahead),
                                     0.5*::fabs(back + ahead));
  return ::copysign(magnitude / dx, back);
}

template<class Plan>
HUNDUN_POINT unsigned trace(const Plan& plan, const GasStencil& stencil,
                     bool from_left, Span<double> y, GasFace& out) noexcept {
  const auto j = stencil.left + (from_left ? 0 : 1);
  const auto& b = stencil.cells.data[j-1];
  const auto& q = stencil.cells.data[j];
  const auto& f = stencil.cells.data[j+1];
  const auto d = stencil.axis;
  const auto* widths=stencil.widths;
  const double dx = widths?widths[j]:stencil.spacing;
  const double left=widths ? .5*(widths[j-1]+dx) : dx;
  const double right=widths ? .5*(dx+widths[j+1]) : dx;
  const double h=stencil.limiter_length>0. ? dx/stencil.limiter_length : 0.;
  auto gradient=[&](double back,double ahead,double scale=0.) {
    if(!widths && (!h || !scale)) return limited(back,ahead,dx);
    const double central=(right*(back/left)+left*(ahead/right))/(left+right);
    double mc=0.;
    if((back>0. && ahead>0.) || (back<0. && ahead<0.))
      mc=::copysign(smaller(2.*::fabs(back)/dx,2.*::fabs(ahead)/dx,
                                 ::fabs(central)),back);
    // Optional relaxation of weak waves. The scale of the squared
    // increment vanishes as dx^3. Species always retain their MC slopes.
    if(!h || !scale) return mc;
    const double x=back*(dx/left), y=ahead*(dx/right);
    const double eps2=h*h*h*scale*scale;
    if(!(eps2>0.) || !finite_value(2.*eps2)) return mc;
    const double weight=2.*eps2/(x*x+y*y+2.*eps2);
    return mc+weight*(central-mc);
  };
  const double z = q.density * q.sound_speed;
  const double c2 = q.sound_speed * q.sound_speed;
  const double dpb = q.pressure_pa - b.pressure_pa;
  const double dpf = f.pressure_pa - q.pressure_pa;
  const double dub = component(q.velocity, d) - component(b.velocity, d);
  const double duf = component(f.velocity, d) - component(q.velocity, d);
  const double plus = gradient(dpb + z*dub, dpf + z*duf, q.pressure_pa);
  const double minus = gradient(dpb - z*dub, dpf - z*duf, q.pressure_pa);
  const double dp = 0.5*(plus + minus);
  const double du = 0.5*(plus - minus) / z;
  const double drho = dp / c2 + gradient(q.density - b.density - dpb/c2,
                                          f.density - q.density - dpf/c2, q.density);
  auto slope = [&](unsigned axis) {
    if (axis == d) return du;
    const double v = component(q.velocity, axis);
    return gradient(v - component(b.velocity, axis), component(f.velocity, axis) - v, q.sound_speed);
  };
  const Real3 dv{slope(0), slope(1), slope(2)};
  // For the same cut and stencil the two traces of a donor use equal
  // and opposite partial density increments.
  double offset = (from_left ? 0.5 : -0.5) * dx;
  for (unsigned cut = 0; cut < 8; ++cut, offset *= 0.5) {
    const double rho = q.density + offset*drho;
    const double p = q.pressure_pa + offset*dp;
    if (!(rho > 0. && p > 0.)) continue;
    const Real3 v{q.velocity.x + offset*dv.x, q.velocity.y + offset*dv.y,
                  q.velocity.z + offset*dv.z};
    if (y.size) {
      const double half = ::fabs(offset);
      const double low = q.density - half*drho, high = q.density + half*drho;
      if (!(low > 0. && high > 0.)) continue;
      double increase{}, decrease{};
      auto increment = [&](double l, double m, double r) {
        const double back = m-l, ahead = r-m;
        const double delta = half*gradient(b.density*back,f.density*ahead);
        // Bound Y on both sides using each face density. Positive and
        // negative increments are then balanced without growing either.
        const double size = smaller(::fabs(delta),low*::fabs(back),
                                      high*::fabs(ahead));
        if (delta > 0.) increase += size;
        else decrease += size;
        return ::copysign(size,delta);
      };
      double sb{}, sq{}, sf{};
      for (std::size_t k = 0; k < y.size; ++k) {
        const double l=b.fractions.data[k], m=q.fractions.data[k], r=f.fractions.data[k];
        sb+=l;
        sq+=m;
        sf+=r;
        y.data[k] = increment(l,m,r);
      }
      // Limiting only the transported fractions can give a constant
      // balance species a large residual slope, even at a local minimum.
      increment(1.-sb,1.-sq,1.-sf);
      const double up = increase > decrease ? decrease/increase : 1.;
      const double down = decrease > increase ? increase/decrease : 1.;
      for (std::size_t k = 0; k < y.size; ++k) {
        const double dy = y.data[k] * (y.data[k] > 0. ? up : down);
        // At a limiting slope the exact trace equals the neighbor. A
        // multiply/divide round trip can otherwise turn zero into a negative
        // trace and needlessly halve every component of this reconstruction.
        const double center=q.fractions.data[k];
        const double neighbor=(from_left?f:b).fractions.data[k];
        const double change=(from_left?dy:-dy)/rho;
        y.data[k]=::fabs(change)>=::fabs(neighbor-center)?neighbor:center+change;
      }
    }
    const Span<const double> composition{y.data, y.size};
    double h{}, cp{}, r{};
    // Mixture gas constant is independent of temperature. The shared plan
    // also validates the complete simplex including the balance species.
    if (!plan.mixture_enthalpy(q.temperature_k, composition, h, cp, r) &&
        (!close_remainder(y) ||
         !plan.mixture_enthalpy(q.temperature_k, composition, h, cp, r))) continue;
    const double t = p / (rho*r);
    if (!plan.mixture_enthalpy(t, composition, h, cp, r)) continue;
    const double gamma = cp / (cp - r);
    const double energy = rho*((h - r*t) + 0.5*(v.x*v.x + v.y*v.y + v.z*v.z));
    if (!finite_value(energy)) continue;
    out = {rho, p, t, v, energy, ::sqrt(gamma*p/rho), gamma, composition};
    return cut;
  }
  out = q;
  return 8;
}

}  // namespace hundun::detail::point
