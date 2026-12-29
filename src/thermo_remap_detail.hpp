// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "discrete_trace_detail.hpp"

namespace hundun::detail::remap {

// U is the conserved carrier. C [J/m^3] is the signed difference
// between its internal energy and the single-temperature reference.
// Pass this read-only view to recover() and gas_face(), never to the
// conservative update. Mass storage is borrowed from U.
inline GasConserved resolved(GasConserved u,double c) noexcept {
  u.energy_density-=c;
  return u;
}

struct Image {
  double internal{},pressure{},extra{}; // I, Pi and passively transported C
  double material{},wave{};            // unsigned signals, as in ThermalJump

  static constexpr std::size_t width=5;
  void pack(double* out) const noexcept {
    out[0]=internal;out[1]=pressure;out[2]=extra;out[3]=material;out[4]=wave;
  }
  static Image unpack(const double* in) noexcept {
    return {in[0],in[1],in[2],in[3],in[4]};
  }

  double blend(double passive,double reconstructed) const noexcept {
    if (wave==0.) return reconstructed;
    const double scale=std::max(material,wave);
    const double a=material/scale,b=wave/scale;
    return passive+(a*a/(a*a+b*b))*(reconstructed-passive);
  }

  void apply(double weight,const Image& f) noexcept {
    internal+=weight*f.internal;
    pressure+=weight*f.pressure;
    extra+=weight*f.extra;
    material+=std::abs(weight)*f.material;
    wave+=std::abs(weight)*f.wave;
  }
};

inline Image start(const GasConserved& u,double pressure,double c) noexcept {
  const auto m=u.momentum_density;
  return {u.energy_density-.5*(m.x*m.x+m.y*m.y+m.z*m.z)/u.density,pressure,c};
}

// One accepted advective contribution. For a two-sided fan sum both
// contributions with their own signed volume rates and specific C [J/kg].
// v is the resolved trace. Add result.extra to its total energy flux
// exactly once. Pressure work, heat and molecular diffusion stay outside
// this image. a and b are centres for the material/compression sensor.
inline Image transfer(const GasFace& a,const GasFace& b,const GasFace& v,
                      double volume,double specific) noexcept {
  const double extra=volume*v.density*specific;
  const auto u=v.velocity;
  const double energy=v.energy_density-.5*v.density*(u.x*u.x+u.y*u.y+u.z*u.z);
  const double na=a.pressure_pa/a.temperature_k,nb=b.pressure_pa/b.temperature_k;
  const double x=.5*(a.temperature_k+b.temperature_k)*(nb-na);
  const double y=.5*(na+nb)*(b.temperature_k-a.temperature_k);
  const double jump=((x<0. && y>0.) || (x>0. && y<0.))?
                    2.*std::min(std::abs(x),std::abs(y)):0.;
  return {volume*energy+extra,volume*v.pressure_pa,extra,std::abs(volume)*jump,
          std::abs(volume)*std::abs(b.pressure_pa-a.pressure_pa)};
}

struct Donor {
  const GasFace& state;
  double extra; // C per volume
};

// Uniform MUSCL line, one transported material coordinate. back and
// ahead follow the positive logical axis even for a negative face.
// Use the same MC operator and cut as the accepted species trace.
// Limit departure from the tangent in (Y,p/rho) at the donor, not C
// alone. A two-feed contact is affine in its feed mass fraction here.
[[nodiscard]] inline bool carry(const ThermodynamicsPlan& plan,Donor back,Donor center,
                                Donor ahead,const GasFace& face,int sign,unsigned cuts,
                                double& specific) noexcept {
  const auto& q=center.state;
  const double base=center.extra/q.density;
  if (cuts>=8) {
    specific=base;
    return std::isfinite(base);
  }
  auto departure=[&](const GasFace& v) {
    const double dt=v.temperature_k-q.temperature_k;
    if (dt==0.) return 0.;
    double h{},cp{},r{};
    if (!plan.mixture_enthalpy(q.temperature_k,v.fractions,h,cp,r))
      return std::numeric_limits<double>::quiet_NaN();
    const auto u=v.velocity;
    const double e=v.energy_density/v.density-.5*(u.x*u.x+u.y*u.y+u.z*u.z);
    return e-(h-r*q.temperature_k)-r*dt/(q.gamma-1.);
  };
  const double left=back.state.density,right=ahead.state.density;
  const double dl=base-back.extra/left-departure(back.state);
  const double dr=ahead.extra/right-base+departure(ahead.state);
  const double change=sign*(face.density-q.density);
  if (!std::isfinite(dl+dr) || std::abs(change)>=q.density) return false;
  const double inc=(.5/(1u<<cuts))*point::limited(left*dl,right*dr,1.);
  const double step=std::min({std::abs(inc),(q.density-change)*std::abs(dl),
                              (q.density+change)*std::abs(dr)});
  const double value=base+sign*std::copysign(step,inc)/face.density-departure(face);
  const auto& near=sign>0?ahead.state:back.state;
  specific=transfer(q,near,face,1.,0.).blend(base,value);
  return std::isfinite(specific);
}

// rho and y come from advection of ALL partial densities with the same
// weights as image. y is scratch, never an alias of transported masses.
// Rebuild C from the advective image only. The mechanical pressure must
// still be recovered from the actual conservative update and C.
[[nodiscard]] inline bool moment(const ThermodynamicsPlan& plan,double rho,Span<double> y,
                                 const Image& image,double& next) noexcept {
  if (!(rho>0. && image.pressure>0. && image.material>=0. && image.wave>=0.) ||
      !std::isfinite(image.material) || !std::isfinite(image.wave) ||
      !std::isfinite(image.extra)) return false;
  const Span<const double> composition{y.data,y.size};
  double h{},cp{},r{};
  auto sample=[&](double t){return plan.mixture_enthalpy(t,composition,h,cp,r);};
  if (!sample(plan.minimum_temperature()) &&
      (!point::close_remainder(y) || !sample(plan.minimum_temperature()))) return false;
  const double t=image.pressure/(rho*r);
  if (!sample(t)) return false;
  const double mixed=image.internal-rho*(h-r*t);
  const double value=image.blend(image.extra,mixed);
  if (!std::isfinite(value)) return false;
  next=value;
  return true;
}

}  // namespace hundun::detail::remap
