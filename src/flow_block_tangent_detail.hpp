// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "flow_block_flux_detail.hpp"
#include "thermo_caloric_detail.hpp"

#include <cmath>

namespace hundun::detail::block_tangent {

// The polynomial index is the transported slot, closure last. The caller
// exports the table once, outside cell, face and pressure loops.
inline double heat(const GasCaloric::Polynomial& species,double t,double& slope) noexcept {
  const auto* a=t<=species.split?species.low:species.high;
  slope=species.gas*(((4.*a[4]*t+3.*a[3])*t+2.*a[2])*t+a[1]);
  double h{},cp{},r{};
  GasCaloric::sample(species,t,h,cp,r);
  return cp;
}

// Pressure and donor velocity on the physical conserved state, not at
// a prescribed trial pressure. Supply dZ(k) before subtracting Y_k*d(rho).
// Sound is optional, but if requested it includes both dT and composition.
template<class Partial>
[[nodiscard]] inline bool state(const ThermodynamicsPlan& thermo,const GasFace& q,
                               double dr,Real3 dm,double de,Partial dz,
                               double& pressure,Real3& du,
                               const GasCaloric* table=nullptr,double* sound=nullptr) noexcept {
  const auto n=q.fractions.size;
  const double rho=q.density,t=q.temperature_k;
  if(!(rho>0.) || n!=thermo.independent_species_count() || (n && !q.fractions.data)) return false;
  double slope0{},slope{},cp0{},dc{},dg{};
  if(sound) {
    if(!table || !table->data || table->count!=n || table->id!=thermo.fingerprint() ||
       !(t>=table->lower && t<=table->upper && q.pressure_pa>0. &&
         q.sound_speed>0. && q.gamma>1.)) return false;
    cp0=heat(table->data[n],t,slope0);
    slope=slope0;
  }
  const auto u=q.velocity;
  du={(dm.x-u.x*dr)/rho,(dm.y-u.y*dr)/rho,(dm.z-u.z*dr)/rho};
  const double energy=de-metric::dot(u,dm)+(metric::dot(u,u)-q.energy_density/rho)*dr;
  pressure=(q.gamma-1.)*energy+q.pressure_pa*dr/rho;
  for(std::size_t k=0;k<n;++k) {
    const double y=q.fractions.data[k];
    const double partial=dz(k)-y*dr;
    if(sound && (y || partial)) {
      double ds{};
      const double cp=heat(table->data[k],t,ds);
      slope+=y*(ds-slope0);
      dc+=partial*(cp-cp0);
    }
    if(!partial) continue;
    double dh{},gas{};
    if(!thermo.independent_species_enthalpy_difference(k,t,dh) ||
       !thermo.independent_species_gas_constant_difference(k,gas)) return false;
    pressure+=partial*(q.gamma*t*gas-(q.gamma-1.)*dh);
    if(sound) dg+=partial*gas;
  }
  if(!std::isfinite(pressure) || !metric::finite(du)) return false;
  if(sound) {
    // dc and dg hold rho times the composition part of dcp and dR.
    const double rho_r=q.pressure_pa/t;
    const double specific=pressure/q.pressure_pa-dr/rho;
    const double dt=t*(specific-dg/rho_r);
    const double b=q.gamma-1.;
    const double dgamma=b*(q.gamma*dg-b*(dc+rho*slope*dt))/rho_r;
    *sound=.5*q.sound_speed*(specific+dgamma/q.gamma);
    if(!std::isfinite(*sound)) return false;
  }
  return true;
}

[[nodiscard]] inline bool state(const ThermodynamicsPlan& thermo,const GasFace& q,
                               const GasConserved& change,double& pressure,Real3& du,
                               const GasCaloric* table=nullptr,double* sound=nullptr) noexcept {
  const auto z=change.species_density;
  if(z.size!=q.fractions.size || (z.size && !z.data)) return false;
  return state(thermo,q,change.density,change.momentum_density,change.energy_density,
               [&](std::size_t k){return z.data[k];},pressure,du,table,sound);
}

// All quantities are variations. mid is the derivative of the actual velocity
// interpolated at this stage (du for a coupled state). A predictor lift, if
// present, is differentiated by the caller. Pressure is an independent unknown.
struct Direction {
  const GasConserved& delta;
  Real3 mid;
  double pressure;
  Real3 gradient;
  double sound;
};

// Same donor branch as ProjectionFaces::physical, implicit inviscid part only.
// S points from p to q. Unlike the primitive flux callback this returns rates
// already integrated over S: kg/s, N, W, kg/s. Reassemble after a sign change.
[[nodiscard]] inline bool face(const metric::ProjectionFaces& model,const metric::Panel& f,
                              const metric::ProjectionFlux& base,const Direction& left,
                              const Direction& right,GasFlux& flux,double& volume,double& dp) noexcept {
  const auto& b=model.s.mesh.grid;
  const auto s=f.face.area;
  const auto d=metric::difference(b.centre[f.q],b.centre[f.p]);
  if(!model.imex || !model.coupled || model.centered || model.reduced ||
     !b.wet[f.p] || !b.wet[f.q] || !(metric::dot(s,d)>0.) || !(base.pressure>0.)) return false;
  const double area=std::sqrt(metric::dot(s,s));
  const double t=metric::weight(b,f);
  if(!(t>=0. && t<=1.)) return false;
  const auto& l=model.s.face[f.p];
  const auto& r=model.s.face[f.q];
  const double sound=(1.-t)*l.sound_speed+t*r.sound_speed;
  const double dsound=(1.-t)*left.sound+t*right.sound;
  if(!(sound>0. && l.density>0. && r.density>0.)) return false;

  // J/rho_H = sum_i w_i * ((p_N-p_P) - grad(p)_i.d) / rho_i.
  // Differentiate the compact filter, not the auxiliary Schur mobility.
  const double jump=model.p[f.q]-model.p[f.p];
  const double dj=right.pressure-left.pressure;
  const auto term=[&](int i,double rho,const Direction& v) {
    const double a=jump-metric::dot(model.gradient[i],d);
    const double da=dj-metric::dot(v.gradient,d);
    return (da-a*(v.delta.density/rho+dsound/sound))/rho;
  };
  volume=(1.-t)*metric::dot(s,left.mid)+t*metric::dot(s,right.mid)-
         .5*area*((1.-t)*term(f.p,l.density,left)+t*term(f.q,r.density,right))/sound;
  const auto x=metric::difference(f.face.centre,b.centre[f.p]);
  const Real3 skew{x.x-t*d.x,x.y-t*d.y,x.z-t*d.z};
  dp=left.pressure+t*dj+metric::dot(left.gradient,skew)+
     t*metric::dot(metric::difference(right.gradient,left.gradient),skew);

  // F = Q U_D + (0, S p_f, Q p_f, 0). No net-mass division, including
  // at zero velocity where the existing owner-side branch is selected.
  const bool owner=base.normal_velocity>=0.;
  const auto& q=owner?l:r;
  const auto& du=owner?left.delta:right.delta;
  const auto z=du.species_density;
  const auto y=flux.species;
  if(z.size!=q.fractions.size || z.size!=y.size ||
     (y.size && (!z.data || !q.fractions.data || !y.data || y.data==z.data ||
                 y.data==q.fractions.data))) return false;
  const double flow=area*base.normal_velocity;
  const double part=q.density*volume;
  const auto m=du.momentum_density;
  flux={};
  flux.species=y;
  flux.mass=part+flow*du.density;
  flux.momentum={part*q.velocity.x+flow*m.x+s.x*dp,part*q.velocity.y+flow*m.y+s.y*dp,
                 part*q.velocity.z+flow*m.z+s.z*dp};
  flux.energy=(q.energy_density+base.pressure)*volume+flow*(du.energy_density+dp);
  for(std::size_t k=0;k<z.size;++k) {
    y.data[k]=part*q.fractions.data[k]+flow*z.data[k];
    if(!std::isfinite(y.data[k])) return false;
  }
  return std::isfinite(volume) && std::isfinite(dp) && std::isfinite(flux.mass) &&
         metric::finite(flux.momentum) && std::isfinite(flux.energy);
}

}  // namespace hundun::detail::block_tangent
