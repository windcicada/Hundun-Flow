// SPDX-License-Identifier: Apache-2.0
#include "supersonic_case_detail.hpp"
#include "breakup_parcel_detail.hpp"
#include <algorithm>
#include <cmath>

namespace hundun::detail {
namespace {
constexpr double pi=3.141592653589793238462643383279502884;
double norm2(const spray::Vector3& q) {return q[0]*q[0]+q[1]*q[1]+q[2]*q[2];}
}

double GasSpray::mass(double d) const {return pi*density/6.*d*d*d;}

DropBalance GasSpray::totals(const GasDrop& parcel) const {
  const auto& p=parcel.state;
  const auto& u=p.velocity_m_per_s;
  const double m=p.multiplicity*p.droplet_mass_kg,r=.5*p.droplet_diameter_m;
  // Single reference across liquid and vapor. Include work stored in the
  // deforming surface so a TAB split cannot supply extra sensible energy.
  double energy=m*(liquid_h(p.temperature_k)+.5*norm2(u))+4.*pi*tension*r*r*p.multiplicity;
  if(tab) {
    const double stiffness=8.*tension/(density*r*r*r);
    energy+=p.multiplicity*(10./3.)*pi/5.*density*std::pow(r,5)*
            (parcel.rate*parcel.rate+stiffness*parcel.deformation*parcel.deformation);
  }
  return {m,m*u[0],m*u[1],m*u[2],energy};
}

GasDrop GasSpray::inject(std::uint64_t step,int ordinal,double dt) const {
  const spray::ParcelRandomAddress key{seed,step,1,std::uint64_t(ordinal),
                                        spray::ParcelRandomPurpose::injection_direction};
  const double radius=jet.radius*std::sqrt(spray::parcel_uniform_01(key,0));
  const double azimuth=2.*pi*spray::parcel_uniform_01(key,1);
  GasDrop result;
  auto& p=result.state;
  p.id=spray::make_stable_parcel_id(key);
  p.position_m=jet.centre;
  p.position_m[1]+=radius*std::cos(azimuth);
  p.position_m[2]+=radius*std::sin(azimuth);
  p.velocity_m_per_s=jet.velocity;
  p.temperature_k=jet.temperature;
  p.droplet_diameter_m=jet.diameter;
  p.droplet_mass_kg=mass(jet.diameter);
  p.multiplicity=density*pi*jet.radius*jet.radius*jet.velocity[0]*dt/
                 (p.droplet_mass_kg*jet.count);
  p.liquid_material_fingerprint=std::uint64_t(vapor+1);
  return result;
}

bool advance_drop(GasCase& c,const GasDrop& parcel,const GasConserved& carrier,
                  const GasRecovery& state,double dt,std::uint64_t step,
                  std::vector<double>& pure,DropResult& out) {
  const auto& plan=c.amr.spray;
  const auto& p=parcel.state;
  const auto& q=state.primitive;
  const auto& weights=c.mechanism.weights();
  const auto k=std::size_t(plan.vapor);
  const double t=p.temperature_k;
  const auto n=q.fractions.size;
  const auto& v=q.velocity;
  const auto& u=p.velocity_m_per_s;
  const spray::Vector3 gas{v.x,v.y,v.z};
  const double rho=carrier.density;
  MolecularTransportState mat;
  double eos{};
  if(!c.mechanism.evaluate(q.pressure_pa,q.temperature_k,{q.fractions.data,n},mat,eos))
    return false;
  const auto drag=spray::evaluate_schiller_naumann_drag(
    {gas,u,rho,mat.viscosity,p.droplet_diameter_m,p.droplet_mass_kg,p.multiplicity,dt});
  if(!drag.succeeded()) return false;
  double yv{},moles{},last=1.;
  for(std::size_t j=0;j<=n;++j) {
    const auto y=j<n?q.fractions.data[j]:last;
    if(j==k) yv=y; else moles+=y/weights[j];
    if(j<n) last-=y;
  }
  if(!(moles>0.)) return false;
  double h{},cp{},r{};
  if(!c.gas.thermo().mixture_enthalpy(t,{pure.data(),n},h,cp,r)) return false;
  const double latent=h-plan.liquid_h(t);
  const double sat=plan.saturation*std::exp(plan.latent*weights[k]/8314.46261815324*
                                          (1./plan.temperature-1./t));
  const double diff=c.mechanism.diffusivities()[k];
  const auto evap=spray::evaluate_single_component_evaporation(
    {u,p.droplet_mass_kg,p.droplet_diameter_m,p.multiplicity,t,q.temperature_k,
     q.pressure_pa,rho,yv,weights[k],(1.-yv)/moles,drag.reynolds_number,
     state.cp*mat.viscosity/mat.conductivity,mat.viscosity/(rho*diff),mat.conductivity,diff,dt,
     {plan.density,plan.heat_capacity,latent,sat,plan.tension,plan.viscosity}});
  if(!evap.succeeded()) return false;
  const double time=evap.advanced_duration_s;
  const auto& acceleration=drag.acceleration_m_per_s2;
  if(time*std::sqrt(norm2(acceleration))>.5*drag.slip_speed_m_per_s) return false;
  const auto before=plan.totals(parcel);
  DropBalance after{};
  auto& next=out.active[0];
  next=parcel;
  auto& s=next.state;
  s.droplet_mass_kg=evap.final_droplet_mass_kg;
  s.droplet_diameter_m=evap.final_droplet_diameter_m;
  s.temperature_k=evap.final_droplet_temperature_k;
  s.age_s+=time;
  for(int d=0;d<3;++d) {
    s.velocity_m_per_s[d]+=time*acceleration[d];
    out.reach[d]=time*.5*(s.velocity_m_per_s[d]+u[d]);
    s.position_m[d]+=out.reach[d];
  }
  if(!evap.complete_evaporation) {
    if(spray::validate_parcel_state(s)!=spray::ParcelStateStatus::success) return false;
    out.count=1;
    if(plan.tab) {
      // Split operator: exchange over the flight, then one deformation
      // update with the final diameter. Publish any children at the endpoint.
      spray::Vector3 axis{};
      for(int d=0;d<3;++d) axis[d]=gas[d]-s.velocity_m_per_s[d];
      const auto tab=spray::evaluate_tab_breakup({next.deformation,next.rate,
          std::sqrt(norm2(axis)),rho,plan.density,plan.viscosity,plan.tension,
          .5*s.droplet_diameter_m,1.,dt,{2./3.,.5,8.,5.}});
      if(!tab.succeeded()) return false;
      next.deformation=tab.candidate.deformation;
      next.rate=tab.candidate.deformation_rate_per_s;
      if(tab.breakup_requested) {
        if(norm2(axis)==0.) axis={1.,0.,0.};
        const auto split=spray::detail::generate_tab_representative_children(
          {s,tab,step,next.generation,2,plan.density,plan.tension,plan.liquid_h(s.temperature_k),axis});
        if(!split.succeeded()) return false;
        out.count=2;
        for(int j=0;j<2;++j)
          out.active[j]={split.split.candidate.children[j],0.,0.,parcel.generation+1};
      }
    }
    for(int j=0;j<out.count;++j) {
      const auto terms=plan.totals(out.active[j]);
      for(int b=0;b<5;++b) after[b]+=terms[b];
    }
  }
  // Droplet momentum loss includes both drag and advected vapor.
  // Latent heat is already in the endpoint update and liquid reference.
  const auto exchange=spray::make_conservative_exchange(after[0]-before[0],
    {after[1]-before[1],after[2]-before[2],after[3]-before[3]},after[4]-before[4]);
  if(!exchange.available) return false;
  out.gas[0]=exchange.gas_mass_delta_kg;
  for(int d=0;d<3;++d) out.gas[d+1]=exchange.gas_momentum_delta_kg_m_per_s[d];
  out.gas[4]=exchange.gas_energy_delta_j;
  return true;
}
} // namespace hundun::detail
