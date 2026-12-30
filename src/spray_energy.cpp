// SPDX-License-Identifier: Apache-2.0
#include "supersonic_case_detail.hpp"
#include "breakup_parcel_detail.hpp"
#include "spray_work_detail.hpp"
#include <algorithm>
#include <cmath>

namespace hundun::detail {
namespace {
constexpr double pi=3.141592653589793238462643383279502884;
double norm2(const spray::Vector3& q) {return q[0]*q[0]+q[1]*q[1]+q[2]*q[2];}

struct DropThermal {
  double temperature{},diameter{},mass{},duration{},fraction{};
  bool exhausted{};
};

// Backward heat balance with the same d^2 law as the mass exchange.
// Keep the gas and the transfer numbers frozen during this flight.
bool evaporate(const GasSpray& plan,const ThermodynamicsPlan& gas,
               Span<const double> pure,spray::SingleComponentEvaporationInput in,
               double dt,DropThermal& out) {
  const double start=in.droplet_temperature_k;
  const double d=in.droplet_diameter_m;
  const double capacity=in.droplet_mass_kg*plan.heat_capacity;
  const double b=plan.latent*in.vapor_molecular_weight_kg_per_kmol/8314.46261815324;
  double lo=gas.minimum_temperature(),hi=gas.maximum_temperature();
  if(plan.heat) {
    lo=std::max(lo,plan.minimum_k);
    hi=std::min(hi,plan.maximum_k);
    if(start<lo || start>hi) return false;
  }
  double t=start;
  for(int iter=0;iter<50;++iter) {
    double latent{},slope_h{};
    if(plan.heat) {
      if(!plan.heat->latent(t,latent,slope_h)) return false;
    } else {
      double h{},cp{},r{};
      if(!gas.mixture_enthalpy(t,pure,h,cp,r)) return false;
      latent=h-plan.liquid_h(t);
      slope_h=cp-plan.heat_capacity;
    }
    const double sat=plan.saturation*std::exp(b*(1./plan.temperature-1./t));
    in.liquid_properties={plan.density,plan.heat_capacity,latent,sat,plan.tension,plan.viscosity};
    in.droplet_temperature_k=t;
    // Only rates and the time of disappearance are needed at a trial T.
    const auto rate=spray::evaluate_single_component_evaporation(in);
    if(!rate.succeeded()) {
      if(!iter) return false;
      if(rate.status==spray::EvaporationKernelStatus::phase_equilibrium_unavailable) hi=t;
      else if(rate.status==spray::EvaporationKernelStatus::condensation_unsupported) lo=t;
      else return false;
      t=0.5*(lo+hi);
      continue;
    }
    const bool gone=rate.has_terminal_event && rate.event_time_s<=dt;
    const double time=gone?rate.event_time_s:dt;
    const double fraction=rate.has_terminal_event?time/rate.event_time_s:0.;
    const double ratio=std::sqrt(1.-fraction);
    // Integrate D(t)/D0 in time. With this exposure, mdot0*exposure
    // equals m0*(1-ratio^3), including at the terminal event.
    const double exposure=time*(2./3.)*(1.+ratio+ratio*ratio)/(1.+ratio);
    const double residual=t-start-exposure*rate.droplet_temperature_rate_k_per_s;
    if(std::abs(residual)<=2.e-12*t) {
      out={t,d*ratio,in.droplet_mass_kg*ratio*ratio*ratio,time,fraction,gone};
      return true;
    }
    if(residual>0.) hi=t;
    else lo=t;
    // Safeguarded Newton step. Differentiate the Spalding log, the
    // latent enthalpy and the diameter or event time with respect to T.
    const double dm=pi*d*in.gas_density_kg_per_m3*in.vapor_diffusivity_m2_per_s*
      rate.transfer.sherwood_number*rate.surface_vapor_mass_fraction*b/
      ((1.-rate.surface_vapor_mole_fraction)*t*t);
    const double dq=pi*d*in.gas_thermal_conductivity_w_per_m_k*rate.transfer.nusselt_number;
    const double de=gone?-exposure*dm/rate.evaporation_mass_rate_kg_per_s:
      -2.*time*time*(2.+ratio)*dm/(9.*in.droplet_mass_kg*(1.+ratio)*(1.+ratio));
    const double slope=1.-de*rate.droplet_temperature_rate_k_per_s+exposure*
      (dq+dm*latent+rate.evaporation_mass_rate_kg_per_s*slope_h)/capacity;
    const double trial=slope>0.?t-residual/slope:lo;
    t=trial>lo && trial<hi?trial:0.5*(lo+hi);
  }
  return false;
}

bool deposit(const DropBalance& before,const DropBalance& after,DropResult& out) {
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
}

double GasSpray::mass(double d) const {return pi*density/6.*d*d*d;}

DropBalance GasSpray::totals(const GasDrop& parcel) const {
  const auto& p=parcel.state;
  const auto& u=p.velocity_m_per_s;
  const double m=p.multiplicity*p.droplet_mass_kg,r=.5*p.droplet_diameter_m;
  // Single reference across liquid and vapor. Include work stored in the
  // deforming surface so a TAB split cannot supply extra sensible energy.
  double energy=m*(liquid_h(p.temperature_k)+.5*norm2(u));
  // Common nonbreaking point parcels carry enthalpy and kinetic energy.
  // The legacy disk/TAB model additionally tracks surface energy.
  if(tab) {
    const auto work=tab_energy(r,p.multiplicity,tension,density,parcel.deformation,parcel.rate);
    energy+=work.surface_j;
    energy+=work.deformation_j;
  } else if(!heat) energy+=4.*pi*tension*r*r*p.multiplicity;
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
  if(plan.film) {
    out.escaped={};
    out.wall={};
    out.departed=0;
    if(!advance_cell_film(*plan.film,c,parcel,state,dt,step,out)) return false;
    // The escaping inventory and the impulse given to the wall did not
    // enter the gas. Count each at its time of contact, before deposition.
    DropBalance after=out.escaped;
    for(int d=1;d<=3;++d) after[d]-=out.wall[d];
    for(const auto& item:out.active) {
      const auto terms=plan.totals(item);
      for(int b=0;b<5;++b) after[b]+=terms[b];
    }
    return deposit(plan.totals(parcel),after,out);
  }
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
  const double diff=c.mechanism.diffusivities()[k];
  DropThermal evap;
  if(!evaporate(plan,c.gas.thermo(),{pure.data(),n},
     {u,p.droplet_mass_kg,p.droplet_diameter_m,p.multiplicity,t,q.temperature_k,
      q.pressure_pa,rho,yv,weights[k],(1.-yv)/moles,drag.reynolds_number,
      state.cp*mat.viscosity/mat.conductivity,mat.viscosity/(rho*diff),mat.conductivity,diff,0.,{}},
     dt,evap)) return false;
  const double time=evap.duration;
  // Freeze the Reynolds correction, not the shrinking diameter. Integrate
  // both slip and travel for beta(t) = beta0 D0^2/D(t)^2 up to evaporation.
  double relax{},travel{};
  if(drag.slip_speed_m_per_s>0.) {
    const double b=time*std::sqrt(norm2(drag.acceleration_m_per_s2))/drag.slip_speed_m_per_s;
    const double x=evap.fraction;
    if(!std::isfinite(b)) return false;
    relax=evap.exhausted?1.:-std::expm1(x>0.?b*(std::log1p(-x)/x):-b);
    travel=b+x>0.?(b-(1.-x)*relax)/(b+x):0.;
  }
  const auto before=plan.totals(parcel);
  DropBalance after{};
  auto& next=out.active.emplace_back(parcel);
  auto& s=next.state;
  s.droplet_mass_kg=evap.mass;
  s.droplet_diameter_m=evap.diameter;
  s.temperature_k=evap.temperature;
  s.age_s+=time;
  for(int d=0;d<3;++d) {
    const double slip=gas[d]-u[d];
    s.velocity_m_per_s[d]=u[d]+relax*slip;
    out.reach[d]=time*(u[d]+travel*slip);
    s.position_m[d]+=out.reach[d];
  }
  if(!evap.exhausted) {
    if(spray::validate_parcel_state(s)!=spray::ParcelStateStatus::success) return false;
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
        out.active.resize(2);
        for(int j=0;j<2;++j)
          out.active[j]={split.split.candidate.children[j],0.,0.,parcel.generation+1};
      }
    }
    for(const auto& item:out.active) {
      const auto terms=plan.totals(item);
      for(int b=0;b<5;++b) after[b]+=terms[b];
    }
  } else out.active.clear();
  return deposit(before,after,out);
}
} // namespace hundun::detail
