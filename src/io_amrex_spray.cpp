// SPDX-License-Identifier: Apache-2.0
#include "supersonic_case_detail.hpp"
#include "io_case_json_detail.hpp"

#include <algorithm>
#include <cmath>

namespace hundun::detail {
bool read_spray(yyjson_val* o,GasCase& c) {
  using namespace case_input;
  auto& a=c.amr.spray;
  if(!gas_keys(o,{"vapor","density_kg_m3","heat_capacity_j_kg_k","tension_n_m","viscosity_pa_s",
                  "reference_k","latent_j_kg","saturation_pa","max_cfl","tab","seed",
                  "parcels","nozzle"}) || c.phase.empty() || !c.grid.transport) return false;
  const auto vapor=string_value(o,"vapor");
  const auto name=std::find(c.names.begin(),c.names.end(),vapor);
  if(name==c.names.end()) return false;
  a.vapor=int(name-c.names.begin());
  auto number=[](yyjson_val* obj,const char* key,double& value) {
    return finite_real(yyjson_obj_get(obj,key),value) && value>0.;
  };
  auto vector=[](yyjson_val* obj,const char* key,spray::Vector3& v) {
    auto* array=yyjson_obj_get(obj,key);
    if(!yyjson_is_arr(array) || yyjson_arr_size(array)!=3) return false;
    for(std::size_t k=0;k<3;++k)
      if(!finite_real(yyjson_arr_get(array,k),v[k])) return false;
    return true;
  };
  auto* seed=yyjson_obj_get(o,"seed");
  auto* tab=yyjson_obj_get(o,"tab");
  if(!number(o,"density_kg_m3",a.density) || !number(o,"heat_capacity_j_kg_k",a.heat_capacity) ||
     !number(o,"tension_n_m",a.tension) || !number(o,"viscosity_pa_s",a.viscosity) ||
     !number(o,"reference_k",a.temperature) || !number(o,"latent_j_kg",a.latent) ||
     !number(o,"saturation_pa",a.saturation) || !number(o,"max_cfl",a.cfl) || a.cfl>.5 ||
     !yyjson_is_bool(tab) || !yyjson_is_uint(seed)) return false;
  a.seed=yyjson_get_uint(seed);
  a.tab=yyjson_get_bool(tab);
  std::vector<double> pure(c.names.size()-1);
  if(std::size_t(a.vapor)<pure.size()) pure[a.vapor]=1.;
  double cp{},r{};
  if(!c.gas.thermo().mixture_enthalpy(a.temperature,{pure.data(),pure.size()},a.enthalpy,cp,r))
    return false;
  a.enthalpy-=a.latent;
  const auto lo=c.mesh.lower,hi=c.mesh.upper;
  if(auto* list=yyjson_obj_get(o,"parcels")) {
    if(!yyjson_is_arr(list)) return false;
    for(std::size_t j=0;j<yyjson_arr_size(list);++j) {
      auto* x=yyjson_arr_get(list,j);
      GasDrop drop;
      auto& p=drop.state;
      p.id=spray::make_stable_parcel_id({a.seed,0,0,j});
      p.liquid_material_fingerprint=std::uint64_t(a.vapor+1);
      if(!gas_keys(x,{"position_m","velocity_m_s","diameter_m","temperature_k","multiplicity",
                       "age_s","deformation","deformation_rate_s"}) ||
         !vector(x,"position_m",p.position_m) || !vector(x,"velocity_m_s",p.velocity_m_per_s) ||
         !number(x,"diameter_m",p.droplet_diameter_m) ||
         !number(x,"temperature_k",p.temperature_k) || !number(x,"multiplicity",p.multiplicity))
        return false;
      if(auto* v=yyjson_obj_get(x,"age_s")) if(!finite_real(v,p.age_s)) return false;
      if(auto* v=yyjson_obj_get(x,"deformation"))
        if(!a.tab || !finite_real(v,drop.deformation) || drop.deformation>=1.) return false;
      if(auto* v=yyjson_obj_get(x,"deformation_rate_s"))
        if(!a.tab || !finite_real(v,drop.rate)) return false;
      p.droplet_mass_kg=a.mass(p.droplet_diameter_m);
      if(spray::validate_parcel_state(p)!=spray::ParcelStateStatus::success) return false;
      a.initial.push_back(drop);
    }
  }
  if(auto* nozzle=yyjson_obj_get(o,"nozzle")) {
    auto& jet=a.jet;
    auto* count=yyjson_obj_get(nozzle,"per_step");
    if(!gas_keys(nozzle,{"centre_m","velocity_m_s","radius_m","diameter_m","temperature_k","per_step"}) ||
       !vector(nozzle,"centre_m",jet.centre) || !vector(nozzle,"velocity_m_s",jet.velocity) ||
       !number(nozzle,"radius_m",jet.radius) || !number(nozzle,"diameter_m",jet.diameter) ||
       !number(nozzle,"temperature_k",jet.temperature) || !yyjson_is_uint(count) ||
       !yyjson_get_uint(count) || yyjson_get_uint(count)>1000000) return false;
    jet.count=int(yyjson_get_uint(count));
    if(jet.velocity[0]<=0. || jet.centre[0]<lo.x || jet.centre[0]>=hi.x ||
       jet.centre[1]-jet.radius<lo.y || jet.centre[1]+jet.radius>hi.y ||
       jet.centre[2]-jet.radius<lo.z || jet.centre[2]+jet.radius>hi.z) return false;
  }
  return !a.initial.empty() || a.jet.count>0;
}
}  // namespace hundun::detail
