// SPDX-License-Identifier: Apache-2.0
#include "supersonic_case_detail.hpp"
#include "io_case_json_detail.hpp"
#include "app_spray_detail.hpp"
#include "spray_feed_detail.hpp"
#include "spray_properties_detail.hpp"

#include <algorithm>
#include <cmath>

namespace hundun::detail {
namespace {
bool from_asset(yyjson_val* o,GasCase& c,const std::filesystem::path& dir) {
  using namespace case_input;
  using namespace spray::detail;
  const bool film=yyjson_obj_get(o,"evaporation")!=nullptr;
  const auto phase=c.mechanism.phase_view();
  if(!only_keys(o,{"liquid_file","liquid_fingerprint","maximum_local_parcels",
        "seed","injectors","max_cfl","max_exchange_step_s","evaporation","maximum_substep_s",
        "minimum_substep_s","relative_tolerance","breakup","maximum_local_segments"}) || c.phase.empty() || !c.grid.transport ||
      !phase) return false;

  auto& a=c.amr.spray;
  SpraySpec plan;
  if(yyjson_obj_get(o,"breakup")) {
    if(!film || string_value(o,"breakup")!="tab" ||
       !parse_uint32(yyjson_obj_get(o,"maximum_local_segments"),plan.maximum_local_segments))
      return false;
    plan.breakup=SprayBreakupModel::tab;
    a.tab=true;
  } else if(yyjson_obj_get(o,"maximum_local_segments")) return false;
  if(film) {
    if(string_value(o,"evaporation")!="abramzon_sirignano" ||
       !finite_real(yyjson_obj_get(o,"maximum_substep_s"),plan.maximum_substep_s) ||
       !finite_real(yyjson_obj_get(o,"minimum_substep_s"),plan.minimum_substep_s) ||
       !finite_real(yyjson_obj_get(o,"relative_tolerance"),plan.relative_tolerance)) return false;
  } else if(yyjson_obj_get(o,"maximum_substep_s") || yyjson_obj_get(o,"minimum_substep_s") ||
            yyjson_obj_get(o,"relative_tolerance")) return false;
  const auto file=string_value(o,"liquid_file");
  auto* fingerprint=yyjson_obj_get(o,"liquid_fingerprint");
  auto* seed=yyjson_obj_get(o,"seed");
  if(!file || file->find('\0')!=std::string_view::npos || !yyjson_is_uint(fingerprint) ||
     !yyjson_is_uint(seed) || !parse_injectors(yyjson_obj_get(o,"injectors"),plan.injectors) ||
     !parse_uint32(yyjson_obj_get(o,"maximum_local_parcels"),plan.maximum_local_parcels) ||
     !finite_real(yyjson_obj_get(o,"max_cfl"),a.cfl) || !(a.cfl>0.) || a.cfl>.5) return false;
  if(auto* x=yyjson_obj_get(o,"max_exchange_step_s"))
    if(!film || !finite_real(x,a.max_exchange_step_s) || !(a.max_exchange_step_s>0.)) return false;
  plan.seed=yyjson_get_uint(seed);
  plan.liquid_file=std::filesystem::path(*file);
  plan.liquid_fingerprint=yyjson_get_uint(fingerprint);
  if(!valid_spray_spec(plan)) return false;
  // The hierarchy uses its own point injection and patch counters.
  for (const auto& j : plan.injectors) if (j.ring || j.number_distribution) return false;
  const auto path=dir/plan.liquid_file;
  if(!std::filesystem::is_regular_file(std::filesystem::symlink_status(path))) return false;
  const auto result=load_liquid_asset(path,plan.liquid_fingerprint,*phase.identity,
                                      phase.query->ideal_gas_nasa7());
  if(!result.available) return false;
  const auto& liquid=result.asset;
  const auto& pack=liquid.pack;
  const auto& sat=pack.saturation_pressure;
  if(!pack.phase_heat || pack.density_kg_per_m3.kind!=TemperatureCorrelationKind::constant ||
     pack.cp_j_per_kg_k.kind!=TemperatureCorrelationKind::constant ||
     pack.surface_tension_n_per_m.kind!=TemperatureCorrelationKind::constant ||
     pack.viscosity_pa_s.kind!=TemperatureCorrelationKind::constant ||
     sat.kind!=SaturationPressureCorrelationKind::clausius_clapeyron ||
     sat.reference_temperature_k!=liquid.reference_temperature_k ||
     sat.latent_heat_j_per_kg!=pack.latent_heat_j_per_kg.c[0]) return false;

  // Asset identity uses mechanism order. Conserved species and diffusion
  // are in transported order with the dependent species at the end.
  const auto vapor=phase.transport_slot(liquid.vapor_species_index);
  if(vapor>=c.names.size() || c.names[vapor]!=liquid.vapor_species_name) return false;
  a.vapor=int(vapor);
  a.heat=pack.phase_heat;
  a.minimum_k=pack.minimum_temperature_k;
  a.maximum_k=pack.maximum_temperature_k;
  a.seed=plan.seed;
  a.capacity=plan.maximum_local_parcels;
  a.density=pack.density_kg_per_m3.c[0];
  a.heat_capacity=pack.cp_j_per_kg_k.c[0];
  a.tension=pack.surface_tension_n_per_m.c[0];
  a.viscosity=pack.viscosity_pa_s.c[0];
  a.temperature=liquid.reference_temperature_k;
  a.enthalpy=liquid.reference_liquid_enthalpy_j_per_kg;
  a.latent=sat.latent_heat_j_per_kg;
  a.saturation=sat.reference_pressure_pa;
  const auto lo=c.mesh.lower,hi=c.mesh.upper;
  for(const auto& j:plan.injectors) {
    const auto& p=j.origin_m;
    if(p.x<lo.x || p.x>=hi.x || p.y<lo.y || p.y>=hi.y || p.z<lo.z || p.z>=hi.z ||
       j.temperature_k<a.minimum_k || j.temperature_k>a.maximum_k) return false;
    a.injectors.push_back(make_injector(j,a.seed,a.density,liquid.content_fingerprint,0));
  }
  if(film) bind_cell_film(c,plan,liquid);
  return true;
}
}  // namespace

bool read_spray(yyjson_val* o,GasCase& c,const std::filesystem::path& dir) {
  if(yyjson_obj_get(o,"liquid_file")) return from_asset(o,c,dir);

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
