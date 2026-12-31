// SPDX-License-Identifier: Apache-2.0
#include "io_deck_detail.hpp"
#include "app_spray_detail.hpp"
#include "chem_stoich_detail.hpp"
#include "data_case_hash_detail.hpp"
#include "io_case_json_detail.hpp"
#include "spray_properties_detail.hpp"
#include "spray_feed_detail.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <string_view>

namespace hundun::detail::combustor {
namespace {
using namespace case_input;
using Value=yyjson_val*;

void check(bool valid,const std::string& reason) {
  if(!valid) throw std::invalid_argument("spray: "+reason);
}

double property(Value o,const char* key) {
  double value{};
  check(finite_real(yyjson_obj_get(o,key),value) && value>0.,key);
  return value;
}

void coefficients(std::ostream& out,Value a,std::size_t n) {
  check(yyjson_is_arr(a) && yyjson_arr_size(a)==n,"wrong liquid coefficient count");
  for(std::size_t i=0;i<n;++i) {
    double value{};
    check(finite_real(yyjson_arr_get(a,i),value),"invalid liquid coefficient");
    out<<' '<<value;
  }
}

void correlation(std::ostream& out,const SprayInput& input,Value v,
                 const char* key,const char* name,const char* builtin=nullptr) {
  auto* x=yyjson_obj_get(v,key);
  out<<'\n'<<name<<' ';
  if(yyjson_is_num(x)) {
    out<<"constant "<<input.reference_k<<' '<<property(v,key)<<" 0 0 0";
    return;
  }
  check(input.fixed,"temperature-dependent properties require spray.grid=fixed");
  if(builtin && string_value(v,key)==builtin) {
    out<<builtin<<' '<<input.reference_k<<" 0 0 0 0";
  } else if(object_has_exact_keys(x,{"cubic"})) {
    out<<"cubic "<<input.reference_k;
    coefficients(out,yyjson_obj_get(x,"cubic"),4);
  } else if(std::string_view(name)=="surface_tension" &&
            object_has_exact_keys(x,{"critical_power"})) {
    out<<"critical_power "<<input.reference_k;
    coefficients(out,yyjson_obj_get(x,"critical_power"),3);
    out<<" 0";
  } else if(std::string_view(name)=="viscosity" &&
            object_has_exact_keys(x,{"density_exponential"})) {
    auto* law=yyjson_obj_get(x,"density_exponential");
    check(object_has_exact_keys(law,{"switch_k","below","above"}),key);
    out<<"density_exponential "<<property(law,"switch_k");
    coefficients(out,yyjson_obj_get(law,"below"),2);
    coefficients(out,yyjson_obj_get(law,"above"),2);
  } else check(false,key);
}

void material(Value v,const Setup& s,SprayInput& input,
              const Path& root,portable::GasQueryProvider& gas) {
  auto* datum=yyjson_obj_get(v,"liquid_enthalpy_j_kg");
  check(object_has_exact_keys(v,{"vapor","density_kg_m3","heat_capacity_j_kg_k",
        "tension_n_m","viscosity_pa_s","reference_k",datum?"liquid_enthalpy_j_kg":"latent_j_kg","saturation_pa",
        "temperature_range_k"}),"expected single-component liquid properties in SI");
  const auto& id=gas.gas_identity();
  const auto& names=id.species_names;
  const auto tag=string_value(v,"vapor");
  check(tag && !tag->empty(),"expected a vapor species name");
  input.vapor=*tag;
  const auto found=std::find(names.begin(),names.end(),input.vapor);
  check(found!=names.end(),"vapor missing from gas phase");
  const auto index=std::size_t(found-names.begin());
  const auto weight=id.molecular_weights_kg_per_kmol.at(index);
  // Use the mechanism slot and the same CHO convention as the native fuel map.
  check(id.element_counts.size()==names.size()*id.element_names.size(),"missing gas atom counts");
  input.combustible=oxygen_demand(id,index)>0.;
  auto* range=yyjson_obj_get(v,"temperature_range_k");
  double lo{},hi{};
  const double ref=input.reference_k=property(v,"reference_k");
  check(yyjson_is_arr(range) && yyjson_arr_size(range)==2 &&
        finite_real(yyjson_arr_get(range,0),lo) && finite_real(yyjson_arr_get(range,1),hi) &&
        lo>=s.thermo.minimum_temperature && hi<=s.thermo.maximum_temperature &&
        lo<hi && lo<=ref && ref<=hi,"invalid common gas/liquid temperature interval");
  for(const auto& j:input.plan.injectors) {
    const auto& p=j.origin_m;
    const auto o=s.origin;
    const auto l=s.length;
    check((s.blocks || (p.x>=o.x && p.x<o.x+l.x && p.y>=o.y && p.y<o.y+l.y &&
                        p.z>=o.z && p.z<o.z+l.z)) && j.temperature_k>=lo && j.temperature_k<=hi,
          "injector position or temperature out of range");
  }

  // Bind one absolute datum to the mechanism. Elsewhere the phase change
  // enthalpy follows from the difference of the two caloric curves.
  const auto n=names.size();
  std::vector<double> y(n),buf(3*n);
  y[index]=1.;
  portable::GasQuery query{{0,1,1},id.composition_fingerprint,
      portable::GasStateCoordinates::pressure_temperature,101325.,0.,ref,y.data(),n};
  portable::GasQueryOutput result{{},buf.data(),buf.data()+n,buf.data()+2*n,n};
  check(gas.query_thermo(query,result)==portable::Status::success,
        "cannot obtain vapor enthalpy at the reference state");
  double latent{};
  if(datum) {
    check(finite_real(datum,input.liquid_enthalpy),"invalid liquid enthalpy reference");
    latent=result.sample.enthalpy_j_per_kg-input.liquid_enthalpy;
    check(std::isfinite(latent) && latent>0.,"nonpositive reference vaporization enthalpy");
  } else {
    latent=property(v,"latent_j_kg");
    input.liquid_enthalpy=result.sample.enthalpy_j_per_kg-latent;
  }

  std::ostringstream asset;
  asset.imbue(std::locale::classic());
  asset<<std::setprecision(std::numeric_limits<double>::max_digits10)
       <<"HUNDUN_LIQUID_ASSET_V1\nunits SI\nsource user_input\ngas_sha "<<id.mechanism_sha256
       <<"\ngas_phase "<<id.phase<<"\ngas_species "<<n;
  for(const auto& species:names) asset<<' '<<species;
  asset<<"\nenthalpy_reference "<<id.enthalpy_reference
       <<"\nvapor "<<input.vapor<<"\nmolecular_weight "<<weight
       <<"\ntemperature_range "<<lo<<' '<<hi<<"\nliquid_reference "<<ref<<' '<<input.liquid_enthalpy;
  correlation(asset,input,v,"density_kg_m3","density","kerosene_density_v1");
  correlation(asset,input,v,"heat_capacity_j_kg_k","cp","kerosene_cp_v1");
  asset<<"\nlatent enthalpy_gap "<<ref<<' '<<latent<<" 0 0 0";
  correlation(asset,input,v,"tension_n_m","surface_tension");
  if(!input.fixed && input.plan.breakup==SprayBreakupModel::tab)
    input.tension=property(v,"tension_n_m");
  correlation(asset,input,v,"viscosity_pa_s","viscosity");
  auto* saturation=yyjson_obj_get(v,"saturation_pa");
  if(yyjson_is_num(saturation)) {
    asset<<"\nsaturation clausius "<<property(v,"saturation_pa")<<' '<<ref<<' '<<latent<<' '<<weight;
  } else if(input.fixed && string_value(v,"saturation_pa")=="kerosene_v1") {
    asset<<"\nsaturation kerosene_v1";
  } else {
    check(input.fixed && object_has_exact_keys(saturation,{"antoine"}),
          "expected positive saturation_pa or a fixed-grid pressure law");
    asset<<"\nsaturation antoine";
    coefficients(asset,yyjson_obj_get(saturation,"antoine"),4);
  }
  asset<<"\nend\n";
  const auto content=asset.str();
  Hash64 hash;
  hash.bytes(content.data(),content.size());
  input.plan.liquid_file="liquid.asset";
  input.plan.liquid_fingerprint=hash.finish();
  const auto path=root/input.plan.liquid_file;
  auto output=file(path);
  output<<content;
  output.close();
  check(spray::detail::load_liquid_asset(path,input.plan.liquid_fingerprint,id,
                                            gas.ideal_gas_nasa7()).available,
        "invalid liquid data or inconsistent gas identity");
}
}  // namespace

void prepare_spray(yyjson_val* root,const Path& staging,Setup& s,
                   portable::GasQueryProvider& gas) {
  check(only_keys(root,{"liquid","seed","injectors","evaporation","reversible","maximum_local_parcels",
                        "maximum_local_segments","maximum_substep_s","minimum_substep_s",
                        "relative_tolerance","max_cfl","max_exchange_step_s","block_cells","grid","breakup"}),"unknown option");
  auto& input=s.spray.emplace();
  const auto grid=string_value(root,"grid");
  check(!yyjson_obj_get(root,"grid") || grid=="fixed" || grid=="amr","grid expects fixed or amr");
  const bool perforated=std::any_of(s.faces.begin(),s.faces.end(),
      [](const auto& f){return f.perforated;});
  // The hierarchy owns particle location, source deposition and restart
  // for both integrators. Native fixed pressure cases keep their old grid.
  const bool aperture_layer=perforated && (s.layer_pressure || grid=="amr");
  const bool marked_layer=!s.marker_digest.empty() && (s.layer_pressure || grid=="amr");
  input.fixed=s.blocks || (s.pressure_based && !s.layer_pressure) || (perforated && !aperture_layer) ||
              (!s.marker_digest.empty() && !marked_layer) || grid=="fixed";
  check(!input.fixed || grid!="amr","selected mesh requires fixed spray");
  if(input.fixed && (s.blocks || !s.pressure_based || grid))
    check(!yyjson_obj_get(root,"block_cells") && !yyjson_obj_get(root,"max_cfl"),
          "block_cells and max_cfl are AMR controls");
  if(yyjson_obj_get(root,"evaporation")) {
    const auto model=string_value(root,"evaporation");
    check(model && (*model=="abramzon_sirignano" ||
         (!input.fixed && *model=="single_component")),"unsupported evaporation model");
    input.evaporation=*model;
  }
  check((!aperture_layer && !marked_layer) || input.evaporation=="abramzon_sirignano",
        "AMR wall apertures and markers require abramzon_sirignano for parcel contact times");
  auto& plan=input.plan;
  check(parse_reversible(root,s.blocks.has_value(),plan),
        "reversible expects a boolean on fixed blocks with abramzon_sirignano");
  if(yyjson_obj_get(root,"breakup")) {
    const auto mode=string_value(root,"breakup");
    const bool hierarchy_film=!input.fixed && input.evaporation=="abramzon_sirignano";
    check(mode=="none" || (mode=="tab" && (s.blocks || hierarchy_film)),
          "breakup requires a partitioned block or a hierarchy with abramzon_sirignano");
    if(mode=="tab") plan.breakup=SprayBreakupModel::tab;
  }
  auto* seed=yyjson_obj_get(root,"seed");
  check(yyjson_is_uint(seed) &&
        parse_injectors(yyjson_obj_get(root,"injectors"),plan.injectors),
        "seed or injectors");
  plan.seed=yyjson_get_uint(seed);
  if(auto* x=yyjson_obj_get(root,"maximum_local_parcels"))
    check(parse_uint32(x,plan.maximum_local_parcels),"maximum_local_parcels");
  if(auto* x=yyjson_obj_get(root,"maximum_local_segments"))
    check(parse_uint32(x,plan.maximum_local_segments),"maximum_local_segments");
  if(yyjson_obj_get(root,"minimum_substep_s")) plan.minimum_substep_s=property(root,"minimum_substep_s");
  if(yyjson_obj_get(root,"maximum_substep_s")) plan.maximum_substep_s=property(root,"maximum_substep_s");
  if(yyjson_obj_get(root,"relative_tolerance")) plan.relative_tolerance=property(root,"relative_tolerance");
  if(yyjson_obj_get(root,"max_cfl")) input.max_cfl=property(root,"max_cfl");
  if(yyjson_obj_get(root,"max_exchange_step_s")) {
    check(!input.fixed && input.evaporation=="abramzon_sirignano",
          "max_exchange_step_s requires AMR film evaporation");
    input.max_exchange_step_s=property(root,"max_exchange_step_s");
  }
  check(input.max_cfl<=.5,"maximum liquid CFL is 0.5");
  if(auto* x=yyjson_obj_get(root,"block_cells")) {
    check(yyjson_is_uint(x) && yyjson_get_uint(x)>=4 && yyjson_get_uint(x)<=INT32_MAX,
          "invalid block_cells");
    input.block_cells=int(yyjson_get_uint(x));
  }
  check(input.fixed || s.axes_digest.empty(),"AMReX requires a uniform base mesh");
  material(yyjson_obj_get(root,"liquid"),s,input,staging,gas);
  check(valid_spray_spec(plan,s.blocks.has_value()),"invalid injector parameters or integration controls");
  for(const auto& j:plan.injectors) if(j.number_distribution)
    check(input.fixed,"number_distribution requires spray.grid=fixed");
  for(const auto& j:plan.injectors) if(j.ring) {
    check(input.fixed,"ring injection requires spray.grid=fixed");
    const auto points=spray_sites(j);
    check(!points.empty(),"invalid injector ring geometry or site identifiers");
    if(s.blocks) continue; // actual wet hexahedra are read collectively at startup
    const auto o=s.origin,l=s.length;
    for(const auto& site:points) {
      const auto& p=site.position_m;
      check(p[0]>=o.x && p[0]<o.x+l.x && p[1]>=o.y && p[1]<o.y+l.y &&
            p[2]>=o.z && p[2]<o.z+l.z,"ring site outside the mesh");
    }
  }
}

void write_spray_input(std::ostream& out,const Setup& s) {
  const auto& input=*s.spray;
  const auto& plan=input.plan;
  out<<R"(,"spray":{"liquid_file":"liquid.asset","liquid_fingerprint":)"<<plan.liquid_fingerprint
     <<R"(,"seed":)"<<plan.seed
     <<R"(,"maximum_local_parcels":)"<<plan.maximum_local_parcels;
  if(input.evaporation=="abramzon_sirignano")
    out<<R"(,"maximum_substep_s":)"<<plan.maximum_substep_s
       <<R"(,"minimum_substep_s":)"<<plan.minimum_substep_s
       <<R"(,"relative_tolerance":)"<<plan.relative_tolerance
       <<R"(,"evaporation":"abramzon_sirignano")";
  if(plan.reversible) out<<R"(,"reversible":true)";
  if(input.fixed || plan.breakup==SprayBreakupModel::tab)
    out<<R"(,"maximum_local_segments":)"<<plan.maximum_local_segments
       <<R"(,"breakup":)"<<quote(plan.breakup==SprayBreakupModel::tab ? "tab" : "none");
  if(!input.fixed) out<<R"(,"max_cfl":)"<<input.max_cfl;
  if(input.max_exchange_step_s>0.)
    out<<R"(,"max_exchange_step_s":)"<<input.max_exchange_step_s;
  out<<R"(,"injectors":[)";
  for(std::size_t i=0;i<plan.injectors.size();++i) {
    const auto& j=plan.injectors[i];
    out<<(i?",":"")<<R"({"id":)"<<j.id<<R"(,"origin_m":)";
    triple(out,j.origin_m);
    out<<R"(,"axis":)";
    triple(out,j.axis);
    out<<R"(,"cone_half_angle_rad":)"<<j.cone_half_angle_rad
       <<R"(,"speed_m_per_s":)"<<j.speed_m_per_s
       <<R"(,"mass_flow_rate_kg_per_s":)"<<j.mass_flow_rate_kg_per_s;
    if (j.number_distribution) {
      const auto& d=*j.number_distribution;
      out<<R"(,"number_distribution":{"multiplicity":)"<<d.multiplicity
         <<R"(,"site_law":)"<<quote(d.nearest?"nearest":"uniform")
         <<R"(,"repeats":)"<<quote(d.last_at_site?"last_at_site":"independent")
         <<R"(,"cdf_m":[)";
      for(std::size_t k=0;k<d.knots.size();++k)
        out<<(k?",[":"[")<<d.knots[k].diameter_m<<','<<d.knots[k].cdf<<']';
      out<<"]}";
    } else {
      out<<R"(,"represented_mass_per_parcel_kg":)"<<j.represented_mass_per_parcel_kg
         <<R"(,"droplet_diameter_m":)"<<j.droplet_diameter_m;
    }
    out<<R"(,"temperature_k":)"<<j.temperature_k;
    if(j.ring) {
      const auto& r=*j.ring;
      out<<R"(,"ring":{"radius_m":)"<<r.radius_m;
      if(r.sites.empty()) {
        out<<R"(,"count":)"<<r.count<<R"(,"reference":)";
        triple(out,r.reference);
      } else {
        out<<R"(,"position_tolerance_m":)"<<r.position_tolerance_m<<R"(,"sites":[)";
        for(std::size_t k=0;k<r.sites.size();++k) {
          const auto& site=r.sites[k];
          out<<(k?",":"")<<R"({"id":)"<<site.id<<R"(,"position_m":)";
          triple(out,site.position_m);
          out<<'}';
        }
        out<<']';
      }
      out<<'}';
    }
    out<<'}';
  }
  out<<"]}";
}
}  // namespace hundun::detail::combustor
