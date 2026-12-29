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

void material(Value v,const Setup& s,SprayInput& input,
              const Path& root,portable::GasQueryProvider& gas) {
  check(object_has_exact_keys(v,{"vapor","density_kg_m3","heat_capacity_j_kg_k",
        "tension_n_m","viscosity_pa_s","reference_k","latent_j_kg","saturation_pa",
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

  // The liquid enthalpy datum belongs to the gas mechanism. The latent
  // heat fixes that datum once, independently of the energy equation.
  const auto n=names.size();
  std::vector<double> y(n),buf(3*n);
  y[index]=1.;
  portable::GasQuery query{{0,1,1},id.composition_fingerprint,
      portable::GasStateCoordinates::pressure_temperature,101325.,0.,ref,y.data(),n};
  portable::GasQueryOutput result{{},buf.data(),buf.data()+n,buf.data()+2*n,n};
  check(gas.query_thermo(query,result)==portable::Status::success,
        "cannot obtain vapor enthalpy at the reference state");
  const double latent=property(v,"latent_j_kg");
  input.liquid_enthalpy=result.sample.enthalpy_j_per_kg-latent;

  std::ostringstream asset;
  asset.imbue(std::locale::classic());
  asset<<std::setprecision(std::numeric_limits<double>::max_digits10)
       <<"HUNDUN_LIQUID_ASSET_V1\nunits SI\nsource user_input\ngas_sha "<<id.mechanism_sha256
       <<"\ngas_phase "<<id.phase<<"\ngas_species "<<n;
  for(const auto& species:names) asset<<' '<<species;
  asset<<"\nenthalpy_reference "<<id.enthalpy_reference
       <<"\nvapor "<<input.vapor<<"\nmolecular_weight "<<weight
       <<"\ntemperature_range "<<lo<<' '<<hi<<"\nliquid_reference "<<ref<<' '<<input.liquid_enthalpy;
  const auto constant=[&](const char* key,double value) {
    asset<<'\n'<<key<<" constant "<<ref<<' '<<value<<" 0 0 0";
  };
  constant("density",property(v,"density_kg_m3"));
  constant("cp",property(v,"heat_capacity_j_kg_k"));
  asset<<"\nlatent enthalpy_gap "<<ref<<' '<<latent<<" 0 0 0";
  constant("surface_tension",property(v,"tension_n_m"));
  constant("viscosity",property(v,"viscosity_pa_s"));
  asset<<"\nsaturation clausius "<<property(v,"saturation_pa")<<' '<<ref<<' '<<latent<<' '<<weight
       <<"\nend\n";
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
  check(only_keys(root,{"liquid","seed","injectors","evaporation","maximum_local_parcels",
                        "maximum_local_segments","maximum_substep_s","minimum_substep_s",
                        "relative_tolerance","max_cfl","block_cells","grid","breakup"}),"unknown option");
  auto& input=s.spray.emplace();
  const auto grid=string_value(root,"grid");
  check(!yyjson_obj_get(root,"grid") || grid=="fixed" || grid=="amr","grid expects fixed or amr");
  const bool perforated=std::any_of(s.faces.begin(),s.faces.end(),
      [](const auto& f){return f.perforated;});
  input.fixed=s.blocks || s.pressure_based || perforated || !s.marker_digest.empty() || grid=="fixed";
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
  auto& plan=input.plan;
  if(yyjson_obj_get(root,"breakup")) {
    const auto mode=string_value(root,"breakup");
    check(mode=="none" || (s.blocks && mode=="tab"),"unsupported spray breakup for this mesh");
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
  check(input.max_cfl<=.5,"maximum liquid CFL is 0.5");
  if(auto* x=yyjson_obj_get(root,"block_cells")) {
    check(yyjson_is_uint(x) && yyjson_get_uint(x)>=4 && yyjson_get_uint(x)<=INT32_MAX,
          "invalid block_cells");
    input.block_cells=int(yyjson_get_uint(x));
  }
  check(input.fixed || s.axes_digest.empty(),"AMReX requires a uniform base mesh");
  material(yyjson_obj_get(root,"liquid"),s,input,staging,gas);
  check(valid_spray_spec(plan),"invalid injector parameters or integration controls");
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
  if(input.fixed)
    out<<R"(,"maximum_local_segments":)"<<plan.maximum_local_segments
       <<R"(,"breakup":)"<<quote(plan.breakup==SprayBreakupModel::tab ? "tab" : "none");
  else out<<R"(,"max_cfl":)"<<input.max_cfl;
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
