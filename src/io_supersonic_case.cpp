// SPDX-License-Identifier: Apache-2.0
#include "supersonic_case_detail.hpp"
#include "mesh_block_detail.hpp"
#include "pdf_count_detail.hpp"
#include "app_identity_detail.hpp"
#include "data_case_hash_detail.hpp"
#include "io_case_json_detail.hpp"
#ifndef HUNDUN_AMREX_RUNNER
#include "io_case_files_detail.hpp"
#include "io_block_plan_detail.hpp"
#include "mesh_mask_detail.hpp"
#include "io_gas_field_detail.hpp"
#endif
#include "supersonic_face_detail.hpp"
#include "thermo_input_detail.hpp"

#include <algorithm>
#include <climits>
#include <cmath>
#include <fstream>
#include <memory>
#include <string_view>

namespace hundun::detail {
namespace {
using namespace case_input;
using Value=yyjson_val*;
constexpr Status kCase{StatusCode::invalid_case,858U};

bool text_file(const std::filesystem::path& path,std::uint64_t limit,std::string& text) {
  std::error_code ec;
  const auto n=std::filesystem::file_size(path,ec);
  if(ec || !n || n>limit) return false;
  std::ifstream stream(path,std::ios::binary);
  text.resize(n);
  return bool(stream.read(text.data(),std::streamsize(n))) && stream.peek()==EOF;
}

Status diffusion(Value obj,const ThermophysicalSpec& spec,GasCase& c) {
  if(!obj) return {};
  if(c.control.scheme==GasScheme::sharp) return kCase;
  auto& t=c.transport;
  const auto n=c.names.size();
  if(!c.phase.empty()) {
    if(!gas_keys(obj,{"model","schmidt"}) || string_value(obj,"model")!="mixture") return kCase;
    if(auto* sc=yyjson_obj_get(obj,"schmidt")) {
      double value{};
      if(!finite_real(sc,value) || value<=0. || !std::isfinite(1./value)) return kCase;
      t.molecular_schmidt=value;
    }
    t.mechanism=&c.mechanism;
    t.composition.resize(n);
    t.mass_flux.resize(n);
    c.grid.transport=&t;
    return {};
  }
  if(!gas_keys(obj,{"schmidt"})) return kCase;
  auto* sc=yyjson_obj_get(obj,"schmidt");
  if(yyjson_is_obj(sc) && yyjson_obj_size(sc)!=n) return kCase;
  if(n>1 || sc) {
    for(const auto& name:c.names) {
      auto* v=yyjson_is_obj(sc)?yyjson_obj_get(sc,name.c_str()):sc;
      double value{};
      if(!finite_real(v,value) || !(value>0.) || !std::isfinite(1./value)) return kCase;
      t.inverse_sc.push_back(1./value);
    }
  }
  t.composition.resize(n);
  t.mass_flux.resize(n);
  c.grid.transport=&t;
  return TransportPlan::compile(spec,c.gas.thermo(),t.material);
}

Status turbulence(Value obj,GasCase& c) {
  if(!obj) return {};
  if(!c.grid.transport || !gas_keys(obj,{"model","coefficient","turbulent_prandtl","turbulent_schmidt"}))
    return kCase;
  auto& spec=c.transport.turbulence;
  const auto model=string_value(obj,"model");
  if(!model || !parse_turbulence(*model,spec.kind)) return kCase;
  c.transport.track_energy=true;
  if(spec.kind==TurbulenceKind::none) return yyjson_obj_size(obj)==1?Status{}:kCase;
#ifdef HUNDUN_AMREX_RUNNER
  if(spec.kind!=TurbulenceKind::vreman) return kCase;
#endif
  if(!turbulence_options(obj,spec.kind,spec.smagorinsky_coefficient,false)) return kCase;
  auto ratio=[&](const char* name,double& value) {
    const auto input=yyjson_obj_get(obj,name);
    return !input || (finite_real(input,value) && value>0. && std::isfinite(1./value));
  };
  if(!ratio("turbulent_prandtl",spec.turbulent_prandtl) ||
     !ratio("turbulent_schmidt",spec.turbulent_schmidt)) return kCase;
  return {};
}

Status chemistry(Value obj,GasCase& c,bool mixing_supported) {
  if(!obj) return {};
  if(object_has_exact_keys(obj,{"model"}) && string_value(obj,"model")=="none") {
    if(c.phase.empty()) return kCase;
    c.transport_budget=true;
    return {};
  }
  if(c.phase.empty() || c.control.scheme==GasScheme::sharp ||
     !gas_keys(obj,{"model","rtol","atol","max_steps","rates","c_z","max_mixing_step_s",
                    "distribution","integrator","temperature_min_k","temperature_max_k"})) return kCase;
  ReactionInput input;
  if(yyjson_obj_get(obj,"integrator")) {
    input.progress=progress_limit(string_value(obj,"integrator").value_or(""));
    if(!input.progress) return kCase;
  }
  auto* lower=yyjson_obj_get(obj,"temperature_min_k");
  auto* upper=yyjson_obj_get(obj,"temperature_max_k");
  if((lower && !finite_real(lower,input.range.minimum_k)) ||
     (upper && !finite_real(upper,input.range.maximum_k)) || !input.range.valid()) return kCase;
  input.min_explicit=lower!=nullptr;
  input.max_explicit=upper!=nullptr;
  std::optional<double> mixing;
  if(string_value(obj,"model")=="pasr_algebraic_v1") {
    double coefficient{};
    if(!mixing_supported || !c.grid.transport || !finite_real(yyjson_obj_get(obj,"c_z"),coefficient) ||
       !(coefficient>0.)) return kCase;
    mixing=coefficient;
  } else if(string_value(obj,"model")!="constant_volume" || yyjson_obj_get(obj,"c_z")) return kCase;
  if(yyjson_obj_get(obj,"rates") && string_value(obj,"rates")!="auto" &&
      string_value(obj,"rates")!="direct") return kCase;
  c.rates=string_value(obj,"rates").value_or("auto");
  double interval{};
  if(auto* value=yyjson_obj_get(obj,"max_mixing_step_s"))
    if(!mixing || !finite_real(value,interval) || !(interval>0.)) return kCase;
  GasTolerances ctl;
  auto* r=yyjson_obj_get(obj,"rtol");
  auto* a=yyjson_obj_get(obj,"atol");
  auto* m=yyjson_obj_get(obj,"max_steps");
  if((r && !finite_real(r,ctl.relative)) || (a && !finite_real(a,ctl.absolute)) ||
     (m && (!yyjson_is_uint(m) || yyjson_get_uint(m)>INT_MAX))) return kCase;
  if(m) ctl.steps=int(yyjson_get_uint(m));
  c.grid.reaction=&c.reaction;
  return c.reaction.prepare(c.mechanism,ctl,mixing,interval,input);
}

bool species_scales(Value obj,GasCase& c) {
  if(!obj) return true;
  if(!c.grid.reaction || !yyjson_is_obj(obj) || !yyjson_obj_size(obj)) return false;
  auto& scale=c.amr.inverse_species_scale;
  scale.assign(c.names.size(),1.);
  std::size_t i{},size{};
  Value key{},value{};
  yyjson_obj_foreach(obj,i,size,key,value) {
    const std::string_view name(yyjson_get_str(key),yyjson_get_len(key));
    const auto it=std::find(c.names.begin(),c.names.end(),name);
    double fraction{};
    if(it==c.names.end() || !finite_real(value,fraction) ||
       !(fraction>0. && fraction<=1.) || !std::isfinite(1./fraction)) return false;
    scale[std::size_t(it-c.names.begin())]=1./fraction;
  }
  return true;
}

bool pdf_plan(Value obj,GasCase& c,GasPdf& q) {
  if(!obj) return true;
#if defined(HUNDUN_AMREX_RUNNER)
  (void)c; (void)q;
  return false;
#else

  auto* n=yyjson_obj_get(obj,"fields");
  auto* seed=yyjson_obj_get(obj,"seed");
  auto* state=yyjson_obj_get(obj,"random_state");
  const auto model=string_value(obj,"model");
  q.root=model=="reactant_root_v1";
  q.dynamic=string_value(obj,"c_phi")=="dynamic";
  if(q.root) {
    const auto branch=string_value(obj,"initial_branch");
    q.sign=branch=="upper"?1:branch=="lower"?-1:0;
    if(!c.grid.reaction || !q.sign ||
       !finite_real(yyjson_obj_get(obj,"weak_kg_m3_s"),q.weak) || q.weak<=0.) return false;
  } else if(model!="iem" || q.dynamic || yyjson_obj_get(obj,"initial_branch") ||
            yyjson_obj_get(obj,"weak_kg_m3_s")) return false;
  if(!gas_keys(obj,{"model","fields","seed","random_state","fuel","oxidizer","c_phi",
                    "pair_spread","initial_branch","weak_kg_m3_s"}) ||
     c.names.size()<2 ||
     !yyjson_is_uint(n) || !esf::valid_field_count(yyjson_get_uint(n)) ||
     (!q.dynamic && (!finite_real(yyjson_obj_get(obj,"c_phi"),q.cd) || q.cd<=0.)) ||
     bool(seed)==bool(state)) return false;
  if(auto* v=yyjson_obj_get(obj,"pair_spread"))
    if(!finite_real(v,q.spread) || q.spread<0. || q.spread>=1.) return false;
  q.fields=int(yyjson_get_uint(n));
  if(c.names.size()>std::size_t((INT_MAX-12)/(q.fields+1))) return false;
  if(seed) {
    if(!yyjson_is_uint(seed)) return false;
    q.seed=yyjson_get_uint(seed);
  } else {
    if(!yyjson_is_arr(state) || yyjson_arr_size(state)!=q.stream.size()) return false;
    q.coast=true;
    for(std::size_t j=0;j<q.stream.size();++j) {
      auto* x=yyjson_arr_get(state,j);
      if(!yyjson_is_int(x) || (yyjson_is_uint(x) && yyjson_get_uint(x)>INT_MAX) ||
         yyjson_get_sint(x)<INT_MIN) return false;
      q.stream[j]=int(yyjson_get_sint(x));
    }
  }
  auto bind=[&](const char* key) {
    const auto name=string_value(obj,key);
    for(std::size_t k=0;k<c.names.size();++k) if(name==c.names[k]) return int(k);
    return -1;
  };
  q.fuel=bind("fuel");
  q.oxidizer=bind("oxidizer");
  return q.fuel>=0 && q.oxidizer>=0 && q.oxidizer!=q.fuel;
#endif
}

Status material(Value root,const std::filesystem::path& dir,GasCase& c,Hash64& identity) {
  auto* mechanism=yyjson_obj_get(root,"mechanism");
  if(mechanism && (yyjson_obj_get(root,"thermo") ||
      !object_has_exact_keys(mechanism,{"file","phase"}))) return kCase;
  const auto file=mechanism?string_value(mechanism,"file"):string_value(root,"thermo");
  const auto closure=string_value(root,"closure");
  if(!file || !closure || file->find('\0')!=std::string_view::npos) return kCase;
  std::string table;
  if(!text_file(dir/std::filesystem::path(*file),kMaxThermophysicalFileBytes,table))
    return {StatusCode::invalid_case,859U};
  ThermophysicalSpec spec;
  Status status;
  if(mechanism) {
#if defined(HUNDUN_AMREX_RUNNER)
    return {StatusCode::invalid_case,871U}; // no Cantera in this target
#else
    const auto phase=string_value(mechanism,"phase");
    RuntimeSha256Digest digest{};
    if(!phase || phase->empty() || phase->find('\0')!=std::string_view::npos ||
       !runtime_sha256_bytes({reinterpret_cast<const std::uint8_t*>(table.data()),table.size()},digest))
      return kCase;
    c.phase=*phase;
    c.digest=digest.data();
    status=c.mechanism.open(dir/std::filesystem::path(*file),c.phase,c.digest,std::string(*closure),spec);
#endif
  } else status=parse_thermophysical_text(table,spec);
  if(!status) return status;
  spec.data_file=*file;
  if(mechanism) {
    c.names=c.mechanism.names();
  } else {
    for(const auto& species:spec.species)
      if(species.stable_name!=*closure) c.names.push_back(species.stable_name);
    c.names.emplace_back(*closure);
  }
  if(c.names.size()!=spec.species.size() || c.names.empty() || c.names.back()!=*closure)
    return kCase;
  std::vector<TransportedScalarSpec> fields;
  for(std::size_t i=0;i+1<c.names.size();++i)
    fields.push_back({c.names[i],TransportedScalarRole::species});
  status=SupersonicGas::compile(spec,{fields.data(),fields.size()},c.gas);
  if(!status) return status;
  identity.text(table);
  identity.integer(c.gas.thermo().fingerprint());
  status=diffusion(yyjson_obj_get(root,"transport"),spec,c);
  if(status) status=turbulence(yyjson_obj_get(root,"turbulence"),c);
  const bool mixing=yyjson_obj_get(root,"blocks") || yyjson_obj_get(root,"amr");
  return status?chemistry(yyjson_obj_get(root,"chemistry"),c,mixing):status;
}

}  // namespace

Status read_gas_case(const std::filesystem::path& dir,GasCase& c) {
  std::string input;
  if(!text_file(dir/"supersonic.json",kMaxJsonBytes,input)) return kCase;
  std::unique_ptr<yyjson_doc,decltype(&yyjson_doc_free)> doc(
      yyjson_read(input.data(),input.size(),0),yyjson_doc_free);
  auto* root=yyjson_doc_get_root(doc.get());
  if(!root || has_duplicate_keys(root,0) ||
     !gas_keys(root,{"solver","units","scheme","reconstruction","time_integrator","thermal_moment","pressure_flux","pressure_coupling",
                 "imex_table","pressure_tolerances","local_opening_step","wall_trace","resolve_frequency_hz","pdf","sampling","amr","cfl",
                 "blocks","cells","length_m","area_m2","axes_file","origin_m",
                 "thermo","mechanism","closure","initial","regions","boundaries","transport","chemistry",
                 "turbulence","velocity_file","solids","fluid_marker","wall_zones","inlet_faces","spray","patches","wall_profiles","wall_flux","limiter_length_m","channel_m"}) ||
     (string_value(root,"solver")!="supersonic" && string_value(root,"solver")!="all_speed" &&
      string_value(root,"solver")!="pressure") || string_value(root,"units")!="SI" ||
     !finite_real(yyjson_obj_get(root,"cfl"),c.control.cfl) ||
     !(c.control.cfl>0. && c.control.cfl<=1.)) return kCase;
  if(!yyjson_obj_get(root,"blocks") &&
     (yyjson_obj_get(root,"imex_table") || yyjson_obj_get(root,"pressure_tolerances") ||
      yyjson_obj_get(root,"local_opening_step") ||
      yyjson_obj_get(root,"wall_trace") || yyjson_obj_get(root,"reconstruction") ||
      (yyjson_obj_get(root,"pressure_flux") &&
       (string_value(root,"solver")!="pressure" || !yyjson_obj_get(root,"amr"))))) return kCase;
  if(!yyjson_obj_get(root,"blocks") && yyjson_obj_get(root,"pressure_coupling")) {
    if(string_value(root,"pressure_coupling")!="nested" || string_value(root,"solver")!="pressure" ||
       !yyjson_obj_get(root,"amr")) return kCase;
    c.amr.nested=true;
  }
  const auto scheme=string_value(root,"scheme");
  if(string_value(root,"solver")=="pressure") {
    if(yyjson_obj_get(root,"blocks")) {
      if(scheme!="pressure_correction") return kCase;
      c.control.scheme=GasScheme::pressure_correction;
    } else {
#if defined(HUNDUN_AMREX) && !defined(HUNDUN_AMREX_RUNNER)
      if(!yyjson_obj_get(root,"amr") || scheme!="muscl" ||
         string_value(root,"time_integrator")!="gkc") return kCase;
      c.amr.pressure=true;
      if(yyjson_obj_get(root,"pressure_flux")) {
        if(string_value(root,"pressure_flux")!="hybrid")
          return kCase;
        c.amr.hybrid=true;
      }
      c.control.scheme=GasScheme::muscl;
#else
      return kCase;
#endif
    }
  } else if(scheme=="hlle") c.control.scheme=GasScheme::hlle;
  else if(scheme=="hllc") c.control.scheme=GasScheme::hllc;
  else if(scheme=="muscl") c.control.scheme=GasScheme::muscl;
  else if(scheme=="sharp") c.control.scheme=GasScheme::sharp;
  else if(scheme=="teno") c.control.scheme=GasScheme::teno;
  else return kCase;
  c.control.all_speed=string_value(root,"solver")=="all_speed";
  if(c.control.all_speed && c.control.scheme!=GasScheme::muscl &&
     c.control.scheme!=GasScheme::hllc) return kCase;
  if(yyjson_obj_get(root,"time_integrator") && !yyjson_obj_get(root,"blocks")) {
    const auto method=string_value(root,"time_integrator");
    if(method=="acoustic" && c.control.all_speed && scheme=="muscl") c.control.acoustic=true;
    else if(!c.amr.pressure && method!="ssprk3") return kCase;
  }
  if(auto* moment=yyjson_obj_get(root,"thermal_moment")) {
    if(!yyjson_is_bool(moment) || !c.control.acoustic) return kCase;
    c.thermal_moment=yyjson_get_bool(moment);
  }
  if(auto* frequency=yyjson_obj_get(root,"resolve_frequency_hz")) {
    if(!c.control.acoustic && !c.amr.pressure && !(c.control.scheme==GasScheme::pressure_correction &&
       (string_value(root,"time_integrator")=="gkc" ||
        (yyjson_obj_get(root,"blocks") && string_value(root,"time_integrator")=="imex")))) return kCase;
    if(!finite_real(frequency,c.control.resolve_frequency_hz) ||
       !(c.control.resolve_frequency_hz>0.)) return kCase;
  }
  if(yyjson_obj_get(root,"wall_flux")) {
    const auto flux=string_value(root,"wall_flux");
    if(flux=="riemann") c.control.wall_flux=GasWallFlux::riemann;
    else if(flux=="thermal") c.control.wall_flux=GasWallFlux::thermal;
    else if(flux=="mirror") c.control.wall_flux=GasWallFlux::mirror;
    else return kCase;
  }
  if(auto* length=yyjson_obj_get(root,"limiter_length_m")) {
    if(c.control.scheme!=GasScheme::muscl || !finite_real(length,c.control.limiter_length) ||
       !(c.control.limiter_length>0.)) return kCase;
  }
  if(auto* sample=yyjson_obj_get(root,"sampling")) {
    if(c.control.scheme==GasScheme::sharp || yyjson_obj_get(root,"channel_m") ||
       !gas_keys(sample,{"points_m","first_step","output_interval"})) return kCase;
    const auto positive=[&](const char* key,std::uint64_t& dst) {
      auto* value=yyjson_obj_get(sample,key);
      if(!value) return true;
      if(!yyjson_is_uint(value) || !yyjson_get_uint(value)) return false;
      dst=yyjson_get_uint(value);
      return true;
    };
#ifdef HUNDUN_AMREX_RUNNER
    return kCase;
#else
    if(auto* amr=yyjson_obj_get(root,"amr"))
      if(yyjson_obj_get(amr,"kapila") || yyjson_obj_get(amr,"orifice")) return kCase;
#endif
    auto& plan=c.sampling;
    auto* points=yyjson_obj_get(sample,"points_m");
    if(!positive("first_step",plan.first) || !positive("output_interval",plan.interval) ||
       !yyjson_arr_size(points)) return kCase;
    std::size_t i{},n{};
    yyjson_val* point{};
    yyjson_arr_foreach(points,i,n,point) {
      Real3 x;
      if(!parse_real3(point,x)) return kCase;
      plan.points.push_back(x);
    }
  }
  Hash64 identity;
  identity.text(input);
  c.mesh.limits={UINT64_C(1)<<32,UINT64_C(16)<<30};
  if(!yyjson_obj_get(root,"blocks")) {
    auto* obj=yyjson_obj_get(root,"chemistry");
    if(yyjson_obj_get(obj,"distribution") || yyjson_obj_get(obj,"integrator")) return kCase;
  }
  const auto status=material(root,dir,c,identity);
  if(!status) return status;
  if(yyjson_obj_get(root,"blocks")) {
#ifdef HUNDUN_AMREX_RUNNER
    return kCase;
#else
    if(!read_block_plan(root,dir,c)) return kCase;
    if(auto* pdf=yyjson_obj_get(root,"pdf")) {
      if(!pdf_plan(pdf,c,c.block_pdf) || !c.grid.transport || c.reaction.pasr() ||
         c.block_pdf.coast || c.block_pdf.dynamic || c.blocks->seed) return kCase;
    }
    if(auto* spray=yyjson_obj_get(root,"spray")) {
      if(!c.mechanism.phase_view() || !parse_spray(spray,c.drops.emplace(),true) ||
         (c.drops->breakup!=SprayBreakupModel::none && c.drops->breakup!=SprayBreakupModel::tab) ||
         c.drops->evaporation!=spray::EvaporationModel::abramzon_sirignano) return kCase;
    }
    c.identity=identity.finish();
    return {};
#endif
  }
  if(yyjson_obj_get(root,"pdf")) return kCase;
  if(!gas_mesh(root,c)) return {StatusCode::invalid_case,860U};
  if(yyjson_obj_get(root,"axes_file")) {
#if defined(HUNDUN_AMREX_RUNNER)
    return kCase;
#else
    const auto file=string_value(root,"axes_file");
    if(!file || file->empty() || file->find('\0')!=std::string_view::npos || !c.areas.empty() ||
       c.control.scheme==GasScheme::sharp || c.control.scheme==GasScheme::teno) return kCase;
    auto& mesh=c.mesh;
    mesh.kind=GeometryKind::runtime_axes_v1;
    mesh.axes_file=std::filesystem::path(*file);
    std::string text;
    if(!text_file(dir/mesh.axes_file,kMaxJsonBytes,text) ||
       !parse_reference_runtime_axes(text,mesh,mesh.runtime_faces)) return kCase;
    identity.text(text);
#endif
  }
  if((yyjson_obj_get(root,"wall_zones") || yyjson_obj_get(root,"inlet_faces")) &&
     !yyjson_obj_get(root,"fluid_marker")) return kCase;
  if(yyjson_obj_get(root,"fluid_marker")) {
#ifdef HUNDUN_AMREX_RUNNER
    return kCase;
#else
    std::filesystem::path path;
    const auto file=string_value(root,"fluid_marker");
    // Fixed-grid TENO uses the same solid labels and three-layer halo as boxes.
    const bool fixed_teno=c.control.scheme==GasScheme::teno && !yyjson_obj_get(root,"amr");
    if(!file || !valid_direct_name(*file,".d",path) || yyjson_obj_get(root,"solids") ||
       yyjson_obj_get(root,"channel_m") || !c.areas.empty() || !c.grid.transport ||
       (c.control.scheme!=GasScheme::muscl && !fixed_teno) ||
       !text_file(dir/path,marker_size(c.mesh.exact_cells),c.fluid_marker) ||
       !valid_marker(c.mesh.exact_cells,c.fluid_marker))
      return {StatusCode::invalid_case,880U};
    identity.text(c.fluid_marker);
    if(yyjson_obj_get(root,"wall_zones")) {
      const auto data=string_value(root,"wall_zones");
      if(!data || !valid_direct_name(*data,".d",path) || c.control.acoustic ||
         !text_file(dir/path,kMaxReferencedFileBytes,c.wall_table) || c.wall_table.empty())
        return kCase;
      identity.text(c.wall_table);
    }
    if(yyjson_obj_get(root,"inlet_faces")) {
      const auto data=string_value(root,"inlet_faces");
      if(!data || !valid_direct_name(*data,".d",path) || c.control.acoustic ||
         yyjson_obj_get(root,"amr") || yyjson_obj_get(root,"spray") ||
         !text_file(dir/path,kMaxReferencedFileBytes,c.inlet_table) || c.inlet_table.empty())
        return kCase;
      identity.text(c.inlet_table);
    }
    c.solids.resize(1);
    c.solids.front().wall.kind=GasPortKind::no_slip;
#endif
  } else if(!gas_solids(yyjson_obj_get(root,"solids"),c)) return {StatusCode::invalid_case,880U};
  if(!gas_regions(root,c)) return {StatusCode::invalid_case,861U};
  if(yyjson_obj_get(root,"velocity_file")) {
    const auto name=string_value(root,"velocity_file");
    if(!name || name->empty() || name->find('\0')!=std::string_view::npos) return kCase;
    c.velocity_file=dir/std::filesystem::path(*name);
  }
  c.channel.mapped=yyjson_obj_get(root,"channel_m")!=nullptr;
  if(!gas_ports(root,c) ||
     (!c.areas.empty() && c.grid.boundary[0]==GasBoundary::periodic && c.areas.front()!=c.areas.back()))
    return {StatusCode::invalid_case,862U};
  if(!c.fluid_marker.empty() && c.control.scheme==GasScheme::teno)
    for(const auto& port:c.grid.ports)
      if(port.wall_law!=GasWallLaw::resolved) return {StatusCode::invalid_case,880U};
  if(!gas_channel(yyjson_obj_get(root,"channel_m"),c)) return {StatusCode::invalid_case,882U};
  c.implicit_wall=!yyjson_obj_get(root,"wall_flux") &&
      (!c.solids.empty() || std::any_of(c.has_wall.begin(),c.has_wall.end(),[](bool x){return x;}));
  if(auto* spray=yyjson_obj_get(root,"spray")) {
#ifdef HUNDUN_AMREX_RUNNER
    return kCase;
#else
    if(yyjson_obj_get(root,"amr") || yyjson_obj_get(root,"solids") ||
       c.channel.mapped || !c.areas.empty() || !c.mechanism.phase_view() ||
       c.control.acoustic || c.control.scheme!=GasScheme::muscl ||
       !c.control.all_speed || !parse_spray(spray,c.drops.emplace()) ||
       c.drops->breakup!=SprayBreakupModel::none ||
       c.drops->evaporation!=spray::EvaporationModel::abramzon_sirignano) return kCase;
#endif
  }
  if(auto* amr=yyjson_obj_get(root,"amr")) {
    if(!gas_keys(amr,{"block_cells","fine","adapt","subcells","pdf","spray","orifice","kapila","thermal_moment","profile"}) ||
       !pdf_plan(yyjson_obj_get(amr,"pdf"),c,c.amr.pdf)) return kCase;
    // A passive, inviscid four-sample limit exercises the same remap
    // without adding a viscosity or a chemistry source to a contact.
    if(c.amr.pdf.fields && !c.grid.transport &&
       (c.grid.reaction || !yyjson_is_true(yyjson_obj_get(amr,"thermal_moment")))) return kCase;
    if(auto* profile=yyjson_obj_get(amr,"profile")) {
      if(!yyjson_is_bool(profile)) return kCase;
      c.amr.profile=yyjson_get_bool(profile);
#ifdef HUNDUN_AMREX_RUNNER
      if(c.amr.profile) return kCase;
#endif
    }
    if(auto* spray=yyjson_obj_get(amr,"spray")) {
#if defined(HUNDUN_AMREX) && !defined(HUNDUN_AMREX_RUNNER)
      if(!read_spray(spray,c,dir) || yyjson_obj_get(amr,"subcells") ||
         (!c.fluid_marker.empty() && !c.amr.spray.film)) return kCase;
#else
      return kCase;
#endif
    }
    if(auto* plate=yyjson_obj_get(amr,"orifice")) {
#if defined(HUNDUN_AMREX) && !defined(HUNDUN_AMREX_RUNNER)
      if(yyjson_obj_get(amr,"adapt") || !read_orifice(plate,c)) return kCase;
#else
      return kCase;
#endif
    }
    auto* size=yyjson_obj_get(amr,"block_cells");
    if(!yyjson_is_uint(size) || yyjson_get_uint(size)<4 || yyjson_get_uint(size)>INT_MAX) return kCase;
    c.amr.block=int(yyjson_get_uint(size));
    if(yyjson_obj_get(amr,"subcells")) {
#if defined(HUNDUN_AMREX) && !defined(HUNDUN_AMREX_RUNNER)
      const auto name=string_value(amr,"subcells");
      const auto n=c.mesh.exact_cells;
      std::filesystem::path file;
      std::string mask;
      auto& sub=c.amr.subcells;
      if(!name || !valid_direct_name(*name,".d",file) || c.fluid_marker.empty() || !c.wall_table.empty() ||
         !text_file(dir/file,kMaxReferencedFileBytes,mask) || !sub.read(mask,n,c.fluid_marker) ||
         c.amr.block%sub.ratio || std::max({n.x,n.y,n.z})>INT_MAX/sub.ratio ||
         string_value(amr,"fine")=="regions") return kCase;
      identity.text(mask);
      // The disk marker stays binary. Only the in-memory hierarchy
      // distinguishes a covered mixed parent from a pure coarse cell.
      for(const auto& cell:sub.mixed) c.fluid_marker[cell.index]=2;
#else
      return kCase;
#endif
    }
    if(auto* adapt=yyjson_obj_get(amr,"adapt")) {
      if(!gas_keys(adapt,{"interval","period_s","hold","refine","coarsen","max_fuel_variance_loss",
                          "species_scale","protect_walls","reactor_cost"}) ||
         !species_scales(yyjson_obj_get(adapt,"species_scale"),c)) return kCase;
      if(auto* price=yyjson_obj_get(adapt,"reactor_cost")) {
#ifdef HUNDUN_AMREX_RUNNER
        return kCase;
#else
        if(!c.grid.reaction || !gas_keys(price,{"setup","per_cell"}) ||
           !finite_real(yyjson_obj_get(price,"setup"),c.amr.reactor_setup) ||
           !finite_real(yyjson_obj_get(price,"per_cell"),c.amr.reactor_slot) ||
           c.amr.reactor_setup<0. || c.amr.reactor_slot<0. ||
           !(c.amr.reactor_setup>0. || c.amr.reactor_slot>0.)) return kCase;
#endif
      }
      if(auto* protect=yyjson_obj_get(adapt,"protect_walls")) {
        if(!yyjson_is_bool(protect) || c.fluid_marker.empty()) return kCase;
        c.amr.protect_walls=yyjson_get_bool(protect);
      }
      if(auto* limit=yyjson_obj_get(adapt,"max_fuel_variance_loss")) {
        if(!c.amr.pdf.fields || !finite_real(limit,c.amr.max_fuel_variance_loss) ||
           c.amr.max_fuel_variance_loss<0.) return kCase;
      }
      auto* interval=yyjson_obj_get(adapt,"interval");
      auto* hold=yyjson_obj_get(adapt,"hold");
      const auto n=c.mesh.exact_cells;
      auto& plan=c.amr;
      if(plan.block%2 || std::max({n.x,n.y,n.z})>INT_MAX/2 ||
         !yyjson_is_uint(interval) || !yyjson_get_uint(interval) ||
         yyjson_get_uint(interval)>INT_MAX/2 ||
         !yyjson_is_uint(hold) || yyjson_get_uint(hold)>UINT_MAX ||
         !finite_real(yyjson_obj_get(adapt,"refine"),plan.refine_jump) ||
         !finite_real(yyjson_obj_get(adapt,"coarsen"),plan.coarsen_jump) ||
         !(plan.refine_jump>plan.coarsen_jump && plan.coarsen_jump>0.)) return kCase;
      if(auto* period=yyjson_obj_get(adapt,"period_s")) {
        if(!finite_real(period,plan.period_s) || !(plan.period_s>0.)) return kCase;
#ifdef HUNDUN_AMREX_RUNNER
        return kCase; // CPU hierarchy only
#endif
      }
      plan.interval=unsigned(yyjson_get_uint(interval));
      plan.hold=unsigned(yyjson_get_uint(hold));
    }
    if(string_value(amr,"fine")=="regions") {
      if(!c.amr.interval || !c.grid.reaction || c.regions.size()<2) return kCase;
      c.amr.region_seed=true;
    } else if(auto* boxes=yyjson_obj_get(amr,"fine")) {
      const auto count=yyjson_is_arr(boxes)?yyjson_arr_size(boxes):1U;
      // CutPlate measures a single shared station with a fixed refinement side.
      if(!count || count>INT_MAX || (count>1 && c.amr.orifice.last) || c.amr.block%2)
        return kCase;
      const auto n=c.mesh.exact_cells;
      auto corner=[](Value v,Int3& q) {
        if(!yyjson_is_arr(v) || yyjson_arr_size(v)!=3) return false;
        int* x[]{&q.x,&q.y,&q.z};
        for(int d=0;d<3;++d) {
          auto* a=yyjson_arr_get(v,d);
          if(!yyjson_is_uint(a) || yyjson_get_uint(a)>INT_MAX/2) return false;
          *x[d]=int(yyjson_get_uint(a));
        }
        return true;
      };
      auto it=yyjson_arr_iter_with(boxes);
      for(std::size_t i=0;i<count;++i) {
        auto* box=yyjson_is_arr(boxes)?yyjson_arr_iter_next(&it):boxes;
        if(!gas_keys(box,{"lower","upper","keep"})) return kCase;
        auto& b=c.amr.fine.emplace_back();
        if(auto* keep=yyjson_obj_get(box,"keep")) {
          if(!yyjson_is_bool(keep)) return kCase;
          b.keep=yyjson_get_bool(keep);
        }
        const auto& lo=b.lower;
        const auto& hi=b.upper;
        if(!corner(yyjson_obj_get(box,"lower"),b.lower) || !corner(yyjson_obj_get(box,"upper"),b.upper) ||
           lo.x>=hi.x || lo.y>=hi.y || lo.z>=hi.z || hi.x>n.x || hi.y>n.y || hi.z>n.z ||
           std::max({n.x,n.y,n.z})>INT_MAX/2) return kCase;
      }
    }
    if(auto* moment=yyjson_obj_get(amr,"thermal_moment")) {
#if defined(HUNDUN_AMREX) && !defined(HUNDUN_AMREX_RUNNER)
      if(!yyjson_is_bool(moment)) return kCase;
      c.amr.thermal_moment=yyjson_get_bool(moment);
      if(c.amr.thermal_moment && ((c.amr.pdf.fields && c.amr.pdf.fields!=4) ||
         (c.amr.spray.vapor>=0 && (c.amr.pdf.fields!=4 || !c.amr.spray.film)) ||
         c.amr.orifice.last || yyjson_obj_get(amr,"kapila") || !c.areas.empty() ||
         c.control.scheme!=GasScheme::muscl)) return kCase;
#else
      return kCase;
#endif
    }
    if(auto* streams=yyjson_obj_get(amr,"kapila")) {
#if defined(HUNDUN_AMREX) && !defined(HUNDUN_AMREX_RUNNER)
      if(!read_streams(streams,c)) return kCase;
#else
      return kCase;
#endif
    }
    if(c.reaction.pasr() && (c.amr.pdf.fields || c.amr.kapila || c.amr.orifice.last ||
       c.amr.thermal_moment || !c.amr.subcells.mixed.empty() || !c.areas.empty())) return kCase;
  }
  if(c.amr.pressure && (c.amr.kapila || c.amr.orifice.last ||
      !c.areas.empty() || (!c.solids.empty() && c.fluid_marker.empty()) ||
      yyjson_obj_get(root,"wall_flux") || yyjson_obj_get(root,"spray") ||
      !c.widths.empty() || c.channel.mapped)) return kCase;
  if(c.amr.nested && (!c.amr.pressure || !c.pressure_window().staged_waves() ||
      c.amr.thermal_moment || c.amr.pdf.fields || c.amr.spray.vapor>=0)) return kCase;
  if(c.amr.pressure && c.pressure_window().staged_waves()) {
    // The acoustic response acts on wet faces individually. Only a
    // constant mass supply can replace part of a wall or an inlet.
    if(!c.amr.subcells.mixed.empty() ||
       (c.amr.spray.vapor>=0 && !c.amr.spray.film)) return kCase;
    const auto n=c.mesh.exact_cells;
    for(const auto& patch:c.patches) {
      const auto host=c.grid.ports[patch.side].kind;
      if(patch.immersed || patch.port.drive.size ||
         patch.port.kind!=GasPortKind::mass_flux_inlet ||
         (host!=GasPortKind::mass_flux_inlet && host!=GasPortKind::no_slip)) return kCase;
    }
    const int count[]{n.x,n.y,n.z};
    for(int d=0;d<3;++d) if(count[d]>1 && c.grid.boundary[d]!=GasBoundary::periodic)
      for(int k=0;k<2;++k) {
        const auto& port=c.grid.ports[2*d+k];
        if(port.kind==GasPortKind::slip || port.kind==GasPortKind::no_slip) continue;
        if(port.drive.size || (port.kind!=GasPortKind::mass_flux_inlet &&
           (port.kind!=GasPortKind::pressure_outlet || !(port.reference.pressure_pa>0.)))) return kCase;
      }
  }
  if(c.thermal_moment) {
    if(c.regions.size()!=2 || !c.gas.thermo().independent_species_count() ||
       c.grid.reaction || c.grid.transport || !c.velocity_file.empty() ||
       !c.widths.empty() || c.channel.mapped || !c.solids.empty() || !c.areas.empty()) return kCase;
    const auto n=c.mesh.exact_cells;
    const int count[]{n.x,n.y,n.z};
    for(unsigned d=0;d<3;++d) if(count[d]>1 && c.grid.boundary[d]!=GasBoundary::periodic)
      return kCase;
  }
  c.identity=identity.finish();
  return {};
}

#if !defined(HUNDUN_AMREX_RUNNER)
Status initialize_gas(GasRun& a,const std::filesystem::path* field) {
  auto& c=a.input;
  const auto b=a.patch.begin, n=a.patch.cells;
  const auto ns=c.gas.thermo().independent_species_count();
  const MeshBlock block{b,n,b,n,c.mesh.lower,c.mesh.minimum_spacing};
  const auto count=std::size_t(n.x)*n.y*n.z;
  c.grid.cells=n;
  const auto ports=bind_gas_ports(a);
  if(!ports) return ports;
  const auto widths=gas_widths(a);
  if(!widths) return widths;
  if(!c.areas.empty()) c.grid.area_m2={c.areas.data()+b.x,std::size_t(n.x)+1};
  a.states.resize(count);
  if(c.thermal_moment) {
    a.moments.assign(count,0.);
    c.grid.thermal_moment={a.moments.data(),count};
  }
  a.densities.resize(count*ns);
  const auto x=a.geometry.x().centres(), y=a.geometry.y().centres(), z=a.geometry.z().centres();
  for(std::size_t i=0;i<count;++i) {
    const auto q=block.index(i);
    const Real3 centre{x.data[q.x],y.data[q.y],z.data[q.z]};
    const auto* source=&c.initial(centre);
    auto& dst=a.states[i];
    dst=*source;
    dst.species_density={ns?a.densities.data()+i*ns:nullptr,ns};
    if(ns) std::copy_n(source->species_density.data,ns,dst.species_density.data);
  }
  a.ledger.boundary.resize(5+ns);
  if(c.grid.reaction) a.ledger.production.resize(ns);
  a.ledger.roundoff.resize(a.ledger.boundary.size()+1+a.ledger.production.size());
  if(!c.solids.empty()) {
    const auto status=label_gas_cells(a);
    if(!status) return status;
  }
  if(field) {
    const GasFieldPatch local{c.mesh.exact_cells,b,n};
    const auto status=read_gas_field(*field,local,ns,[&](Int3 id,const GasFieldPoint& q) {
      auto& dst=a.states[local.index(id)];
      const auto converted=c.gas.conserve({q.p,q.t,q.u,q.y},dst);
      if(!converted) return converted;
      return q.consistent(dst.density,dst.energy_density)?Status{}:kInitialGasField;
    });
    if(!status) return status;
  }
  if(c.velocity_file.empty()) integrate_gas(a,a.ledger.initial);
  return {};
}
#endif
}  // namespace hundun::detail
