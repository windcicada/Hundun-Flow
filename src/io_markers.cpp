// SPDX-License-Identifier: Apache-2.0
#include "app_identity_detail.hpp"
#include "io_case_json_detail.hpp"
#include "io_pressure_tolerances_detail.hpp"
#include "io_coast_grid_detail.hpp"
#include "io_deck_detail.hpp"

#include <algorithm>
#include <climits>
#include <cstdint>
#include <set>
#include <stdexcept>

namespace hundun::detail {

bool BlockWalls::read(yyjson_val* boundaries,double low,double high,
                      std::set<int>& markers,std::set<std::string>& names) {
  using namespace case_input;
  if(!only_keys(boundaries,{"remainder","zones","walls"})) return false;
  auto parse=[&](yyjson_val* v,BlockWall& wall) {
    const auto type=string_value(v,"type");
    auto* t=yyjson_obj_get(v,"temperature_k");
    if(type=="slip") return !t;
    if(type!="no_slip") return false;
    wall.no_slip=true;
    return !t || (finite_real(t,wall.temperature_k) && wall.temperature_k>=low &&
                  wall.temperature_k<=high);
  };
  *this={};
  if(string_value(boundaries,"remainder")!="slip") {
    auto* v=yyjson_obj_get(boundaries,"remainder");
    if(!only_keys(v,{"type","temperature_k"}) || !parse(v,remainder) || !remainder.no_slip)
      return false;
  }
  auto* list=yyjson_obj_get(boundaries,"walls");
  if(!list) return true;
  if(!yyjson_is_arr(list) || !yyjson_arr_size(list)) return false;
  std::size_t i{},n{};
  yyjson_val* item{};
  yyjson_arr_foreach(list,i,n,item) {
    auto& z=zones.emplace_back();
    if(!only_keys(item,{"name","markers","type","temperature_k"}) ||
       !parse(item,z.value)) return false;
    z.name=string_value(item,"name").value_or("");
    auto* ids=yyjson_obj_get(item,"markers");
    if(z.name.empty() || z.name=="walls" || !names.insert(z.name).second ||
       std::any_of(z.name.begin(),z.name.end(),[](unsigned char c){return c<32;}) ||
       !yyjson_is_arr(ids) || !yyjson_arr_size(ids)) return false;
    std::size_t j{},m{};
    yyjson_val* id{};
    yyjson_arr_foreach(ids,j,m,id) {
      if(!yyjson_is_int(id) || (yyjson_is_uint(id) && yyjson_get_uint(id)>INT_MAX) ||
         yyjson_get_sint(id)<INT_MIN) return false;
      const int code=int(yyjson_get_sint(id));
      if(!code || code==-100 || !markers.insert(code).second) return false;
      z.markers.push_back(code);
    }
  }
  return true;
}

void BlockWalls::write(std::ostream& out) const {
  auto value=[&](const BlockWall& w) {
    out<<R"("type":)"<<(w.no_slip?R"("no_slip")":R"("slip")");
    if(w.temperature_k>0.) out<<R"(,"temperature_k":)"<<w.temperature_k;
  };
  out<<R"("remainder":)";
  if(!remainder.no_slip) out<<R"("slip")";
  else {out<<'{';value(remainder);out<<'}';}
  if(zones.empty()) return;
  out<<R"(,"walls":[)";
  for(std::size_t i=0;i<zones.size();++i) {
    const auto& z=zones[i];
    out<<(i?",":"")<<R"({"name":)"<<combustor::quote(z.name)<<R"(,"markers":[)";
    for(std::size_t j=0;j<z.markers.size();++j) out<<(j?",":"")<<z.markers[j];
    out<<"],";
    value(z.value);
    out<<'}';
  }
  out<<']';
}
}  // namespace hundun::detail

namespace hundun::detail::combustor {
namespace {
using namespace case_input;
using Value=yyjson_val*;

void check(bool valid,const std::string& why) {
  if(!valid) throw std::invalid_argument(why);
}

std::string text(Value object,const char* key) {
  auto v=string_value(object,key);
  check(v && !v->empty() && v->find_first_of("\r\n\t")==std::string_view::npos &&
        v->find('\0')==std::string_view::npos,"invalid block "+std::string(key));
  return std::string(*v);
}

std::string digest(const Path& file,bool allow_empty=false) {
  RuntimeSha256Digest sha{};
  check(runtime_sha256_file(file,sha,allow_empty),"cannot fingerprint "+file.string());
  return sha.data();
}

void zones(Value obj,Setup& s) {
  auto* list=yyjson_obj_get(obj,"zones");
  std::set<int> used;
  std::set<std::string> names;
  check(yyjson_is_arr(list) && s.blocks->walls.read(obj,s.thermo.minimum_temperature,
                                                   s.thermo.maximum_temperature,used,names),
        "invalid block wall names, markers, temperature or remainder");
  std::size_t i{},n{};
  Value item{};
  yyjson_arr_foreach(list,i,n,item) {
    auto& z=s.blocks->zones.emplace_back();
    z.name=text(item,"name");
    auto* ids=yyjson_obj_get(item,"markers");
    check(z.name!="walls" && names.insert(z.name).second && yyjson_is_arr(ids) && yyjson_arr_size(ids),
          "expected unique zone name and native markers");
    std::size_t j{},m{};
    Value id{};
    yyjson_arr_foreach(ids,j,m,id) {
      check(yyjson_is_int(id) && (!yyjson_is_uint(id) || yyjson_get_uint(id)<=INT_MAX) &&
            yyjson_get_sint(id)>=INT_MIN && yyjson_get_sint(id)!=-100 &&
            used.insert(int(yyjson_get_sint(id))).second,"invalid or duplicate physical marker");
      z.markers.push_back(int(yyjson_get_sint(id)));
    }
    auto type=text(item,"type");
    const bool inlet=type=="inlet";
    const char* key=inlet?"state":"backflow";
    check((inlet || type=="pressure_outlet") &&
          only_keys(item,{"name","markers","layers","type",key,"response"}),"invalid block port "+z.name);
    if(yyjson_obj_get(item,"response")) {
      check(!inlet && outlet_response(text(item,"response"),z.response),
            "pressure outlet response must be isentropic, transonic or characteristic");
      check(z.response!=OutletResponse::transonic || !s.block_pressure() || s.blocks->hybrid,
            "transonic outlet requires hybrid pressure flux or explicit density");
    }
    if(auto* v=yyjson_obj_get(item,"layers")) {
      check(yyjson_is_uint(v) && (yyjson_get_uint(v)==1 || yyjson_get_uint(v)==2),
            "layers must be 1 or 2");
      z.layers=int(yyjson_get_uint(v));
    }
    z.kind=inlet?Port::inlet:Port::pressure_outlet;
    auto* state=yyjson_obj_get(item,key);
    check(yyjson_is_obj(state),"missing state at "+z.name);
    z.state=marker_state(state,s,z.name,z.kind);
    z.normal=string_value(state,"direction")=="normal";
  }
}

}  // namespace

void prepare_blocks(Value root,const Path& dir,const Path& stage,Setup& s) {
  check(only_keys(root,{"units","solver","reconstruction","pressure","mechanism","chemistry","mesh",
        "streams","initial","initial_profile","initial_field","initial_physical_file",
        "boundaries","transport","turbulence","spray","pdf","sampling","run"}),
        "invalid fixed partitioned gas controls");
  s.density_scheme="hllc";
  auto* obj=yyjson_obj_get(root,"mesh");
  const bool surface=yyjson_obj_get(obj,"stl_z_mm");
  const bool masks=yyjson_obj_get(obj,"cell_masks");
  auto* copy=yyjson_obj_get(obj,"copy_grid");
  check(surface ? object_has_exact_keys(obj,{"decomp","stl_z_mm"}) :
        masks ? (only_keys(obj,{"decomp","cell_masks","internal_faces","copy_grid"}) &&
                 (!copy || yyjson_is_bool(copy))) :
        (object_has_exact_keys(obj,{"decomp","all_fluid"}) && yyjson_is_true(yyjson_obj_get(obj,"all_fluid"))),
        "block mesh needs decomp and one of stl_z_mm, cell_masks or explicit all_fluid");
  auto& f=s.blocks.emplace().files;
  if(auto* choice=yyjson_obj_get(root,"pressure")) {
    PressureTime time{};
    check(pressure_io::engineering_keys(choice) &&
          pressure_time(text(choice,"time_integrator"),time),
          "block pressure.time_integrator must be midpoint, gkc or imex");
    if(pressure_io::specified(choice)) {
      check(s.block_pressure() && time==PressureTime::imex,
            "pressure tolerances require the pressure solver on fixed blocks with time_integrator=imex");
      check(pressure_io::read(choice,s.blocks->tolerances),
            "pressure relative tolerances must be in (0,1), absolute tolerance nonnegative and linear_policy fixed or inexact");
    }
    double frequency{};
    if(auto* value=yyjson_obj_get(choice,"resolve_frequency_hz"))
      check(staged(time) && finite_real(value,frequency) && frequency>0.,
            "resolve_frequency_hz requires gkc or imex and a positive frequency");
    const bool hybrid=yyjson_obj_get(choice,"flux")!=nullptr;
    if(hybrid)
      check(time==PressureTime::gkc && text(choice,"flux")=="hybrid",
            "hybrid pressure flux requires gkc");
    if(auto* value=yyjson_obj_get(choice,"local_opening_step")) {
      const bool passive=string_value(choice,"local_opening_step")=="passive";
      check(s.block_pressure() && time==PressureTime::imex && !hybrid && (yyjson_is_bool(value) || passive),
            "pressure.local_opening_step requires a boolean or passive on fixed IMEX pressure blocks without hybrid flux");
      check(!passive || !yyjson_obj_get(root,"spray"),"passive opening steps do not support spray");
      s.blocks->local_opening_step=passive || yyjson_get_bool(value);
      s.blocks->passive_opening_step=passive;
    }
    if(yyjson_obj_get(choice,"wall_trace")) {
      check(s.block_pressure() && time==PressureTime::imex && !hybrid &&
            string_value(choice,"wall_trace")=="acoustic",
            "pressure.wall_trace requires acoustic on fixed IMEX pressure blocks without hybrid flux");
      s.blocks->acoustic_wall=true;
    }
    const bool nested=yyjson_obj_get(choice,"coupling")!=nullptr;
    if(nested) {
      const auto coupling=text(choice,"coupling");
      const bool receiver=coupling=="receiver";
      check(coupling=="nested" || receiver,"block pressure.coupling must be nested or receiver");
      auto* transport=yyjson_obj_get(root,"transport");
      check((frequency>0. || time==PressureTime::imex) && !hybrid &&
            transport && (receiver || !yyjson_obj_get(root,"spray")),
            "block corrections require gas transport and pure projection using frequency-resolved gkc or imex; spray requires receiver");
      if(receiver)
        check(s.block_pressure() && time==PressureTime::imex && !s.blocks->tolerances.defaults() &&
              string_value(transport,"model")=="mixture",
              "receiver requires fixed IMEX pressure blocks, gas transport and non-default pressure controls");
      s.blocks->receiver=receiver;
    }
    if(s.block_pressure()) {
      s.blocks->nested=nested;
      s.blocks->time=time;
      s.blocks->hybrid=hybrid;
      s.blocks->frequency_hz=frequency;
    }
  }
  if(yyjson_obj_get(root,"reconstruction")) {
    const auto choice=text(root,"reconstruction");
    check(choice=="constant" || choice=="linear","block reconstruction requires constant or linear");
    s.blocks->linear=choice=="linear";
  }
  if(auto* v=yyjson_obj_get(root,"initial_profile")) s.profile=profile_settings(v,s);
  zones(yyjson_obj_get(root,"boundaries"),s);
  if(s.blocks->passive_opening_step) {
    bool supply=false,far=false;
    for(const auto& z:s.blocks->zones) {
      if(z.kind==Port::inlet && z.state.supply) supply=true;
      else if(z.kind==Port::pressure_outlet && z.response==OutletResponse::characteristic) far=true;
      else check(false,"passive opening steps require mass inlets and characteristic outlets only");
    }
    check(supply && far,"passive opening steps need both a mass inlet and a characteristic outlet");
  }
  auto link=[&](const Path& path) {
    // Keep logical symlink paths. Moving the complete parent directory
    // with its sources preserves the relative references.
    const auto p=std::filesystem::absolute(path).lexically_normal();
    const auto rel=p.lexically_relative(std::filesystem::absolute(stage).lexically_normal());
    return rel.empty()?p:rel;
  };
  auto* field=yyjson_obj_get(root,"initial_field");
  if(yyjson_obj_get(root,"initial_physical_file")) {
    const auto name=text(root,"initial_physical_file");
    const Path relative(name);
    check(!field && !s.profile && masks && !relative.has_root_path() &&
          !relative.filename().empty() && name.find_first_of("\\:")==std::string::npos &&
          !yyjson_obj_get(yyjson_obj_get(root,"pdf"),"pair_spread"),
          "initial_physical_file needs cell_masks, a relative path and no other initial fields");
    auto& initial=s.blocks->physical.emplace();
    initial.file=link(dir/relative);
    check(!initial.file.has_root_path(),"physical inputs must share a relative path with the case");
    initial.sha256=digest(dir/relative);
  } else if(auto* values=yyjson_obj_get(field,"block_values")) {
    check(!s.profile && masks && object_has_exact_keys(field,{"block_values"}) &&
          object_has_exact_keys(values,{"species","check_conserved"}) &&
          f.initial.bind(values,s.names),
          "block_values needs cell masks and distinct species in the target mechanism");
  } else if(field) {
    check(!s.profile && object_has_exact_keys(field,{"case","checkpoint"}),
          "use one initial gas source; partitioned initial_field needs case and checkpoint");
    auto& seed=s.blocks->seed.emplace();
    const auto path=dir/text(field,"case");
    auto checkpoint=(dir/text(field,"checkpoint")).lexically_normal();
    if(checkpoint.filename().empty()) checkpoint=checkpoint.parent_path();
    const auto run=checkpoint.parent_path().parent_path();
    check(checkpoint.parent_path().filename()=="Restart" &&
          std::filesystem::is_regular_file(path/"supersonic.json") &&
          std::filesystem::is_regular_file(run/"case_inputs.json") &&
          !check_case_inputs(path,{},run).empty(),
          "initial_field requires prepared gas inputs and their recorded Restart/sN");
    seed.root=link(path);
    seed.checkpoint=link(checkpoint);
    seed.inputs=digest(path/"case_inputs.json");
    seed.manifest=digest(checkpoint/"manifest");
    seed.roundoff=digest(checkpoint/"roundoff");
  }
  f.decomp=dir/text(obj,"decomp");
  // A one-shot VTK import owns a temporary grid. Stage only the named
  // native dependencies, and fingerprint the bytes the solver will read.
  const bool bundle=copy && yyjson_is_true(copy);
  const auto stored=stage/"Decomp";
  const auto source=f.decomp;
  if(bundle) {
    check(std::filesystem::create_directory(stored),"cannot stage the block grid");
    std::filesystem::copy_file(source/"config",stored/"config");
  }
  const auto& grid=bundle ? stored : source;
  const auto layout=read_coast_decomp(grid);
  f.config=digest(grid/"config");
  auto keep=[&](const Path& path,bool sparse=false) {
    if(!bundle) return digest(path,sparse);
    const auto target=stored/path.filename();
    std::filesystem::copy_file(path,target);
    return digest(target,sparse);
  };
  for(std::size_t i=0;i<layout.owned.size();++i)
    f.vertices.push_back(keep(f.grid(int(i))));
  f.decomp=link(grid);
  if(surface) {
    f.surface=dir/text(obj,"stl_z_mm");
    f.stl=digest(f.surface);
    f.surface=link(f.surface);
  } else if(masks) {
    f.masks=dir/text(obj,"cell_masks");
    for(std::size_t i=0;i<layout.owned.size();++i) {
      const auto path=block_mask(f.masks,int(i));
      const auto& n=layout.owned[i];
      check(std::filesystem::file_size(path)==std::uintmax_t(n[0])*n[1]*n[2],
            "fluid mask must have one byte per owned cell");
      f.fluid.push_back(keep(path));
    }
    if(!f.initial.species.empty()) {
      for(std::size_t i=0;i<layout.owned.size();++i)
        f.initial.sha256.push_back(keep(block_gas(source,int(i)),true));
    }
    f.masks=link(bundle ? stored : f.masks);
    if(yyjson_obj_get(obj,"internal_faces")) {
      f.internal=dir/text(obj,"internal_faces");
      for(std::size_t i=0;i<layout.owned.size();++i)
        f.markers.push_back(keep(block_faces(f.internal,int(i)),true));
      f.internal=link(bundle ? stored : f.internal);
    }
  }
}

void marker_metadata(std::ostream& out,const Setup& s) {
  if(s.blocks->linear) out<<R"(,"reconstruction":"linear")";
  const auto& values=s.blocks->files.initial;
  if(!values.species.empty()) {
    out<<R"(,"initial_field":{"type":"cell_data","evaluation":"parallel","time_s":0)"
       <<R"(,"uniform_role":"reference","check_conserved":)"<<(values.check_conserved?"true":"false")
       <<R"(,"species":[)";
    for(std::size_t i=0;i<values.species.size();++i) out<<(i?",":"")<<quote(values.species[i]);
    out<<"]}";
  }
  if(s.blocks->seed) {
    const auto& seed=*s.blocks->seed;
    out<<R"(,"initial_field":{"type":"checkpoint","evaluation":"parallel","time_s":0)"
       <<R"(,"source_inputs_sha256":)"<<quote(seed.inputs)
       <<R"(,"manifest_sha256":)"<<quote(seed.manifest)
       <<R"(,"roundoff_sha256":)"<<quote(seed.roundoff)
       <<R"(,"uniform_role":"reference"})";
  }
  if(s.blocks->physical) {
    out<<R"(,"initial_field":{"type":"physical","evaluation":"parallel","time_s":0)"
       <<R"(,"manifest_sha256":)"<<quote(s.blocks->physical->sha256)
       <<R"(,"history":"rebuild","uniform_role":"reference"})";
  }
  out<<R"(,"startup":{"stream":)"<<quote(s.initial.stream)
     <<R"(,"temperature_k":)"<<s.initial.temperature
     <<R"(,"pressure_pa":)"<<s.initial.pressure
     <<R"(,"velocity_m_s":)";
  triple(out,s.initial.velocity);
  out<<R"(,"density_kg_m3":)"<<s.startup.density;
  if(s.spray) out<<R"(,"liquid_feed_kg_s":)"<<s.startup.liquid_kg_s;
  out<<R"(,"inventory":"parallel"},"boundaries":{)";
  s.blocks->walls.write(out);
  out<<R"(,"zones":[)";
  bool first=true;
  for(const auto& z:s.blocks->zones) {
    out<<(first?"":",")<<R"({"name":)"<<quote(z.name)<<R"(,"stream":)"<<quote(z.state.stream)
       <<R"(,"type":)"<<quote(z.kind==Port::inlet?"inlet":"pressure_outlet")
       <<R"(,"layers":)"<<z.layers<<R"(,"markers":[)";
    for(std::size_t i=0;i<z.markers.size();++i) out<<(i?",":"")<<z.markers[i];
    out<<']';
    if(z.response!=OutletResponse::native) out<<R"(,"response":)"<<quote(outlet_response(z.response));
    if(z.state.supply) {
      const auto& feed=*z.state.supply;
      out<<R"(,"target_kg_s":)"<<feed.rate_kg_s;
      if(feed.rotation) {
        out<<R"(,"direction":)";
        axis_swirl(out,*feed.rotation);
      }
    }
    out<<'}';
    first=false;
  }
  out<<"]}";
}

}  // namespace hundun::detail::combustor
