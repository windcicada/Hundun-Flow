// SPDX-License-Identifier: Apache-2.0
#include "io_block_plan_detail.hpp"
#include "app_case_detail.hpp"
#include "app_identity_detail.hpp"
#include "io_case_json_detail.hpp"
#include "io_pressure_tolerances_detail.hpp"
#include "supersonic_case_detail.hpp"

#include <algorithm>
#include <climits>
#include <fstream>
#include <memory>
#include <set>
#include <utility>

namespace hundun::detail {

bool BlockPrimitives::bind(yyjson_val* field,const std::vector<std::string>& names) {
  auto* list=yyjson_obj_get(field,"species");
  auto* verify=yyjson_obj_get(field,"check_conserved");
  if(!yyjson_is_arr(list) || !yyjson_arr_size(list) || yyjson_arr_size(list)>names.size() ||
     !yyjson_is_bool(verify)) return false;
  check_conserved=yyjson_is_true(verify);
  std::size_t i{},n{};
  yyjson_val* item{};
  std::set<std::string> seen;
  yyjson_arr_foreach(list,i,n,item) {
    if(!yyjson_is_str(item)) return false;
    std::string name(yyjson_get_str(item),yyjson_get_len(item));
    if(std::find(names.begin(),names.end(),name)==names.end() || !seen.insert(name).second)
      return false;
    species.push_back(std::move(name));
  }
  return true;
}

namespace {
using namespace case_input;
using Value=yyjson_val*;

bool sha(std::string_view v) {
  return v.size()==64 && std::all_of(v.begin(),v.end(),[](char c) {
    return (c>='0' && c<='9') || (c>='a' && c<='f');
  });
}

bool files(Value obj,const std::filesystem::path& dir,BlockFiles& f) {
  const bool mask=yyjson_obj_get(obj,"stl_z_mm");
  if(mask) {
    if(!object_has_exact_keys(obj,{"decomp","config","vertices","stl_z_mm","stl"})) return false;
    const auto surface=string_value(obj,"stl_z_mm");
    f.stl=string_value(obj,"stl").value_or("");
    if(!surface || surface->empty() || surface->find('\0')!=std::string_view::npos || !sha(f.stl))
      return false;
    f.surface=dir/std::filesystem::path(*surface);
  } else if(yyjson_obj_get(obj,"cell_masks")) {
    if(yyjson_obj_get(obj,"internal_faces")) {
      if(!object_has_exact_keys(obj,{"decomp","config","vertices","cell_masks","fluid","internal_faces","markers"}))
        return false;
      const auto path=string_value(obj,"internal_faces");
      if(!path || path->empty() || path->find('\0')!=std::string_view::npos) return false;
      f.internal=dir/std::filesystem::path(*path);
    } else if(!object_has_exact_keys(obj,{"decomp","config","vertices","cell_masks","fluid"})) return false;
    const auto masks=string_value(obj,"cell_masks");
    if(!masks || masks->empty() || masks->find('\0')!=std::string_view::npos) return false;
    f.masks=dir/std::filesystem::path(*masks);
  } else if(!object_has_exact_keys(obj,{"decomp","config","vertices","all_fluid"}) ||
            !yyjson_is_true(yyjson_obj_get(obj,"all_fluid"))) return false;
  const auto path=string_value(obj,"decomp");
  f.config=string_value(obj,"config").value_or("");
  if(!path || path->empty() || path->find('\0')!=std::string_view::npos || !sha(f.config)) return false;
  f.decomp=dir/std::filesystem::path(*path);
  auto digests=[](Value v,std::vector<std::string>& entries) {
    if(!yyjson_is_arr(v) || !yyjson_arr_size(v) || yyjson_arr_size(v)>1000) return false;
    std::size_t i{},n{};
    Value d{};
    yyjson_arr_foreach(v,i,n,d) {
      if(!yyjson_is_str(d) || yyjson_get_len(d)!=64 || !sha(yyjson_get_str(d))) return false;
      entries.emplace_back(yyjson_get_str(d));
    }
    return true;
  };
  return digests(yyjson_obj_get(obj,"vertices"),f.vertices) &&
         (f.masks.empty() || (digests(yyjson_obj_get(obj,"fluid"),f.fluid) &&
                              f.fluid.size()==f.vertices.size())) &&
         (f.internal.empty() || (digests(yyjson_obj_get(obj,"markers"),f.markers) &&
                                 f.markers.size()==f.vertices.size()));
}

bool port(Value item,const GasCase& c,metric::Zone& z) {
  GasRegion scratch;
  auto& p=z.port;
  if(!read_gas_state(yyjson_obj_get(item,"state"),c,scratch,&p.reference,&z.fractions))
    return false;
  const auto type=string_value(item,"type");
  if(type=="mass_flux_inlet") {
    if(!object_has_exact_keys(item,{"name","markers","type","state","layers","direction",
                                   "mass_flow_rate_kg_per_s"}) ||
       !finite_real(yyjson_obj_get(item,"mass_flow_rate_kg_per_s"),z.kg_s) ||
       !(z.kg_s>0.) || metric::dot(p.reference.velocity,p.reference.velocity)!=0.) return false;
    p.kind=GasPortKind::mass_flux_inlet;
    z.normal=string_value(item,"direction")=="normal";
    auto* direction=yyjson_obj_get(item,"direction");
    if(yyjson_is_obj(direction)) {
      if(!parse_swirl(direction,z.rotation.emplace())) return false;
    } else if(!z.normal && (!parse_real3(direction,p.direction) ||
              std::abs(metric::dot(p.direction,p.direction)-1.)>1.e-12)) return false;
  } else {
    if(yyjson_obj_get(item,"response")) {
      if(type!="pressure_outlet" || !outlet_response(string_value(item,"response").value_or(""),z.response) ||
         !object_has_exact_keys(item,{"name","markers","type","state","layers","response"}))
        return false;
    } else if(!object_has_exact_keys(item,{"name","markers","type","state","layers"})) return false;
    if(type=="characteristic" || z.response==OutletResponse::characteristic) {
      // The pressure in the exterior state anchors a wave, not a fixed face.
      p.kind=GasPortKind::characteristic;
    } else if(type=="pressure_outlet") {
      p.kind=GasPortKind::pressure_outlet;
      if(!finite_real(yyjson_obj_get(yyjson_obj_get(item,"state"),"pressure_pa"),p.pressure_pa))
        return false;
    } else return false;
  }
  return true;
}

bool initial(Value obj,const std::filesystem::path& dir,GasCase& c,BlockPlan& plan) {
  c.regions.resize(1);
  auto* v=yyjson_obj_get(obj,"profile");
  auto* field=yyjson_obj_get(obj,"field");
  auto* data=yyjson_obj_get(obj,"cell_data");
  auto* source=yyjson_obj_get(obj,"physical");
  auto* base=(v || field || data || source)?yyjson_obj_get(obj,"background"):obj;
  if(!read_gas_state(base,c,c.regions.front(),nullptr,nullptr)) return false;
  if(source) {
    const auto path=string_value(source,"file"),digest=string_value(source,"sha256");
    if(!object_has_exact_keys(obj,{"background","physical"}) ||
       !object_has_exact_keys(source,{"file","sha256"}) || plan.files.masks.empty() ||
       !path || path->empty() || path->find('\0')!=std::string_view::npos ||
       path->find_first_of("\\:\r\n\t")!=std::string_view::npos || !digest || !sha(*digest))
      return false;
    const std::filesystem::path relative(*path);
    if(relative.has_root_path() || relative.filename().empty()) return false;
    plan.physical=PhysicalInput{dir/relative,std::string(*digest)};
    return true;
  }
  if(data) {
    auto& fields=plan.files.initial;
    auto* sha256=yyjson_obj_get(data,"sha256");
    if(!object_has_exact_keys(obj,{"background","cell_data"}) ||
       !object_has_exact_keys(data,{"species","check_conserved","sha256"}) ||
       plan.files.masks.empty() || !fields.bind(data,c.names) || !yyjson_is_arr(sha256) ||
       yyjson_arr_size(sha256)!=plan.files.vertices.size()) return false;
    std::size_t i{},n{};
    Value d{};
    yyjson_arr_foreach(sha256,i,n,d) {
      if(!yyjson_is_str(d) || yyjson_get_len(d)!=64 || !sha(yyjson_get_str(d))) return false;
      fields.sha256.emplace_back(yyjson_get_str(d));
    }
    return true;
  }
  if(field) {
    if(!object_has_exact_keys(obj,{"background","field"}) ||
       !object_has_exact_keys(field,{"case","checkpoint","inputs","manifest","roundoff"}))
      return false;
    const auto path=string_value(field,"case"),checkpoint=string_value(field,"checkpoint");
    if(!path || path->empty() || path->find('\0')!=std::string_view::npos ||
       !checkpoint || checkpoint->empty() || checkpoint->find('\0')!=std::string_view::npos)
      return false;
    auto& s=plan.seed.emplace();
    s.root=dir/std::filesystem::path(*path);
    s.checkpoint=dir/std::filesystem::path(*checkpoint);
    s.inputs=string_value(field,"inputs").value_or("");
    s.manifest=string_value(field,"manifest").value_or("");
    s.roundoff=string_value(field,"roundoff").value_or("");
    return sha(s.inputs) && sha(s.manifest) && sha(s.roundoff) &&
           s.checkpoint.parent_path().filename()=="Restart";
  }
  if(!v) return true;
  if(!object_has_exact_keys(obj,{"background","profile"}) ||
     !object_has_exact_keys(v,{"center_m","axis","radius_m","width_m","temperature_k",
                              "phi","stoich_ratio","mass_fractions"})) return false;
  auto& p=plan.profile.emplace();
  const auto& thermo=c.gas.thermo();
  if(!parse_real3(yyjson_obj_get(v,"center_m"),p.center) ||
     !parse_real3(yyjson_obj_get(v,"axis"),p.axis) ||
     std::abs(metric::dot(p.axis,p.axis)-1.)>1.e-12 ||
     !finite_real(yyjson_obj_get(v,"radius_m"),p.radius) || p.radius<0. ||
     !finite_real(yyjson_obj_get(v,"width_m"),p.width) || p.width<=0. ||
     !finite_real(yyjson_obj_get(v,"temperature_k"),p.temperature) ||
     p.temperature<thermo.minimum_temperature() || p.temperature>thermo.maximum_temperature() ||
     !finite_real(yyjson_obj_get(v,"phi"),p.phi) || p.phi<0. ||
     !finite_real(yyjson_obj_get(v,"stoich_ratio"),p.stoich_ratio) || p.stoich_ratio<0. ||
     (p.phi==0.)!=(p.stoich_ratio==0.) || !std::isfinite(p.phi+p.stoich_ratio) ||
     !finite_real(yyjson_obj_get(base,"pressure_pa"),p.pressure_pa) ||
     !finite_real(yyjson_obj_get(base,"temperature_k"),p.background_k) ||
     !parse_real3(yyjson_obj_get(base,"velocity_m_s"),p.velocity) ||
     !read_gas_fractions(yyjson_obj_get(base,"mass_fractions"),c,p.base) ||
     !read_gas_fractions(yyjson_obj_get(v,"mass_fractions"),c,p.feed)) return false;
  double total{};
  for(double y:p.feed) total+=y;
  return total<=1.+1.e-12;
}

bool same(const std::filesystem::path& file,const std::string& sha,bool sparse=false) {
  RuntimeSha256Digest digest{};
  return runtime_sha256_file(file,digest,sparse) && sha==digest.data();
}

bool count(Value object,const char* key,std::uint64_t& n) {
  auto* value=yyjson_obj_get(object,key);
  if(!yyjson_is_uint(value)) return false;
  n=yyjson_get_uint(value);
  return true;
}

bool physical_meters(Value list,const GasCase& c,PhysicalManifest& out) {
  if(!yyjson_is_arr(list) ||
     yyjson_arr_size(list)!=(c.drops?c.drops->injectors.size():0)) return false;
  std::size_t i{},n{};
  Value item{};
  yyjson_arr_foreach(list,i,n,item) {
    const auto& nozzle=c.drops->injectors[i];
    PhysicalMeter m;
    if(!object_has_exact_keys(item,{"id","ordinal","residual_kg"}) ||
       !count(item,"id",m.id) || m.id!=nozzle.id || !count(item,"ordinal",m.ordinal) ||
       !finite_real(yyjson_obj_get(item,"residual_kg"),m.residual_kg)) return false;
    // Number metering carries overdelivery. Fixed-mass injection starts fresh.
    if(nozzle.number_distribution) {
      if(m.residual_kg>0. || (!m.ordinal && m.residual_kg!=0.)) return false;
    } else if(m.ordinal || m.residual_kg!=0.) return false;
    out.meters.push_back(m);
  }
  return true;
}

bool physical_parts(Value list,const GasCase& c,PhysicalManifest& out) {
  const auto& files=c.blocks->files;
  if(!yyjson_is_arr(list) || yyjson_arr_size(list)!=files.vertices.size() ||
     files.fluid.size()!=files.vertices.size()) return false;
  const auto dir=c.blocks->physical->file.parent_path();
  bool any_wet=false;
  std::size_t i{},n{};
  Value item{};
  yyjson_arr_foreach(list,i,n,item) {
    PhysicalPart part;
    std::uint64_t rank{};
    const auto gas=string_value(item,"gas_sha256"),drops=string_value(item,"drops_sha256");
    if(!object_has_exact_keys(item,{"rank","wet","vertices","fluid","gas_sha256",
                                    "parcels","drops_sha256"}) ||
       !count(item,"rank",rank) || rank!=i ||
       !count(item,"wet",part.wet) || part.wet>INT_MAX ||
       string_value(item,"vertices")!=files.vertices[i] ||
       string_value(item,"fluid")!=files.fluid[i] ||
       !count(item,"parcels",part.parcels) || (!part.wet && part.parcels) ||
       !gas || !sha(*gas) || !drops) return false;
    any_wet=any_wet || part.wet;
    const auto suffix=std::to_string(1000+i).substr(1);
    part.gas=dir/("fields."+suffix);
    part.gas_sha256=*gas;
    if(c.drops) {
      if(!sha(*drops) || part.parcels>c.drops->maximum_local_parcels) return false;
      part.drops=dir/("drops."+suffix);
      part.drops_sha256=*drops;
    } else if(part.parcels || !drops->empty()) return false;
    out.parts.push_back(std::move(part));
  }
  return any_wet;
}

bool physical_layout(Value root,const GasCase& c,PhysicalManifest& out) {
  std::uint64_t fields{},liquid{};
  if(!object_has_exact_keys(root,{"format","units","encoding","layout","energy","history",
          "gas_step","spray_step","time_s","mechanism_sha256","phase","species","closure",
          "pdf_fields","liquid_fingerprint","config","meters","parts"}) ||
     string_value(root,"format")!="hundun.physical.1" ||
     string_value(root,"units")!="SI" || string_value(root,"encoding")!="f64le" ||
     string_value(root,"layout")!="wet_i_fast" || string_value(root,"energy")!="total_with_formation" ||
     string_value(root,"history")!="rebuild" ||
     !count(root,"gas_step",out.gas_step) || !count(root,"spray_step",out.spray_step) ||
     (!c.drops && out.spray_step) ||
     !finite_real(yyjson_obj_get(root,"time_s"),out.time_s) || out.time_s<0. ||
     string_value(root,"mechanism_sha256")!=c.digest || string_value(root,"phase")!=c.phase ||
     c.names.empty() || string_value(root,"closure")!=c.names.back() ||
     !count(root,"pdf_fields",fields) || fields!=std::uint64_t(c.block_pdf.fields) ||
     c.block_pdf.spread!=0. || !count(root,"liquid_fingerprint",liquid) ||
     liquid!=(c.drops?c.drops->liquid_fingerprint:0) ||
     string_value(root,"config")!=c.blocks->files.config) return false;
  auto* species=yyjson_obj_get(root,"species");
  if(!yyjson_is_arr(species) || yyjson_arr_size(species)!=c.names.size()-1) return false;
  std::size_t i{},n{};
  Value name{};
  yyjson_arr_foreach(species,i,n,name) {
    if(!yyjson_is_str(name) || std::string_view(yyjson_get_str(name),yyjson_get_len(name))!=c.names[i])
      return false;
  }
  return physical_meters(yyjson_obj_get(root,"meters"),c,out) &&
         physical_parts(yyjson_obj_get(root,"parts"),c,out);
}

}  // namespace

bool read_physical(const GasCase& c,PhysicalManifest& out) {
  if(!c.blocks || !c.blocks->physical) return false;
  const auto& source=*c.blocks->physical;
  std::error_code error;
  const auto n=std::filesystem::file_size(source.file,error);
  if(error || !n || n>kMaxJsonBytes) return false;
  std::string text(n,'\0');
  std::ifstream file(source.file,std::ios::binary);
  RuntimeSha256Digest digest{};
  if(!file.read(text.data(),std::streamsize(n)) || file.peek()!=std::char_traits<char>::eof() ||
     !runtime_sha256_bytes({reinterpret_cast<const std::uint8_t*>(text.data()),text.size()},digest) ||
     source.sha256!=digest.data()) return false;
  std::unique_ptr<yyjson_doc,decltype(&yyjson_doc_free)> doc(
      yyjson_read(text.data(),text.size(),0),yyjson_doc_free);
  auto* root=yyjson_doc_get_root(doc.get());
  PhysicalManifest next;
  if(!root || case_input::has_duplicate_keys(root,0) || !physical_layout(root,c,next)) return false;
  out=std::move(next);
  return true;
}

bool read_block_plan(Value root,const std::filesystem::path& dir,GasCase& c) {
  if(!only_keys(root,{"solver","units","scheme","cfl","mechanism","closure","reconstruction","time_integrator","pressure_flux",
                       "pressure_coupling","imex_table","pressure_tolerances","local_opening_step","wall_trace","resolve_frequency_hz",
                       "transport","turbulence",
                       "chemistry","blocks","initial","boundaries","spray","pdf","sampling"}) ||
     !yyjson_obj_get(root,"chemistry") || c.phase.empty() ||
     !(c.control.scheme==GasScheme::pressure_correction ||
       (c.control.all_speed && c.control.scheme==GasScheme::hllc))) return false;
  auto plan=std::make_shared<BlockPlan>();
  if(auto* chemistry=yyjson_obj_get(root,"chemistry"); yyjson_obj_get(chemistry,"distribution")) {
    if(string_value(chemistry,"distribution")!="striped" || !c.grid.reaction) return false;
    plan->striped=true;
  }
  if(yyjson_obj_get(root,"time_integrator")) {
    if(c.control.scheme!=GasScheme::pressure_correction ||
       !pressure_time(string_value(root,"time_integrator").value_or(""),plan->time)) return false;
  }
  if(auto* options=yyjson_obj_get(root,"pressure_tolerances")) {
    if(plan->time!=PressureTime::imex || c.control.scheme!=GasScheme::pressure_correction ||
       !pressure_io::native_keys(options) || !pressure_io::read(options,plan->tolerances)) return false;
  }
  if(yyjson_obj_get(root,"pressure_flux")) {
    if(plan->time!=PressureTime::gkc || string_value(root,"pressure_flux")!="hybrid") return false;
    plan->hybrid=true;
  }
  if(auto* value=yyjson_obj_get(root,"local_opening_step")) {
    const bool passive=string_value(root,"local_opening_step")=="passive";
    if(c.control.scheme!=GasScheme::pressure_correction || plan->time!=PressureTime::imex ||
       plan->hybrid || !(yyjson_is_bool(value) || passive) ||
       (passive && yyjson_obj_get(root,"spray"))) return false;
    plan->local_opening_step=passive || yyjson_get_bool(value);
    plan->passive_opening_step=passive;
  }
  if(yyjson_obj_get(root,"wall_trace")) {
    if(c.control.scheme!=GasScheme::pressure_correction || plan->time!=PressureTime::imex ||
       plan->hybrid || string_value(root,"wall_trace")!="acoustic") return false;
    plan->acoustic_wall=true;
  }
  if(yyjson_obj_get(root,"pressure_coupling")) {
    const auto coupling=string_value(root,"pressure_coupling");
    const bool receiver=coupling=="receiver";
    if((coupling!="nested" && !receiver) || !staged(plan->time) ||
       plan->hybrid || (plan->time!=PressureTime::imex && !(c.control.resolve_frequency_hz>0.)) ||
       !c.grid.transport || (!receiver && yyjson_obj_get(root,"spray"))) return false;
    if(receiver && (plan->time!=PressureTime::imex || plan->tolerances.defaults())) return false;
    plan->nested=true;
    plan->receiver=receiver;
  }
  if(yyjson_obj_get(root,"reconstruction")) {
    const auto choice=string_value(root,"reconstruction");
    if(choice!="linear" && choice!="constant") return false;
    plan->linear=choice=="linear";
  }
  if(!files(yyjson_obj_get(root,"blocks"),dir,plan->files)) return false;
  if(!initial(yyjson_obj_get(root,"initial"),dir,c,*plan)) return false;
  if(plan->physical && yyjson_obj_get(yyjson_obj_get(root,"pdf"),"pair_spread")) return false;
  const auto obj=yyjson_obj_get(root,"boundaries");
  auto* list=yyjson_obj_get(obj,"zones");
  const auto& thermo=c.gas.thermo();
  std::set<int> seen;
  std::set<std::string> names;
  if(!yyjson_is_arr(list) || !plan->walls.read(obj,thermo.minimum_temperature(),
                                               thermo.maximum_temperature(),seen,names) ||
     (plan->walls.viscous() && !c.grid.transport)) return false;
  plan->zones.resize(yyjson_arr_size(list));
  std::size_t i{},n{};
  Value item{};
  yyjson_arr_foreach(list,i,n,item) {
    auto& z=plan->zones[i];
    z.name=string_value(item,"name").value_or("");
    auto* layers=yyjson_obj_get(item,"layers");
    auto* ids=yyjson_obj_get(item,"markers");
    if(z.name.empty() || z.name=="walls" || !names.insert(z.name).second || !yyjson_is_arr(ids) ||
       !yyjson_arr_size(ids) || !yyjson_is_uint(layers) || yyjson_get_uint(layers)<1 ||
       yyjson_get_uint(layers)>2 || !port(item,c,z)) return false;
    if(z.response==OutletResponse::transonic &&
       c.control.scheme==GasScheme::pressure_correction && !plan->hybrid) return false;
    z.layers=int(yyjson_get_uint(layers));
    std::size_t j{},m{};
    Value id{};
    yyjson_arr_foreach(ids,j,m,id) {
      if(!yyjson_is_int(id) || (yyjson_is_uint(id) && yyjson_get_uint(id)>INT_MAX) ||
         yyjson_get_sint(id)<INT_MIN || yyjson_get_sint(id)==-100 ||
         !seen.insert(int(yyjson_get_sint(id))).second) return false;
      z.markers.push_back(int(yyjson_get_sint(id)));
    }
  }
  if(plan->passive_opening_step) {
    bool supply=false,far=false;
    for(const auto& z:plan->zones) {
      if(z.port.kind==GasPortKind::mass_flux_inlet && z.response==OutletResponse::native) supply=true;
      else if(z.port.kind==GasPortKind::characteristic && z.response==OutletResponse::characteristic)
        far=true;
      else return false;
    }
    if(!supply || !far) return false;
  }
  if(yyjson_obj_get(root,"imex_table")) {
    if(string_value(root,"imex_table")!="segmented" || plan->time!=PressureTime::imex ||
       !plan->linear || !plan->receiver || !plan->nested || plan->hybrid ||
       !plan->passive_opening_step || !plan->acoustic_wall || !yyjson_obj_get(root,"pdf") ||
       !c.grid.reaction || !c.grid.transport || c.grid.transport->mixture_diffusion() ||
       c.grid.source || c.thermal_moment || c.reaction.pasr()) return false;
    plan->segmented=true;
  }
  c.blocks=std::move(plan);
  return true;
}

bool BlockPlan::matches(MPI_Comm comm,bool physical_initial) const {
  int rank{},ranks{};
  MPI_Comm_size(comm,&ranks);
  MPI_Comm_rank(comm,&rank);
  if(int(files.vertices.size())!=ranks) return false;
  int ok=(!physical || physical_initial) && same(files.grid(rank),files.vertices[rank]) &&
         (files.masks.empty() || same(block_mask(files.masks,rank),files.fluid[rank])) &&
         (files.internal.empty() || same(block_faces(files.internal,rank),files.markers[rank],true)) && (rank ||
         (same(files.decomp/"config",files.config) &&
          (files.surface.empty() || same(files.surface,files.stl))));
  MPI_Allreduce(MPI_IN_PLACE,&ok,1,MPI_INT,MPI_MIN,comm);
  return ok!=0;
}

}  // namespace hundun::detail
