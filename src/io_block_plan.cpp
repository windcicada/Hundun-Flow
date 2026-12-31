// SPDX-License-Identifier: Apache-2.0
#include "io_block_plan_detail.hpp"
#include "app_identity_detail.hpp"
#include "io_case_json_detail.hpp"
#include "supersonic_case_detail.hpp"

#include <algorithm>
#include <climits>
#include <set>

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
    if(type=="pressure_outlet") {
      p.kind=GasPortKind::pressure_outlet;
      if(!finite_real(yyjson_obj_get(yyjson_obj_get(item,"state"),"pressure_pa"),p.pressure_pa))
        return false;
    } else if(type=="characteristic") p.kind=GasPortKind::characteristic;
    else return false;
  }
  return true;
}

bool initial(Value obj,const std::filesystem::path& dir,GasCase& c,BlockPlan& plan) {
  c.regions.resize(1);
  auto* v=yyjson_obj_get(obj,"profile");
  auto* field=yyjson_obj_get(obj,"field");
  auto* data=yyjson_obj_get(obj,"cell_data");
  auto* base=(v || field || data)?yyjson_obj_get(obj,"background"):obj;
  if(!read_gas_state(base,c,c.regions.front(),nullptr,nullptr)) return false;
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

}  // namespace

bool read_block_plan(Value root,const std::filesystem::path& dir,GasCase& c) {
  if(!only_keys(root,{"solver","units","scheme","cfl","mechanism","closure","reconstruction","time_integrator","pressure_flux","pressure_coupling","resolve_frequency_hz","transport","turbulence",
                                  "chemistry","blocks","initial","boundaries","spray","pdf","sampling"}) ||
     !yyjson_obj_get(root,"chemistry") || c.phase.empty() ||
     !(c.control.scheme==GasScheme::pressure_correction ||
       (c.control.all_speed && c.control.scheme==GasScheme::hllc))) return false;
  auto plan=std::make_shared<BlockPlan>();
  if(auto* chemistry=yyjson_obj_get(root,"chemistry"); yyjson_obj_get(chemistry,"distribution")) {
    if(string_value(chemistry,"distribution")!="striped" || !c.grid.reaction ||
       yyjson_obj_get(root,"pdf")) return false;
    plan->striped=true;
  }
  if(yyjson_obj_get(root,"time_integrator")) {
    if(c.control.scheme!=GasScheme::pressure_correction ||
       !pressure_time(string_value(root,"time_integrator").value_or(""),plan->time)) return false;
  }
  if(yyjson_obj_get(root,"pressure_flux")) {
    if(plan->time!=PressureTime::gkc || string_value(root,"pressure_flux")!="hybrid") return false;
    plan->hybrid=true;
  }
  if(yyjson_obj_get(root,"pressure_coupling")) {
    if(string_value(root,"pressure_coupling")!="nested" || plan->time!=PressureTime::gkc ||
       plan->hybrid || !(c.control.resolve_frequency_hz>0.) || !c.grid.transport ||
       yyjson_obj_get(root,"pdf") || yyjson_obj_get(root,"spray")) return false;
    plan->nested=true;
  }
  if(yyjson_obj_get(root,"reconstruction")) {
    const auto choice=string_value(root,"reconstruction");
    if(choice!="linear" && choice!="constant") return false;
    plan->linear=choice=="linear";
  }
  if(!files(yyjson_obj_get(root,"blocks"),dir,plan->files)) return false;
  if(!initial(yyjson_obj_get(root,"initial"),dir,c,*plan)) return false;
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
  c.blocks=std::move(plan);
  return true;
}

bool BlockPlan::matches(MPI_Comm comm) const {
  int rank{},ranks{};
  MPI_Comm_size(comm,&ranks);
  MPI_Comm_rank(comm,&rank);
  if(int(files.vertices.size())!=ranks) return false;
  int ok=same(files.grid(rank),files.vertices[rank]) &&
         (files.masks.empty() || same(block_mask(files.masks,rank),files.fluid[rank])) &&
         (files.internal.empty() || same(block_faces(files.internal,rank),files.markers[rank],true)) && (rank ||
         (same(files.decomp/"config",files.config) &&
          (files.surface.empty() || same(files.surface,files.stl))));
  MPI_Allreduce(MPI_IN_PLACE,&ok,1,MPI_INT,MPI_MIN,comm);
  return ok!=0;
}

}  // namespace hundun::detail
