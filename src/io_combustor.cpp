// SPDX-License-Identifier: Apache-2.0
#include "io_combustor_detail.hpp"
#include "bc_swirl_detail.hpp"
#include "bc_inlet_rows_detail.hpp"
#include "mesh_plane_detail.hpp"
#include "app_case_detail.hpp"
#include "app_identity_detail.hpp"
#include "chem_material_detail.hpp"
#include "data_feed_detail.hpp"
#include "io_case_json_detail.hpp"
#include "io_pressure_tolerances_detail.hpp"
#include "io_case_files_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <memory>
#include <limits>
#include <stdexcept>

namespace hundun::detail::combustor {
namespace {
using namespace case_input;
using Value=yyjson_val*;

void require(bool ok,const std::string& reason) {
  if(!ok) throw std::invalid_argument(reason);
}

std::string read_file(const Path& path,std::uint64_t limit) {
  std::ifstream in(path,std::ios::binary|std::ios::ate);
  const auto size=in.tellg();
  require(size>0 && std::uint64_t(size)<=limit,"missing, empty or oversized file "+path.string());
  std::string bytes(std::size_t(size),'\0');
  if(!in.seekg(0).read(bytes.data(),size)) throw std::runtime_error("cannot read "+path.string());
  return bytes;
}

bool clean(std::string_view name) {
  return !name.empty() && std::none_of(name.begin(),name.end(),
      [](unsigned char c){return c<32;});
}

std::string label(Value obj,const char* key) {
  const auto field=string_value(obj,key);
  require(field && clean(*field),std::string("expected nonempty ")+key);
  return std::string(*field);
}

std::string name(Value v) {
  require(yyjson_is_str(v),"expected text");
  std::string item(yyjson_get_str(v),yyjson_get_len(v));
  require(clean(item),"invalid name");
  return item;
}

double positive(Value obj,const char* key) {
  double v{};
  require(finite_real(yyjson_obj_get(obj,key),v) && v>0.,
          std::string("expected positive ")+key);
  return v;
}

std::uint64_t count(Value obj,const char* key) {
  auto* v=yyjson_obj_get(obj,key);
  require(yyjson_is_uint(v) && yyjson_get_uint(v)<=INT64_MAX,
          std::string("invalid count ")+key);
  return yyjson_get_uint(v);
}

std::string copy_input(const Path& source,const Path& target,std::uint64_t limit) {
  const auto data=read_file(source,limit);
  RuntimeSha256Digest id{};
  if(!runtime_sha256_bytes({reinterpret_cast<const std::uint8_t*>(data.data()),data.size()},id))
    throw std::runtime_error("cannot fingerprint "+source.string());
  std::ofstream out(target,std::ios::binary);
  out.exceptions(std::ios::badbit|std::ios::failbit);
  out<<data;
  out.close();
  return id.data();
}

void material(Value obj,const Path& root,const Path& staging,Setup& s,GasMechanism& gas) {
  require(object_has_exact_keys(obj,{"file","phase","closure"}),"invalid mechanism");
  s.phase=label(obj,"phase");
  s.closure=label(obj,"closure");
  const auto path=staging/"mechanism.yaml";
  s.digest=copy_input(root/label(obj,"file"),path,kMaxThermophysicalFileBytes);
  require(bool(gas.open(path,s.phase,s.digest,s.closure,s.thermo)),
          "cannot bind ideal-gas mechanism, NASA7, closure or transport");
  s.names=gas.names();
  s.weights=gas.weights();
  s.element_names=gas.element_names();
  s.elements=gas.elements();
  s.reference_h=gas.reference_h();
  s.reference_temperature=gas.reference_temperature();
  for(const auto& e:s.element_names) require(clean(e),"invalid element name");
  for(const auto& species:s.names) require(clean(species),"invalid species name");
}

// Preflight uses physical input only, never an inferred pressure correction.
// An outlet's external state describes backflow, not the gas initially leaving.
void startup(Setup& s,GasMechanism& gas) {
  auto sample=[&](const State& state) {
    const auto& y=s.streams.at(state.stream).mass;
    portable::GasSample q;
    require(bool(gas.sample(state.pressure,state.temperature,{y.data(),y.size()-1},q)),
            "unavailable gas state for "+state.stream);
    return q;
  };
  auto& first=s.startup;
  const auto q=sample(s.initial);
  first.density=q.density_kg_per_m3;
  first.cp=q.cp_j_per_kg_k;
  first.enthalpy=q.enthalpy_j_per_kg;
  if(s.blocks) {
    for(const auto& z:s.blocks->zones) sample(z.state);
    if(s.spray) {
      for(const auto& j:s.spray->plan.injectors) first.liquid_kg_s+=j.mass_flow_rate_kg_per_s;
      require(std::isfinite(first.liquid_kg_s),"invalid liquid mass flow");
    }
    return; // Parallel ownership determines the actual volumes and areas.
  }
  long double mass=0., covered=0.;
  for(auto& r:s.regions) {
    const auto local=sample(r.state);
    r.density=local.density_kg_per_m3;
    r.enthalpy=local.enthalpy_j_per_kg;
    mass+=r.density*r.volume_m3;
    covered+=r.volume_m3;
  }
  first.mass_kg=double(mass+first.density*std::max(0.L,first.volume_m3-covered));
  require(first.mass_kg>0. && std::isfinite(first.mass_kg),"invalid initial gas inventory");
  for(unsigned f=0;f<6;++f) {
    auto& face=s.faces[f];
    auto outward=[f](Real3 v) {
      return (f%2?1.:-1.)*(f<2?v.x:f<4?v.y:v.z);
    };
    if(face.kind==Port::pressure_outlet) {
      first.open=true;
      long double flow=0., occupied=0.;
      for(const auto& r:s.regions) {
        flow+=r.density*outward(r.state.velocity)*r.opening_m2[f];
        occupied+=r.opening_m2[f];
      }
      face.reference_kg_s=double(flow+first.density*outward(s.initial.velocity)*
                                       std::max(0.L,face.open_area_m2-occupied));
      first.outward_kg_s+=face.reference_kg_s;
    } else if(face.kind==Port::inlet || face.perforated) {
      first.open=true;
      auto inflow=[&](const State& state,double area) {
        if(state.supply) return state.supply->rate_kg_s;
        return -sample(state).density_kg_per_m3*outward(state.velocity)*area;
      };
      long double windows=0., flow=0.;
      for(auto& p:s.patches) if(!p.immersed && p.face==f) {
        p.reference_kg_s=inflow(p.state,p.open_area_m2);
        flow+=p.reference_kg_s;
        windows+=p.open_area_m2;
      }
      if(face.perforated) {
        face.reference_kg_s=double(flow);
        face.inlet_area_m2=double(windows);
        first.metered_kg_s+=face.reference_kg_s;
      } else if(face.state.supply) {
        // The mass-inlet windows already include the uncovered base region.
        first.metered_kg_s+=face.state.supply->rate_kg_s;
        face.reference_kg_s=face.state.supply->rate_kg_s;
      } else {
        const auto open=std::max(0.,face.open_area_m2-double(windows));
        face.reference_kg_s=double(flow)+(face.background_active?inflow(face.state,open):0.);
        first.velocity_kg_s+=face.reference_kg_s;
      }
    }
    require(std::isfinite(face.reference_kg_s),"invalid port reference flow");
  }
  for(const auto& patch:s.patches) if(patch.immersed) {
    first.open=true;
    first.metered_kg_s+=patch.reference_kg_s;
  }
  if(s.spray)
    for(const auto& j:s.spray->plan.injectors) first.liquid_kg_s+=j.mass_flow_rate_kg_per_s;
  require(std::isfinite(first.metered_kg_s+first.velocity_kg_s-first.outward_kg_s) &&
          std::isfinite(first.liquid_kg_s),"invalid startup rates");
}

void grid(Value mesh,const Path& root,const Path& staging,Setup& s,CartesianMeshSpec& planes) {
  if(object_has_exact_keys(mesh,{"axes_file"})) {
    const auto file=staging/"axes.dat";
    s.axes_digest=copy_input(root/label(mesh,"axes_file"),file,kMaxJsonBytes);
    auto& nodes=planes.runtime_faces;
    planes.kind=GeometryKind::runtime_axes_v1;
    const MeshLimits limits{UINT64_C(1)<<32,UINT64_C(16)<<30};
    require(bool(read_runtime_axes(read_file(file,kMaxJsonBytes),limits,nodes)),
            "invalid RUNTIME_AXES grid");
    // Coordinates are narrowed once by the native mesh reader. Both
    // solvers derive their extents from exactly those face locations.
    auto axis=[&](unsigned i,auto& count,double& origin,double& length,
                  double& smallest,double& largest) {
      const auto& a=nodes[i];
      require(a.size()>2,"expected a three-dimensional Cartesian mesh");
      count=static_cast<std::int32_t>(a.size()-1);
      origin=a.front();
      length=a.back()-origin;
      double last=smallest=largest=a[1]-origin;
      for(std::size_t j=2;j<a.size();++j) {
        const double dx=a[j]-a[j-1];
        smallest=std::min(smallest,dx);
        largest=std::max(largest,dx);
        s.max_growth=std::max({s.max_growth,last/dx,dx/last});
        last=dx;
      }
    };
    axis(0,s.cells.x,s.origin.x,s.length.x,s.min_spacing.x,s.max_spacing.x);
    axis(1,s.cells.y,s.origin.y,s.length.y,s.min_spacing.y,s.max_spacing.y);
    axis(2,s.cells.z,s.origin.z,s.length.z,s.min_spacing.z,s.max_spacing.z);
    return;
  }
  auto* origin=yyjson_obj_get(mesh,"origin_m");
  bool explicit_cells{};
  require((origin ? object_has_exact_keys(mesh,{"length_m","cells","origin_m"}) :
                    object_has_exact_keys(mesh,{"length_m","cells"})) &&
          parse_positive_real3(yyjson_obj_get(mesh,"length_m"),s.length) &&
          parse_optional_cells(yyjson_obj_get(mesh,"cells"),explicit_cells,s.cells) &&
          explicit_cells && std::min({s.cells.x,s.cells.y,s.cells.z})>1 &&
          (!origin || parse_real3(origin,s.origin)),"expected a three-dimensional Cartesian mesh");
  const auto& o=s.origin;
  const auto& l=s.length;
  s.min_spacing={((o.x+l.x)-o.x)/s.cells.x,((o.y+l.y)-o.y)/s.cells.y,
                 ((o.z+l.z)-o.z)/s.cells.z};
}

void mixtures(Value obj,Setup& s) {
  require(yyjson_is_obj(obj) && yyjson_obj_size(obj)>0,"expected named streams");
  std::size_t i{},n{};
  Value key{},v{};
  yyjson_obj_foreach(obj,i,n,key,v) {
    const auto id=name(key);
    if(object_has_exact_keys(v,{"fuel_stream","oxidizer_stream","equivalence_ratio"})) {
      s.premixes.emplace(id,Premix{label(v,"fuel_stream"),label(v,"oxidizer_stream"),
                                   positive(v,"equivalence_ratio")});
      continue;
    }
    auto* active=yyjson_obj_get(v,"combustibles");
    auto* amounts=yyjson_obj_get(v,"composition");
    require(yyjson_is_obj(amounts) && (active ?
            object_has_exact_keys(v,{"basis","composition","combustibles"}) :
            object_has_exact_keys(v,{"basis","composition"})),"invalid stream "+id);
    FuelStream recipe;
    recipe.basis=label(v,"basis");
    std::size_t j{},m{};
    Value species{},amount{};
    yyjson_obj_foreach(amounts,j,m,species,amount) {
      double a{};
      require(finite_real(amount,a),"invalid amount in "+id);
      recipe.composition.emplace_back(name(species),a);
    }
    std::sort(recipe.composition.begin(),recipe.composition.end());
    auto& stream=s.streams[id];
    if(active) {
      require(yyjson_is_arr(active),"invalid combustible list in "+id);
      yyjson_arr_foreach(active,j,m,species) recipe.combustibles.push_back(name(species));
      require(feed_mass(recipe,s.names,s.weights,stream.mass),"invalid fuel recipe "+id);
      stream.combustibles=std::move(recipe.combustibles);
    } else {
      require(mixture_mass(recipe.basis,recipe.composition,s.names,s.weights,stream.mass),
              "invalid composition or species in "+id);
    }
  }
}

void read_run(Value root,Setup& s) {
  auto* run=yyjson_obj_get(root,"run");
  require(only_keys(run,{"output","steps","end_time_s","max_dt","restart_interval","output_interval",
                         "diagnostics_interval"}),
          "invalid run settings");
  if(yyjson_obj_get(run,"steps")) {
    s.steps=count(run,"steps");
    require(s.steps>0,"zero steps");
  }
  if(yyjson_obj_get(run,"end_time_s")) s.end_time=positive(run,"end_time_s");
  require(s.steps || s.end_time>0.,"run needs steps or end_time_s");
  s.max_dt=positive(run,"max_dt");
  s.restart_interval=count(run,"restart_interval");
  s.output_interval=count(run,"output_interval");
  if(yyjson_obj_get(run,"diagnostics_interval")) s.diagnostics_interval=count(run,"diagnostics_interval");
  const auto output=yyjson_obj_get(run,"output");
  if(yyjson_is_obj(output)) {
    require(object_has_exact_keys(output,{"pressure","density"}),
            "run.output requires a directory or paths for pressure and density");
    const auto pressure=label(output,"pressure"),density=label(output,"density");
    s.output=s.pressure_based?pressure:density;
  } else s.output=label(run,"output");
}

void gas_models(Value root,Setup& s) {
  auto& m=s.gas;
  m.reactor=s.enthalpy_state() ? GasModels::Reactor::finite_rate_mean :
                              GasModels::Reactor::constant_volume;
  if(auto* c=yyjson_obj_get(root,"chemistry")) {
    require(only_keys(c,{"model","distribution","integrator","c_z","max_mixing_step_s","temperature_min_k",
                         "temperature_max_k","relative_tolerance","absolute_tolerance","maximum_internal_steps"}) &&
            yyjson_obj_size(c)>0,"invalid chemistry controls");
    if(yyjson_obj_get(c,"model")) {
      const auto model=label(c,"model");
      if(model=="pasr_algebraic_v1") {
        require(s.blocks.has_value() || yyjson_obj_get(root,"amr"),
                "constant-volume PaSR needs partitioned blocks or a hierarchy");
        require(!yyjson_obj_get(root,"pdf"),"select either PaSR or transported PDF");
        m.mixing_c_z=positive(c,"c_z");
      } else require(model=="finite_rate" || model=="none","unsupported chemistry model");
      if(model=="none") m.reactor=GasModels::Reactor::none;
    }
    s.min_explicit=yyjson_obj_get(c,"temperature_min_k")!=nullptr;
    s.max_explicit=yyjson_obj_get(c,"temperature_max_k")!=nullptr;
    if(s.min_explicit) s.reaction_range.minimum_k=positive(c,"temperature_min_k");
    if(s.max_explicit) s.reaction_range.maximum_k=positive(c,"temperature_max_k");
    require(s.reaction_range.valid(),"expected 0 < temperature_min_k < temperature_max_k");
    require(m.reacting() || !(s.min_explicit || s.max_explicit),
            "reaction temperatures require active gas chemistry");
    if(yyjson_obj_get(c,"distribution")) {
      require(s.blocks && m.reacting() && label(c,"distribution")=="striped",
              "striped chemistry requires a reacting block case");
      m.striped=true;
    }
    require(m.mixing_c_z || !yyjson_obj_get(c,"c_z"),"c_z requires pasr_algebraic_v1");
    if(yyjson_obj_get(c,"max_mixing_step_s")) {
      require(m.mixing_c_z.has_value(),"max_mixing_step_s requires pasr_algebraic_v1");
      m.max_mixing_step_s=positive(c,"max_mixing_step_s");
    }
    auto& ctl=m.integration;
    if(yyjson_obj_get(c,"relative_tolerance")) ctl.relative=positive(c,"relative_tolerance");
    if(yyjson_obj_get(c,"absolute_tolerance")) ctl.absolute=positive(c,"absolute_tolerance");
    if(yyjson_obj_get(c,"maximum_internal_steps")) {
      const auto maximum=count(c,"maximum_internal_steps");
      require(maximum<=std::uint64_t(std::numeric_limits<int>::max()),"invalid chemistry step limit");
      ctl.steps=int(maximum);
    }
    require(ctl.valid(),"invalid chemistry tolerances or step limit");
    if(yyjson_obj_get(c,"integrator")) {
      m.progress=progress_limit(label(c,"integrator"));
      require(m.progress!=0,"expected jl4_progress, jl4_substeps or kerosene_short");
      require(s.blocks && m.reactor==GasModels::Reactor::constant_volume &&
              !m.mixing_c_z && ctl.defaults(),
              "trial integrators require fixed blocks, finite rate chemistry and default integration controls");
    }
  }
  // Block pressure settings are parsed with the mesh. Only the old
  // Cartesian deck carries a separate transport model under pressure.
  auto* p=s.blocks?nullptr:yyjson_obj_get(root,"pressure");
  require(!p || !yyjson_obj_get(p,"local_opening_step"),
          "pressure.local_opening_step requires fixed IMEX pressure blocks");
  require(!p || !yyjson_obj_get(p,"wall_trace"),
          "pressure.wall_trace requires fixed IMEX pressure blocks");
  require(!p || !yyjson_obj_get(p,"imex_table"),
          "pressure.imex_table requires fixed IMEX pressure blocks");
  require(!p || !pressure_io::specified(p),
          "pressure tolerances require the pressure solver on fixed blocks with time_integrator=imex");
  if(!s.blocks && yyjson_obj_get(root,"amr") && p && yyjson_obj_get(p,"time_integrator")) {
    require(only_keys(p,{"time_integrator","resolve_frequency_hz","flux","coupling"}) &&
            string_value(p,"time_integrator")=="gkc","AMR pressure integration requires gkc");
    if(yyjson_obj_get(p,"flux")) {
      require(string_value(p,"flux")=="hybrid","unrecognized AMR pressure flux");
      s.layer_hybrid=s.layer_pressure;
    }
    if(yyjson_obj_get(p,"resolve_frequency_hz")) {
      const auto frequency=positive(p,"resolve_frequency_hz");
      if(s.layer_pressure) s.layer_frequency_hz=frequency;
    }
    if(yyjson_obj_get(p,"coupling")) {
      require(string_value(p,"coupling")=="nested" && s.layer_pressure &&
              s.layer_frequency_hz>0. && !s.layer_hybrid && s.pdf.empty() && !yyjson_obj_get(root,"spray"),
              "nested coupling needs pure AMR pressure, resolve_frequency_hz and gas only without PDF");
      s.layer_nested=true;
    }
    p=nullptr; // Shared transport applies to either solver on this mesh.
  }
  auto* shared=yyjson_obj_get(root,"transport");
  if(s.layer_pressure) require(shared,"AMR pressure requires the common transport model");
  if(s.blocks) require(shared,"choose inviscid or mixture transport on a block grid");
  if(s.blocks && label(shared,"model")=="inviscid") {
    require(object_has_exact_keys(shared,{"model"}),"inviscid gas has no species diffusion");
    require(!s.blocks->walls.viscous(),"no_slip wall requires molecular transport");
    require(!m.mixing_c_z,"PaSR needs molecular diffusion");
    m.transport="inviscid";
  } else if(shared) {
    require(!p,"use either transport or the legacy pressure block");
    const auto law=label(shared,"species_diffusion");
    require(label(shared,"model")==m.transport &&
            ((law=="mixture_averaged" && object_has_exact_keys(shared,
                {"model","species_diffusion","turbulent_schmidt"})) ||
             (law=="constant_schmidt" && object_has_exact_keys(shared,
                {"model","species_diffusion","molecular_schmidt","turbulent_schmidt"}))),
            "use mixture_averaged without molecular_schmidt or constant_schmidt with it");
    if(law=="constant_schmidt") {
      m.diffusion=GasModels::Diffusion::constant_schmidt;
      m.molecular_schmidt=positive(shared,"molecular_schmidt");
      require(std::isfinite(1./m.molecular_schmidt),"invalid Schmidt number");
    }
    m.turbulence.turbulent_schmidt=positive(shared,"turbulent_schmidt");
    require(std::isfinite(1./m.turbulence.turbulent_schmidt),"invalid Schmidt number");
  } else if(s.pressure_based || p) {
    require(object_has_exact_keys(p,{"molecular_schmidt","turbulent_schmidt","transport"}),
            "invalid pressure solver data");
    const auto sc=positive(p,"molecular_schmidt");
    const auto law=label(p,"transport");
    require(law=="wilke_reference" || law=="mixture","unsupported pressure transport");
    // Historic pressure-only inputs supplied Sc_t to either route. Their
    // molecular options have never selected the density solver's transport.
    m.turbulence.turbulent_schmidt=positive(p,"turbulent_schmidt");
    if(s.pressure_based) {
      m.transport=law;
      m.diffusion=GasModels::Diffusion::constant_schmidt;
      m.molecular_schmidt=sc;
    }
  }
  if(auto* obj=yyjson_obj_get(root,"turbulence")) {
    auto& t=m.turbulence;
    require(m.transport!="inviscid","resolved turbulence requires molecular transport");
    require(only_keys(obj,{"model","coefficient","turbulent_schmidt","turbulent_prandtl"}) &&
            parse_turbulence(label(obj,"model"),t.kind) &&
            turbulence_options(obj,t.kind,t.smagorinsky_coefficient,false),
            "unsupported resolved LES model or coefficient");
    if(yyjson_obj_get(obj,"turbulent_prandtl")) {
      t.turbulent_prandtl=positive(obj,"turbulent_prandtl");
      require(t.kind!=TurbulenceKind::none && std::isfinite(1./t.turbulent_prandtl),
              "turbulent Prandtl number requires resolved LES and a finite reciprocal");
    }
    if(yyjson_obj_get(obj,"turbulent_schmidt")) {
      const double sc=positive(obj,"turbulent_schmidt");
      require(t.kind!=TurbulenceKind::none && std::isfinite(1./sc) &&
              ((!p && !shared) || t.turbulent_schmidt==sc),"inconsistent turbulent Schmidt number");
      t.turbulent_schmidt=sc;
    }
    require(std::isfinite(1./t.turbulent_schmidt),"invalid turbulent Schmidt number");
  }
}

// The physical region inherits background pressure and velocity. Only
// thermal state and composition can be changed by this fresh-start option.
std::uint32_t zone_id(Value value) {
  if(!yyjson_obj_get(value,"zone")) return 0;
  const auto zone=count(value,"zone");
  require(zone>0 && zone<=INT32_MAX,"expected a positive zone ID");
  return static_cast<std::uint32_t>(zone);
}

void initial_regions(Value list,const CartesianMeshSpec& mesh,Setup& s) {
  require(yyjson_is_arr(list) && yyjson_arr_size(list)>0 && yyjson_arr_size(list)<=256,
          "expected 1 to 256 initial regions");
  for(std::size_t i=0;i<yyjson_arr_size(list);++i) {
    auto* value=yyjson_arr_get(list,i);
    require(only_keys(value,{"lo_m","hi_m","stream","temperature_k","zone"}),
            "initial region needs lo_m, hi_m, stream and temperature_k");
    Region r;
    r.zone=zone_id(value);
    r.state=s.initial;
    r.state.stream=label(value,"stream");
    r.state.temperature=positive(value,"temperature_k");
    require(s.streams.count(r.state.stream) && r.state.temperature>=s.thermo.minimum_temperature &&
            r.state.temperature<=s.thermo.maximum_temperature,"invalid initial region state");
    const auto corner=[&](const char* key,Int3& box) {
      Real3 point;
      require(parse_real3(yyjson_obj_get(value,key),point) &&
              mesh_plane(mesh,0,point.x,box.x) && mesh_plane(mesh,1,point.y,box.y) &&
              mesh_plane(mesh,2,point.z,box.z),"initial region must follow grid faces");
    };
    corner("lo_m",r.lower);
    corner("hi_m",r.upper);
    const auto l=r.lower,h=r.upper;
    require(l.x<h.x && l.y<h.y && l.z<h.z,"empty initial region");
    for(const auto& prior:s.regions) {
      const auto a=prior.lower,b=prior.upper;
      require(h.x<=a.x || l.x>=b.x || h.y<=a.y || l.y>=b.y || h.z<=a.z || l.z>=b.z,
              "overlapping initial regions");
      require(!r.zone || r.zone!=prior.zone ||
              (r.state.stream==prior.state.stream && r.state.temperature==prior.state.temperature),
              "conflicting states in one initial zone");
    }
    s.regions.push_back(std::move(r));
  }
}

State state(Value obj,const Setup& s,const std::string& id,unsigned side=6,bool internal=false,
            std::optional<Port> marker={}) {
  const bool outlet=marker ? *marker==Port::pressure_outlet :
                          !internal && side<6 && s.faces[side].kind==Port::pressure_outlet;
  const bool inlet=(side<6 || marker) && !outlet;
  State q;
  const bool split=inlet && yyjson_obj_get(obj,"split_from");
  if(split || (inlet && yyjson_obj_get(obj,"mass_flow_rate_kg_per_s"))) {
    auto& source=q.supply.emplace();
    auto& u=source.direction;
    const bool keys=split ?
        (object_has_exact_keys(obj,{"temperature_k","stream","direction","split_from"}) ||
         object_has_exact_keys(obj,{"temperature_k","stream","direction","split_from","share"})) :
        object_has_exact_keys(obj,{"temperature_k","stream","direction","mass_flow_rate_kg_per_s"});
    require(keys,"invalid mass flow inlet at "+id);
    auto* dir=yyjson_obj_get(obj,"direction");
    if(marker && string_value(obj,"direction")=="normal") {
      u={}; // Evaluated separately at each selected face.
    } else if(internal && string_value(obj,"direction")=="normal") {
      u=inlet_normal(side);
    } else if(marker && yyjson_is_obj(dir)) {
      require(parse_swirl(dir,source.rotation.emplace()),"expected a spatial solid_body direction at "+id);
    } else if(yyjson_is_obj(dir)) {
      require(parse_swirl(dir,source.swirl.emplace()),"invalid solid_body direction at "+id);
      u=inlet_normal(side);
    } else {
      require(parse_real3(dir,u),"invalid mass flow inlet at "+id);
      const double norm=std::hypot(u.x,u.y,u.z);
      require(norm>0. && std::isfinite(norm),"invalid flow direction at "+id);
      u={u.x/norm,u.y/norm,u.z/norm};
    }
    if(split) {
      source.split_from=label(obj,"split_from");
      auto it=s.premixes.find(source.split_from);
      require(it!=s.premixes.end() && it->second.split_kg_s>0.,
              "unknown split inlet "+source.split_from);
      const auto& mix=it->second;
      const auto stream=label(obj,"stream");
      const double share=yyjson_obj_get(obj,"share")?positive(obj,"share"):1.;
      require(share<=1. && (stream==mix.fuel || stream==mix.oxidizer),
              "expected a share of a fuel or oxidizer stream in "+source.split_from);
      source.rate_kg_s=share*(stream==mix.fuel?mix.fuel_kg_s():mix.oxidizer_kg_s());
      require(source.rate_kg_s>0.,"unrepresentable split inlet rate");
    } else source.rate_kg_s=positive(obj,"mass_flow_rate_kg_per_s");
    // Only a reference for evaluating (rho,p) at fixed T,Y. The solved
    // face pressure is supplied by the flow, never by the mass inlet.
    q.pressure=s.initial.pressure;
  } else {
    // An ambient reservoir need not carry an incoming normal momentum.
    // Keep the explicit velocity mandatory for initial and inlet states.
    const bool ambient=outlet && object_has_exact_keys(obj,{"pressure_pa","temperature_k","stream"});
    if(!ambient)
      require(object_has_exact_keys(obj,{"pressure_pa","temperature_k","velocity_m_s","stream"}) &&
              parse_real3(yyjson_obj_get(obj,"velocity_m_s"),q.velocity),"invalid state at "+id);
    q.pressure=positive(obj,"pressure_pa");
  }
  q.temperature=positive(obj,"temperature_k");
  q.stream=label(obj,"stream");
  require(s.streams.count(q.stream)!=0,"unknown stream "+q.stream+" at "+id);
  require(q.temperature>=s.thermo.minimum_temperature && q.temperature<=s.thermo.maximum_temperature,
          "temperature outside mechanism interval at "+id);
  return q;
}

State port_state(Value obj,const Setup& s,unsigned i) {
  auto q=state(obj,s,sides[i],i);
  const auto& u=q.supply?q.supply->direction:q.velocity;
  if(s.faces[i].kind==Port::pressure_outlet && u.x==0. && u.y==0. && u.z==0.) return q;
  const double normal=i<2?u.x:(i<4?u.y:u.z);
  require((i%2 ? normal : -normal)<0.,std::string("expected inward velocity at ")+sides[i]);
  return q;
}

void read_patches(Value list,Setup& s,const CartesianMeshSpec& mesh,unsigned side) {
  require(yyjson_is_arr(list) && yyjson_arr_size(list)>0 &&
          yyjson_arr_size(list)<=256-s.patches.size(),"invalid inlet patch list");
  for(std::size_t m=0;m<yyjson_arr_size(list);++m) {
    auto* item=yyjson_arr_get(list,m);
    auto* rows=yyjson_obj_get(item,"rows");
    require(rows ? object_has_exact_keys(item,{"rows","zone","state"}) :
                   only_keys(item,{"lo_m","hi_m","state","zone"}),"invalid inlet patch");
    InletPatch p;
    p.zone=zone_id(item);
    p.face=side;
    p.state=port_state(yyjson_obj_get(item,"state"),s,side);
    if(rows) {
      require(p.zone && parse_inlet_rows(rows,p.rows) &&
              valid_inlet_rows(p.rows,mesh.exact_cells,side),"invalid inlet rows");
      for(const auto& prev:s.patches) if(prev.face==side)
        require(p.zone!=prev.zone && disjoint_inlet_rows(p.rows,prev.rows),
                "expected distinct zones with disjoint rows on one face");
      s.patches.push_back(std::move(p));
      continue;
    }
    auto edges=[&](const char* key,std::array<double,2>& values,int offset) {
      auto* row=yyjson_obj_get(item,key);
      require(yyjson_is_arr(row) && yyjson_arr_size(row)==2,"expected two in-plane coordinates");
      int j=0;
      for(unsigned k=0;k<3;++k) if(k!=side/2) {
        require(finite_real(yyjson_arr_get(row,j),values[j]) &&
                mesh_plane(mesh,k,values[j],p.window[offset+j]),
                std::string("patch edge must be on a grid face at ")+sides[side]);
        ++j;
      }
    };
    edges("lo_m",p.lower,0);
    edges("hi_m",p.upper,2);
    const auto& b=p.window;
    require(b[0]<b[2] && b[1]<b[3],"empty inlet patch");
    for(const auto& prev:s.patches) if(prev.face==side) {
      require(prev.rows.empty(),"use one patch layout per inlet face");
      require(!p.zone || p.zone!=prev.zone || p.state.stream==prev.state.stream,
              "inlet zone has conflicting streams");
      const auto& a=prev.window;
      require(a[0]>=b[2] || b[0]>=a[2] || a[1]>=b[3] || b[1]>=a[3],"overlapping inlet patches");
    }
    s.patches.push_back(std::move(p));
  }
}

void boundaries(Value obj,Setup& s,const CartesianMeshSpec& mesh) {
  require(object_has_exact_keys(obj,{"x-","x+","y-","y+","z-","z+"}),"expected six face roles");
  for(unsigned i=0;i<s.faces.size();++i) {
    auto* row=yyjson_obj_get(obj,sides[i]);
    auto& face=s.faces[i];
    const auto type=label(row,"type");
    if(type=="inlet" || type=="pressure_outlet") {
      const bool inlet=type=="inlet";
      const char* key=inlet?"state":"backflow";
      auto* list=yyjson_obj_get(row,"patches");
      if(yyjson_obj_get(row,"response")) {
        require(!inlet && !s.enthalpy_state() && object_has_exact_keys(row,{"type",key,"response"}) &&
                label(row,"response")=="isentropic","expected a total-energy isentropic pressure outlet");
        face.isentropic=true;
      } else require(list ? inlet && object_has_exact_keys(row,{"type",key,"patches"})
                          : object_has_exact_keys(row,{"type",key}),"expected "+type+" with "+key);
      face.kind=inlet ? Port::inlet : Port::pressure_outlet;
      face.state=port_state(yyjson_obj_get(row,key),s,i);
      if(list) read_patches(list,s,mesh,i);
    } else if(type=="no_slip" && yyjson_obj_get(row,"patches")) {
      require(object_has_exact_keys(row,{"type","patches"}),"expected adiabatic wall with metered patches");
      face.kind=Port::no_slip;
      face.perforated=true;
      face.background_active=false;
      read_patches(yyjson_obj_get(row,"patches"),s,mesh,i);
    } else if(type=="no_slip" && yyjson_obj_get(row,"temperature_k")) {
      require(object_has_exact_keys(row,{"type","temperature_k"}),"unexpected isothermal wall data");
      const double t=positive(row,"temperature_k");
      require(t>=s.thermo.minimum_temperature && t<=s.thermo.maximum_temperature,
              std::string("wall temperature outside mechanism interval at ")+sides[i]);
      face.kind=Port::no_slip;
      face.wall_temperature=t;
    } else {
      require(object_has_exact_keys(row,{"type"}),"unexpected wall or periodic data");
      if(type=="periodic") face.kind=Port::periodic;
      else if(type=="slip") face.kind=Port::slip;
      else if(type=="no_slip") face.kind=Port::no_slip;
      else throw std::invalid_argument("unsupported port "+type);
    }
    if(i%2) require((face.kind==Port::periodic)==(s.faces[i-1].kind==Port::periodic),
                    "periodic faces must be paired");
  }
}

}  // namespace

State internal_state(yyjson_val* obj,const Setup& s,unsigned f) {
  auto q=state(obj,s,"internal inlet",f,true);
  require(q.supply && !q.supply->swirl,
          "internal inlet requires a metered rate and fixed or normal direction");
  const auto& u=q.supply->direction;
  const double v=f<2?u.x:(f<4?u.y:u.z);
  require((f%2?-v:v)>0.,"internal inlet direction points out of the gas");
  return q;
}

State marker_state(yyjson_val* obj,const Setup& setup,const std::string& id,Port role) {
  return state(obj,setup,id,6,false,role);
}

Setup read_setup(const Path& input,const Path& staging,std::string_view solver) {
  std::string text=read_file(input,kMaxJsonBytes);
  std::unique_ptr<yyjson_doc,decltype(&yyjson_doc_free)> doc(
      yyjson_read(text.data(),text.size(),0),yyjson_doc_free);
  auto* root=yyjson_doc_get_root(doc.get());
  require(root && !has_duplicate_keys(root,0) &&
          only_keys(root,{"units","solver","reconstruction","mechanism","chemistry","mesh","streams",
                          "initial","initial_regions","initial_field","initial_profile","initial_physical_file",
                          "boundaries","split_inlets","transport","pressure","density","spray","pdf","sampling","amr","run","obstacles","internal_walls","internal_inlets","turbulence"}) &&
          label(root,"units")=="SI","invalid setup keys or units");
  Setup s;
  // Solver selection belongs to preparation. The resulting native deck
  // and its restart identity retain just the selected numerical method.
  const auto supported=[](std::string_view key) {return key=="pressure" || key=="density";};
  const auto preset=yyjson_obj_get(root,"solver")?label(root,"solver"):std::string{};
  require(preset.empty() || supported(preset),"solver must be pressure or density");
  if(solver.empty()) solver=preset;
  require(supported(solver),"specify solver or --solver pressure|density");
  s.pressure_based=solver=="pressure";
  if(auto* density=yyjson_obj_get(root,"density")) {
    require(object_has_exact_keys(density,{"scheme"}),"density requires a scheme");
    s.density_scheme=label(density,"scheme");
    require(s.density_scheme=="muscl" || s.density_scheme=="teno",
            "density.scheme must be muscl or teno");
  }
  GasMechanism gas;
  material(yyjson_obj_get(root,"mechanism"),input.parent_path(),staging,s,gas);
  mixtures(yyjson_obj_get(root,"streams"),s);
  prepare_mixtures(s,gas.provider()->gas_identity());
  if(auto* split=yyjson_obj_get(root,"split_inlets")) {
    require(yyjson_is_obj(split) && yyjson_obj_size(split),"expected named split inlets");
    std::size_t i{},n{};
    Value key{},value{};
    yyjson_obj_foreach(split,i,n,key,value) {
      auto it=s.premixes.find(name(key));
      require(it!=s.premixes.end() && object_has_exact_keys(value,{"mass_flow_rate_kg_per_s"}),
              "each split inlet must reference a mixture and give its total mass flow");
      it->second.split_kg_s=positive(value,"mass_flow_rate_kg_per_s");
    }
  }
  s.initial=state(yyjson_obj_get(root,"initial"),s,"initial");
  if(auto* sample=yyjson_obj_get(root,"sampling")) {
    std::unique_ptr<char,decltype(&std::free)> json(yyjson_val_write(sample,0,nullptr),std::free);
    require(yyjson_is_obj(sample) && bool(json),"expected a sampling configuration");
    s.sampling=json.get();
  }
  if(auto* pdf=yyjson_obj_get(root,"pdf")) {
    std::unique_ptr<char,decltype(&std::free)> json(yyjson_val_write(pdf,0,nullptr),std::free);
    require(yyjson_is_obj(pdf) && bool(json),"expected a pdf configuration");
    s.pdf=json.get();
  }
  if(yyjson_obj_get(yyjson_obj_get(root,"mesh"),"decomp")) {
    prepare_blocks(root,input.parent_path(),staging,s);
    if(auto* spray=yyjson_obj_get(root,"spray")) {
      require(gas.provider()!=nullptr,"spray requires an active gas phase");
      prepare_spray(spray,staging,s,*gas.provider());
    }
    gas_models(root,s);
    if(auto* p=yyjson_obj_get(root,"pressure"); yyjson_obj_get(p,"imex_table")) {
      const auto& b=*s.blocks;
      require(string_value(p,"imex_table")=="segmented" && s.block_pressure() &&
              b.time==PressureTime::imex && b.linear && b.receiver && b.nested && !b.hybrid &&
              b.passive_opening_step && b.acoustic_wall,
              "pressure.imex_table requires segmented on linear IMEX receiver blocks "
              "with passive openings and acoustic walls");
      require(!s.pdf.empty() && s.gas.reacting() && !s.gas.mixing_c_z && s.gas.fixed_schmidt(),
              "segmented requires reacting gas with PDF and constant Schmidt diffusion");
      s.blocks->segmented=true;
    }
    if(s.gas.progress==kerosene_short)
      require(gas.kerosene_four_step(),"kerosene_short requires the four-step kerosene rate model");
    read_run(root,s);
    prepare_fuels(s);
    startup(s,gas);
    return s;
  }
  require(!yyjson_obj_get(root,"initial_physical_file"),
          "initial_physical_file requires fixed partitioned blocks");
  if(s.pressure_based && yyjson_obj_get(root,"amr")) {
    auto* control=yyjson_obj_get(root,"pressure");
    require(control && string_value(control,"time_integrator")=="gkc",
            "select pressure.time_integrator=gkc for CPU AMReX pressure");
    s.layer_pressure=true;
  }
  require(s.sampling.empty() || !s.enthalpy_state(),"sampling requires a total-energy solver");
  require(s.pdf.empty() || yyjson_obj_get(root,"amr"),"pdf requires a block mesh or an AMR hierarchy");
  require(!yyjson_obj_get(root,"reconstruction"),"reconstruction requires a partitioned block mesh");
  CartesianMeshSpec mesh;
  grid(yyjson_obj_get(root,"mesh"),input.parent_path(),staging,s,mesh);
  if(s.teno()) {
    require(s.axes_digest.empty() && !yyjson_obj_get(root,"amr") && !yyjson_obj_get(root,"spray"),
            "density.scheme teno needs a uniform fixed gas grid");
    for(int n:{s.cells.x,s.cells.y,s.cells.z})
      require(n>=6,"teno needs at least six cells per direction in a 3D combustor");
  }
  mesh.lower=s.origin;
  mesh.upper={s.origin.x+s.length.x,s.origin.y+s.length.y,s.origin.z+s.length.z};
  mesh.exact_cells=s.cells;
  if(auto* regions=yyjson_obj_get(root,"initial_regions"))
    initial_regions(regions,mesh,s);
  boundaries(yyjson_obj_get(root,"boundaries"),s,mesh);
  auto* ports=yyjson_obj_get(root,"internal_inlets");
  require(!ports || (yyjson_obj_get(root,"obstacles") && !yyjson_obj_get(root,"amr") &&
                     !yyjson_obj_get(root,"spray")),
          "internal_inlets requires fixed gas-only obstacles");
  auto* walls=yyjson_obj_get(root,"internal_walls");
  require(!walls || yyjson_obj_get(root,"obstacles"),"internal_walls requires solid cells");
  if(auto* obstacles=yyjson_obj_get(root,"obstacles")) {
    if(yyjson_obj_get(obstacles,"subcells")) {
      require(yyjson_obj_get(root,"amr") && s.axes_digest.empty() && !yyjson_obj_get(root,"spray") &&
              !walls,"subcells require gas only, uniform spacing and adiabatic walls");
      const auto name=string_value(obstacles,"subcells");
      require(name && !name->empty() && name->find('\0')==std::string_view::npos,
              "missing subcell marker file");
      s.hierarchy.subcell_digest=copy_input(input.parent_path()/Path(*name),
                                            staging/"subcells.d",kMaxReferencedFileBytes);
    }
    prepare_obstacles(obstacles,walls,ports,input.parent_path(),staging,mesh,s);
  } else prepare_inlets(mesh,s);
  check_split_rates(s);
  gas_models(root,s);
  read_run(root,s);
  if(auto* spray=yyjson_obj_get(root,"spray")) {
    // The fixed particle path follows individual metered windows.
    require(gas.provider()!=nullptr,"spray requires an active gas phase");
    prepare_spray(spray,staging,s,*gas.provider());
  }
  auto& h=s.hierarchy;
  if(s.spray && !s.spray->fixed) h.block_cells=s.spray->block_cells;
  if(auto* amr=yyjson_obj_get(root,"amr")) {
    require(!s.spray || !s.spray->fixed,"a fixed spray cannot use AMR");
    require(s.axes_digest.empty() && only_keys(amr,{"block_cells","fine","adapt","thermal_moment","profile"}),
            "AMReX requires a uniform grid and supported refinement options");
    if(auto* profile=yyjson_obj_get(amr,"profile")) {
      require(yyjson_is_bool(profile),"amr.profile must be boolean");
      h.profile=yyjson_get_bool(profile);
    }
    if(auto* moment=yyjson_obj_get(amr,"thermal_moment")) {
      require(yyjson_is_bool(moment),"thermal_moment must be boolean");
      h.thermal_moment=yyjson_get_bool(moment);
    }
    require(!s.layer_nested || !h.thermal_moment,"nested pressure needs a single temperature");
    const auto block=count(amr,"block_cells");
    require(block>=4 && block<=INT32_MAX,"invalid AMReX block size");
    if(auto* liquid=yyjson_obj_get(root,"spray"); liquid && yyjson_obj_get(liquid,"block_cells"))
      require(block==std::uint64_t(h.block_cells),"conflicting block_cells");
    require(block%h.subcells.ratio==0 || h.subcells.mixed.empty(),
            "refinement ratio must divide block_cells");
    h.block_cells=int(block);
    // The native reader validates thresholds, step counts and species against
    // the active mechanism before prepare_case commits the staged directory.
    if(auto* adapt=yyjson_obj_get(amr,"adapt")) {
      require(block%2==0 && only_keys(adapt,{"interval","period_s","hold","refine","coarsen","species_scale","protect_walls","max_fuel_variance_loss","reactor_cost"}),
              "invalid amr.adapt settings or odd block size");
      std::unique_ptr<char,decltype(&std::free)> encoded(yyjson_val_write(adapt,0,nullptr),std::free);
      require(bool(encoded),"cannot serialize amr.adapt");
      h.adapt_json=encoded.get();
    }
    if(string_value(amr,"fine")=="regions") {
      require(!h.adapt_json.empty() && s.gas.reacting() && !s.regions.empty(),
              "fine=regions requires adapt, reacting gas and initial_regions");
      h.region_seed=true;
    } else if(auto* boxes=yyjson_obj_get(amr,"fine")) {
      const auto count=yyjson_is_arr(boxes)?yyjson_arr_size(boxes):1U;
      require(count && count<=INT32_MAX,"expected one or more fine boxes");
      auto it=yyjson_arr_iter_with(boxes);
      for(std::size_t i=0;i<count;++i) {
        auto* fine=yyjson_is_arr(boxes)?yyjson_arr_iter_next(&it):boxes;
        auto& box=h.fine.emplace_back();
        require(block%2==0 && only_keys(fine,{"lo_m","hi_m","keep"}),"invalid fine box");
        if(auto* keep=yyjson_obj_get(fine,"keep")) {
          require(!h.adapt_json.empty() && yyjson_is_bool(keep),"fine.keep requires adapt and a boolean");
          box.keep=yyjson_get_bool(keep);
        }
        auto bound=[&](const char* key,Int3& corner) {
          Real3 p;
          require(parse_real3(yyjson_obj_get(fine,key),p) && mesh_plane(mesh,0,p.x,corner.x) &&
                  mesh_plane(mesh,1,p.y,corner.y) && mesh_plane(mesh,2,p.z,corner.z),
                  "fine bounds must be on base grid faces");
        };
        bound("lo_m",box.lower);
        bound("hi_m",box.upper);
        require(box.lower.x<box.upper.x && box.lower.y<box.upper.y && box.lower.z<box.upper.z,"empty fine box");
      }
    }
  }
  prepare_fuels(s);
  startup(s,gas);
  if(auto* v=yyjson_obj_get(root,"initial_profile")) {
    require(!yyjson_obj_get(root,"initial_field"),"choose one initial gas source");
    prepare_profile(v,staging,mesh,s,gas);
  } else if (auto* v=yyjson_obj_get(root,"initial_field"))
    prepare_initial_field(v,input.parent_path(),staging,s);
  return s;
}

}  // namespace hundun::detail::combustor
