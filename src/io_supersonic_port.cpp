// SPDX-License-Identifier: Apache-2.0
#include "supersonic_case_detail.hpp"
#include "mesh_plane_detail.hpp"
#include "bc_swirl_detail.hpp"
#include "bc_inlet_rows_detail.hpp"
#include "supersonic_sweep_detail.hpp"
#include "io_case_json_detail.hpp"
#include "supersonic_face_detail.hpp"

#include <algorithm>
#include <cmath>

namespace hundun::detail {

bool gas_keys(yyjson_val* obj,std::initializer_list<std::string_view> allowed) {
  return case_input::only_keys(obj,allowed);
}

bool read_gas_fractions(yyjson_val* mass,const GasCase& c,std::vector<double>& y) {
  using namespace case_input;
  if(!yyjson_is_obj(mass)) return false;
  y.assign(c.names.size()-1,0.);
  std::size_t i{},size{};
  yyjson_val *key{},*value{};
  bool closed=false;
  double sum{};
  yyjson_obj_foreach(mass,i,size,key,value) {
    const std::string_view name(yyjson_get_str(key),yyjson_get_len(key));
    auto it=std::find(c.names.begin(),c.names.end(),name);
    double fraction{};
    if(it==c.names.end() || !finite_real(value,fraction) || !(fraction>=0. && fraction<=1.)) return false;
    if(it==c.names.end()-1) closed=true;
    else y[it-c.names.begin()]=fraction;
    sum+=fraction;
  }
  if(closed && std::abs(sum-1.)>1.e-12) return false;
  return true;
}

namespace {
using namespace case_input;
using Value=yyjson_val*;
constexpr const char* names[]{"x-","x+","y-","y+","z-","z+"};

bool state(Value obj,const GasCase& c,GasRegion& region,GasFace* trace=nullptr,
           std::vector<double>* storage=nullptr) {
  const auto n=c.names.size()-1;
  GasPrimitive q;
  auto* mass=yyjson_obj_get(obj,"mass_fractions");
  const bool mach=yyjson_obj_get(obj,"mach_vector")!=nullptr;
  const char* speed=mach?"mach_vector":"velocity_m_s";
  if(!object_has_exact_keys(obj,{"pressure_pa","temperature_k",speed,"mass_fractions"}) ||
     !finite_real(yyjson_obj_get(obj,"pressure_pa"),q.pressure_pa) ||
     !finite_real(yyjson_obj_get(obj,"temperature_k"),q.temperature_k) ||
     !parse_real3(yyjson_obj_get(obj,speed),q.velocity)) return false;
  std::vector<double> y;
  if(!read_gas_fractions(mass,c,y)) return false;
  q.fractions={y.data(),n};
  if(mach) {
    double h{},cp{},r{};
    if(!c.gas.thermo().mixture_enthalpy(q.temperature_k,{y.data(),n},h,cp,r) ||
       !(cp>r && r>0.)) return false;
    const double a=std::sqrt(cp/(cp-r)*r*q.temperature_k);
    q.velocity={a*q.velocity.x,a*q.velocity.y,a*q.velocity.z};
  }
  region.density.resize(n);
  region.state.species_density={region.density.data(),n};
  if(!c.gas.conserve(q,region.state)) return false;
  if(trace) {
    storage->resize(n);
    GasRecovery result;
    result.primitive.fractions={storage->data(),n};
    if(!c.gas.recover(region.state,result)) return false;
    *trace=gas_face(region.state,result);
  }
  return true;
}

bool drive(Value list,GasCase& c,GasPort& p) {
  if(!list) return true;
  const bool total=p.kind==GasPortKind::total_inlet;
  if((!total && p.kind!=GasPortKind::pressure_outlet) || !yyjson_is_arr(list) ||
     yyjson_arr_size(list)<2) return false;
  auto& points=c.drives.emplace_back(yyjson_arr_size(list));
  for(std::size_t i=0;i<points.size();++i) {
    auto* item=yyjson_arr_get(list,i);
    auto& point=points[i];
    if(!gas_keys(item,{"time_s","pressure_pa","temperature_k"}) ||
       !finite_real(yyjson_obj_get(item,"time_s"),point.time_s) ||
       !finite_real(yyjson_obj_get(item,"pressure_pa"),point.pressure_pa) ||
       !(point.pressure_pa>0.) || (i?point.time_s<=points[i-1].time_s:point.time_s!=0.))
      return false;
    auto* temp=yyjson_obj_get(item,"temperature_k");
    if(total) {
      if(!finite_real(temp,point.temperature_k) ||
         point.temperature_k<c.gas.thermo().minimum_temperature() ||
         point.temperature_k>c.gas.thermo().maximum_temperature()) return false;
    } else if(temp) return false;
  }
  // The initial entry also defines the constant input at startup.
  const auto& first=points.front();
  const double base=total?p.reference.pressure_pa:p.pressure_pa;
  if(std::abs(first.pressure_pa-base)>1.e-10*base ||
     (total && std::abs(first.temperature_k-p.reference.temperature_k)>1.e-10*first.temperature_k))
    return false;
  p.drive={points.data(),points.size()};
  return true;
}

bool port(Value obj,GasCase& c,unsigned side,GasPort& p,std::vector<double>& y) {
  const auto type=string_value(obj,"type");
  GasRegion scratch;
  auto* ref=yyjson_obj_get(obj,"state");
  if(type=="supersonic_inlet" || type=="sonic_inlet" || type=="characteristic") {
    if(!gas_keys(obj,{"type","state","wave"}) ||
       !state(ref,c,scratch,&p.reference,&y)) return false;
    if(yyjson_obj_get(obj,"wave")) {
      if(type!="characteristic") return false;
      const auto wave=string_value(obj,"wave");
      if(wave=="isentropic") p.isentropic=true;
      else if(wave!="linear") return false;
#ifdef HUNDUN_AMREX_RUNNER
      if(p.isentropic) return false;
#endif
    }
    p.kind=type=="characteristic"?GasPortKind::characteristic:
           type=="sonic_inlet"?GasPortKind::sonic_inlet:GasPortKind::supersonic_inlet;
    if(p.kind!=GasPortKind::characteristic && !imposed_inlet(p,side/2,side%2?1:-1)) return false;
  } else if(type=="no_slip") {
    p.kind=GasPortKind::no_slip;
    auto* wall=yyjson_obj_get(obj,"temperature_k");
    auto* speed=yyjson_obj_get(obj,"velocity_m_s");
    const auto& gas=c.gas.thermo();
    if(!c.grid.transport || !gas_keys(obj,{"type","temperature_k","velocity_m_s","wall_model","sample_cell"}) ||
       (speed && (!parse_real3(speed,p.wall_velocity) ||
                  (!(side/2==1 && c.channel.mapped) && component(p.wall_velocity,side/2)!=0.))) ||
       (wall && (!finite_real(wall,p.wall_temperature) ||
                 p.wall_temperature<gas.minimum_temperature() ||
                 p.wall_temperature>gas.maximum_temperature()))) return false;
    if(yyjson_obj_get(obj,"wall_model")) {
      const auto model=string_value(obj,"wall_model");
      if(model=="algebraic") p.wall_law=GasWallLaw::algebraic;
      else if(model=="equilibrium") p.wall_law=GasWallLaw::equilibrium;
      else if(model!="resolved") return false;
    }
    if(auto* sample=yyjson_obj_get(obj,"sample_cell")) {
      if(p.wall_law==GasWallLaw::resolved || !yyjson_is_uint(sample) ||
         yyjson_get_uint(sample)<1 || yyjson_get_uint(sample)>3) return false;
      p.sample_cell=unsigned(yyjson_get_uint(sample));
    }
  } else if(type=="total_inlet" || type=="mass_flux_inlet") {
    if(type=="mass_flux_inlet") {
#ifdef HUNDUN_AMREX_RUNNER
      return false;
#else
      p.kind=GasPortKind::mass_flux_inlet;
      if(!object_has_exact_keys(obj,{"type","state","direction","mass_flux_kg_m2_s"}) ||
         (c.control.scheme!=GasScheme::muscl && c.control.scheme!=GasScheme::teno) ||
         !c.areas.empty() || c.channel.mapped ||
         !finite_real(yyjson_obj_get(obj,"mass_flux_kg_m2_s"),p.mass_flux_kg_m2_s) ||
         !(p.mass_flux_kg_m2_s>0.)) return false;
#endif
    } else {
      p.kind=GasPortKind::total_inlet;
      if(!gas_keys(obj,{"type","state","direction","history"})) return false;
    }
    if(!state(ref,c,scratch,&p.reference,&y) ||
       !parse_real3(yyjson_obj_get(obj,"direction"),p.direction)) return false;
    const auto v=p.reference.velocity,u=p.direction;
    const double length=std::sqrt(u.x*u.x+u.y*u.y+u.z*u.z);
    if(v.x || v.y || v.z || !std::isfinite(length) ||
       !((side%2?1.:-1.)*component(u,side/2)<0.)) return false;
    p.direction={u.x/length,u.y/length,u.z/length};
  } else if(type=="pressure_outlet") {
    p.kind=GasPortKind::pressure_outlet;
    if(yyjson_obj_get(obj,"response")) {
#ifdef HUNDUN_AMREX_RUNNER
      return false;
#else
      if(!ref || string_value(obj,"response")!="isentropic" || yyjson_obj_get(obj,"history"))
        return false;
      p.isentropic=true;
#endif
    }
    if(!gas_keys(obj,{"type","pressure_pa","state","history","response"}) ||
       !finite_real(yyjson_obj_get(obj,"pressure_pa"),p.pressure_pa) || !(p.pressure_pa>0.) ||
       (ref && !state(ref,c,scratch,&p.reference,&y))) return false;
  } else {
    if(!object_has_exact_keys(obj,{"type"})) return false;
    if(type=="slip") p.kind=GasPortKind::slip;
    else if(type=="supersonic_outlet") p.kind=GasPortKind::supersonic_outlet;
    else if(type!="extrapolate") return false;
  }
  return drive(yyjson_obj_get(obj,"history"),c,p);
}

bool boundaries(Value obj,GasCase& c) {
  if(!gas_keys(obj,{"x-","x+","y-","y+","z-","z+"})) return false;
  const auto n=c.mesh.exact_cells;
  const int sizes[]{n.x,n.y,n.z};
  for(unsigned d=0;d<3;++d) {
    auto* a=yyjson_obj_get(obj,names[2*d]);
    auto* b=yyjson_obj_get(obj,names[2*d+1]);
    if(sizes[d]==1) { if(a || b) return false; continue; }
    if(!a || !b) return false;
    if(string_value(a,"type")=="periodic") {
      if(string_value(b,"type")!="periodic" || !object_has_exact_keys(a,{"type"}) ||
         !object_has_exact_keys(b,{"type"})) return false;
      c.grid.boundary[d]=GasBoundary::periodic;
    } else if(!port(a,c,2*d,c.grid.ports[2*d],c.compositions[2*d]) ||
              !port(b,c,2*d+1,c.grid.ports[2*d+1],c.compositions[2*d+1]) ||
              c.grid.ports[2*d].sample_cell>unsigned(sizes[d]) ||
              c.grid.ports[2*d+1].sample_cell>unsigned(sizes[d])) return false;
  }
  return true;
}

unsigned index(Value side) {
  if(!yyjson_is_str(side)) return 6;
  const auto name=std::string_view(yyjson_get_str(side),yyjson_get_len(side));
  return unsigned(std::find(names,names+6,name)-names);
}

// One exposed face of a box may be an inlet. The same normal convention
// as outer patches selects both the physical plane and the entering state.
bool solid_inlets(Value list,GasCase& c) {
  if(!list) return true;
  const auto n=c.mesh.exact_cells;
  const int size[]{n.x,n.y,n.z};
  for(std::size_t i=0;i<c.solids.size();++i) {
    auto* obj=yyjson_obj_get(yyjson_arr_get(list,i),"inlet");
    if(!obj) continue;
    if(!object_has_exact_keys(obj,{"side","condition"})) return false;
    auto& box=c.solids[i];
    const auto s=index(yyjson_obj_get(obj,"side"));
    box.inlet_side=s;
    if(s>=6) return false;
    if(c.inlet_fractions.empty()) c.inlet_fractions.resize(c.solids.size());
    if(!port(yyjson_obj_get(obj,"condition"),c,s,box.inlet,c.inlet_fractions[i]) ||
       !imposed_inlet(box.inlet,s/2,s%2?1:-1)) return false;

    // Every face cell must touch a gas cell inside the domain. Do this
    // in global indices so partitioning cannot hide an obstructed inlet.
    int lo[]{box.lower.x,box.lower.y,box.lower.z};
    int hi[]{box.upper.x,box.upper.y,box.upper.z};
    const auto d=s/2;
    lo[d]=s%2?lo[d]-1:hi[d];
    hi[d]=lo[d]+1;
    if(lo[d]<0 || hi[d]>size[d]) return false;
    for(const auto& other:c.solids)
      if(lo[0]<other.upper.x && hi[0]>other.lower.x &&
         lo[1]<other.upper.y && hi[1]>other.lower.y &&
         lo[2]<other.upper.z && hi[2]>other.lower.z) return false;
  }
  return true;
}

bool limits(Value values,const GasCase& c,unsigned d,Int3& p) {
  if(!yyjson_is_arr(values) || yyjson_arr_size(values)!=2) return false;
  unsigned j=0;
  for(unsigned k=0;k<3;++k) if(k!=d) {
    double x{};
    if(!finite_real(yyjson_arr_get(values,j++),x) ||
       !mesh_plane(c.mesh,k,x,k==0?p.x:k==1?p.y:p.z)) return false;
  }
  return true;
}
}  // namespace

bool gas_regions(Value root,GasCase& c) {
  auto* list=yyjson_obj_get(root,"regions");
  if(list && !yyjson_is_arr(list)) return false;
  c.regions.resize(1+yyjson_arr_size(list));
  if(!state(yyjson_obj_get(root,"initial"),c,c.regions[0])) return false;
  for(std::size_t i=1;i<c.regions.size();++i) {
    auto& part=c.regions[i];
    auto* box=yyjson_arr_get(list,i-1);
    if(!object_has_exact_keys(box,{"lo_m","hi_m","state"}) ||
       !parse_real3(yyjson_obj_get(box,"lo_m"),part.lower) ||
       !parse_real3(yyjson_obj_get(box,"hi_m"),part.upper) ||
       !state(yyjson_obj_get(box,"state"),c,part)) return false;
    for(unsigned d=0;d<3;++d)
      if(component(part.lower,d)<component(c.mesh.lower,d) || component(part.upper,d)>component(c.mesh.upper,d) ||
         component(part.lower,d)>=component(part.upper,d)) return false;
  }
  return true;
}

bool read_gas_state(Value obj,const GasCase& c,GasRegion& region,GasFace* trace,
                    std::vector<double>* storage) {
  return state(obj,c,region,trace,storage);
}

bool gas_ports(Value root,GasCase& c) {
  if(!boundaries(yyjson_obj_get(root,"boundaries"),c) ||
     !solid_inlets(yyjson_obj_get(root,"solids"),c)) return false;
  auto* patches=yyjson_obj_get(root,"patches");
  auto* profiles=yyjson_obj_get(root,"wall_profiles");
  if((patches && !yyjson_is_arr(patches)) || (profiles && !yyjson_is_arr(profiles))) return false;
  auto& g=c.grid;
  const auto n=c.mesh.exact_cells;
  const int cells[]{n.x,n.y,n.z};
  for(unsigned side=0;side<6;++side) c.has_wall[side]=gas_wall(g.ports[side].kind);
  for(std::size_t i=0;i<yyjson_arr_size(profiles);++i) {
    const auto side=index(yyjson_arr_get(profiles,i));
    if(side>=6 || !c.has_wall[side] || g.wall_profiles[side]) return false;
    g.wall_profiles[side]=true;
  }
  c.patches.resize(yyjson_arr_size(patches));
  for(std::size_t i=0;i<c.patches.size();++i) {
    auto* spec=yyjson_arr_get(patches,i);
    auto* swirl=yyjson_obj_get(spec,"swirl");
    auto* immersed=yyjson_obj_get(spec,"immersed");
    auto& p=c.patches[i];
    const auto side=p.side=index(yyjson_obj_get(spec,"side"));
    const auto d=side/2;
    if(side>=6 || cells[d]<2 || !c.areas.empty() ||
       !port(yyjson_obj_get(spec,"condition"),c,side,p.port,p.fractions) ||
       p.port.wall_law!=GasWallLaw::resolved) return false;
    p.port.patch_id=i+1;
    if(immersed) {
      if(!object_has_exact_keys(spec,{"side","condition","immersed"}) ||
         !yyjson_is_true(immersed) || c.inlet_table.empty() ||
         p.port.kind!=GasPortKind::mass_flux_inlet) return false;
      p.immersed=true;
      continue;
    }
    auto* rows=yyjson_obj_get(spec,"rows");
    if(rows) {
      if(swirl ? !object_has_exact_keys(spec,{"side","rows","condition","swirl"})
               : !object_has_exact_keys(spec,{"side","rows","condition"})) return false;
    } else if(swirl ? !object_has_exact_keys(spec,{"side","lo_m","hi_m","condition","swirl"})
             : !object_has_exact_keys(spec,{"side","lo_m","hi_m","condition"})) return false;
    if(g.boundary[d]==GasBoundary::periodic || g.ports[side].wall_law!=GasWallLaw::resolved ||
       (g.wall_profiles[side] && !gas_wall(p.port.kind))) return false;
    if(swirl && (p.port.kind!=GasPortKind::mass_flux_inlet ||
                 !axial_inlet(side,p.port.direction) ||
                 !parse_swirl(swirl,p.swirl.emplace()))) return false;
    p.upper=n;
    if(rows) {
      if(!case_input::parse_inlet_rows(rows,p.rows) || !valid_inlet_rows(p.rows,n,side)) return false;
    } else if(!limits(yyjson_obj_get(spec,"lo_m"),c,d,p.lower) ||
              !limits(yyjson_obj_get(spec,"hi_m"),c,d,p.upper) ||
              p.lower.x>=p.upper.x || p.lower.y>=p.upper.y || p.lower.z>=p.upper.z) return false;
    for(std::size_t k=0;k<i;++k) {
      const auto& q=c.patches[k];
      if(!q.immersed && q.side==side && (rows || !q.rows.empty()) &&
         !disjoint_inlet_rows(q.rows,p.rows)) return false;
    }
    c.has_wall[side]=c.has_wall[side] || gas_wall(p.port.kind);
  }
  // A fixed-grid opening is a physical face, never a TENO stencil.
  // The separate coarse/fine port implementation is still MUSCL-only.
  if(c.control.scheme==GasScheme::teno && yyjson_obj_get(root,"amr")) {
    for(const auto& p:g.ports) if(p.kind==GasPortKind::mass_flux_inlet) return false;
    for(const auto& p:c.patches) if(p.port.kind==GasPortKind::mass_flux_inlet) return false;
  }
  g.surface_budget=!c.solids.empty() || !c.patches.empty() || yyjson_arr_size(profiles);
  return true;
}

Status bind_gas_ports(GasRun& run) {
  auto& c=run.input;
  const auto b=run.patch.begin,n=run.patch.cells,N=c.mesh.exact_cells;
  const int count[]{n.x,n.y,n.z},all[]{N.x,N.y,N.z},offset[]{b.x,b.y,b.z};
  for(unsigned side=0;side<6;++side) {
    const auto d=side/2;
    if(side%2?offset[d]+count[d]!=all[d]:offset[d]!=0) continue;
    auto& ports=c.ports[side];
    std::vector<bool> assigned;
    for(const auto& spec:c.patches) if(!spec.immersed && spec.side==side) {
      // Row order matches GasSweep::Line and the primitive halo planes.
      const unsigned u=d==0?1:0,v=d==2?1:2;
      const int lo[]{spec.lower.x,spec.lower.y,spec.lower.z};
      const int hi[]{spec.upper.x,spec.upper.y,spec.upper.z};
      if(ports.empty()) {
        ports.assign(std::size_t(count[u])*count[v],c.grid.ports[side]);
        assigned.resize(ports.size());
      }
      if(!fill_inlet({lo[u],lo[v],hi[u],hi[v]},spec.rows,offset[u],offset[v],
                     count[u],count[v],[&](int x,int y) {
          const auto j=std::size_t(y)*count[u]+x;
          if(assigned[j]) return false;
          assigned[j]=true;
          ports[j]=spec.port;
          if(spec.swirl && !inlet_direction(*spec.swirl,run.geometry,side,
                  x+offset[u],y+offset[v],ports[j].direction))
            return false;
          return true;
      })) return {StatusCode::invalid_case,881U};
    }
    if(!ports.empty()) c.grid.patches[side]={ports.data(),ports.size()};
  }
  return {};
}
}  // namespace hundun::detail
