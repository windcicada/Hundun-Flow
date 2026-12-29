// SPDX-License-Identifier: Apache-2.0
#include "supersonic_case_detail.hpp"
#include "mesh_plane_detail.hpp"
#include "io_case_json_detail.hpp"
#ifndef HUNDUN_AMREX_RUNNER
#include "io_case_files_detail.hpp"
#include "mesh_mask_detail.hpp"
#endif
#include "supersonic_face_detail.hpp"
#include "supersonic_sweep_detail.hpp"
#include "io_output_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iomanip>
#include <limits>
#include <map>
#include <sstream>

namespace hundun::detail {
namespace {
constexpr Status kSolid{StatusCode::invalid_case,880U};
constexpr Status kMpi{StatusCode::mpi_failure,880U};
}  // namespace

bool gas_solids(yyjson_val* list,GasCase& c) {
  using namespace case_input;
  if(!list) return true;
  const auto count=yyjson_arr_size(list);
  if(!count || count>UINT16_MAX || !c.areas.empty() || c.control.scheme==GasScheme::sharp)
    return false;
  const auto n=c.mesh.exact_cells;
  if((n.x>1)+(n.y>1)+(n.z>1)<2) return false;
  c.solids.resize(count);
  for(std::size_t i=0;i<count;++i) {
    auto* obj=yyjson_arr_get(list,i);
    auto& box=c.solids[i];
    auto* temperature=yyjson_obj_get(obj,"temperature_k");
    if(!gas_keys(obj,{"type","lo_m","hi_m","temperature_k","inlet"}) ||
       yyjson_obj_size(obj)!=3U+unsigned(temperature!=nullptr)+unsigned(yyjson_obj_get(obj,"inlet")!=nullptr))
      return false;
    const auto type=string_value(obj,"type");
    if(type=="slip" && !temperature) box.wall.kind=GasPortKind::slip;
    else if(type=="no_slip" && c.grid.transport) box.wall.kind=GasPortKind::no_slip;
    else return false;
    auto& tw=box.wall.wall_temperature;
    if(temperature && (!finite_real(temperature,tw) || tw<c.gas.thermo().minimum_temperature() ||
                       tw>c.gas.thermo().maximum_temperature())) return false;
    auto bounds=[&](const char* key,Int3& p) {
      Real3 x;
      return parse_real3(yyjson_obj_get(obj,key),x) &&
             mesh_plane(c.mesh,0,x.x,p.x) && mesh_plane(c.mesh,1,x.y,p.y) &&
             mesh_plane(c.mesh,2,x.z,p.z);
    };
    if(!bounds("lo_m",box.lower) || !bounds("hi_m",box.upper) ||
       box.lower.x>=box.upper.x || box.lower.y>=box.upper.y || box.lower.z>=box.upper.z)
      return false;
  }
  return true;
}

#ifndef HUNDUN_AMREX_RUNNER
namespace {
// Each donor carries one label into the existing halo exchange. A label
// denotes a combination of face conditions, not a unique inlet per cell.
// Build the dictionary from the same global ordering on every rank.
bool label_openings(GasCase& c,Int3 begin,Int3 cells) {
  std::vector<unsigned> sides;
  for(const auto& p:c.patches) sides.push_back(p.immersed?p.side:6U);
  std::vector<WallFace> links;
  const auto n=c.mesh.exact_cells;
  if(!inlet_links(c.inlet_table,c.mesh,sides,links,c.fluid_marker)) return false;
  using Directions=std::array<std::uint32_t,6>;
  std::map<std::size_t,Directions> donors;
  for(const auto& link:links) {
    std::size_t donor{};
    if(!solid_neighbor(n,link.key/6,link.key%6,donor)) return false;
    donors[donor][link.key%6]=link.region+1;
    const auto p=marker_cell(n,link.key/6);
    const int x=p.x-begin.x,y=p.y-begin.y,z=p.z-begin.z;
    if(x>=0 && x<cells.x && y>=0 && y<cells.y && z>=0 && z<cells.z &&
       c.transport.internal.find(marker_index(cells,x,y,z),link.key%6)) return false;
  }
  std::map<Directions,std::uint16_t> ids;
  for(const auto& [index,faces]:donors) {
    auto& id=ids[faces];
    if(!id) {
      if(c.solids.size()>=UINT16_MAX) return false;
      GasSolid tag;
      tag.wall=c.solids.front().wall;
      for(unsigned f=0;f<6;++f)
        if(faces[f]) tag.openings[f]=&c.patches[faces[f]-1].port;
      c.solids.push_back(tag);
      id=std::uint16_t(c.solids.size());
    }
    const auto p=marker_cell(n,index);
    const int x=p.x-begin.x,y=p.y-begin.y,z=p.z-begin.z;
    if(x>=0 && x<cells.x && y>=0 && y<cells.y && z>=0 && z<cells.z)
      c.labels[marker_index(cells,x,y,z)]=id;
  }
  std::string{}.swap(c.inlet_table);
  return true;
}
}  // namespace

Status label_gas_cells(GasRun& run) {
  auto& c=run.input;
  const auto b=run.patch.begin,n=run.patch.cells;
  c.labels.assign(run.states.size(),0);
  if(!c.fluid_marker.empty()) {
    for(int z=0;z<n.z;++z) for(int y=0;y<n.y;++y) {
      const auto src=marker_index(c.mesh.exact_cells,b.x,y+b.y,z+b.z);
      const auto dst=marker_index(n,0,y,z);
      for(int x=0;x<n.x;++x) c.labels[dst+x]=c.fluid_marker[src+x]?0:1;
    }
    if(!c.wall_table.empty()) {
      const auto& gas=c.gas.thermo();
      auto& tr=c.transport;
      if(!tr.internal.read(c.wall_table,c.fluid_marker,c.mesh,gas.minimum_temperature(),
                           gas.maximum_temperature(),b,n)) return kSolid;
      tr.stage_heat_w.resize(tr.internal.zones.size());
      tr.on_wall.assign(c.labels.size(),false);
      for(const auto& f:tr.internal.faces) tr.on_wall[f.key/6]=true;
      std::string{}.swap(c.wall_table);
    }
    if(!c.inlet_table.empty() && !label_openings(c,b,n)) return kSolid;
    std::string{}.swap(c.fluid_marker);
  } else for(std::size_t j=0;j<c.solids.size();++j) {
    const auto lo=c.solids[j].lower,hi=c.solids[j].upper;
    for(int z=std::max(lo.z-b.z,0);z<std::min(hi.z-b.z,n.z);++z)
      for(int y=std::max(lo.y-b.y,0);y<std::min(hi.y-b.y,n.y);++y)
        for(int x=std::max(lo.x-b.x,0);x<std::min(hi.x-b.x,n.x);++x) {
          auto& label=c.labels[(std::size_t(z)*n.y+y)*n.x+x];
          if(label) return kSolid;
          label=std::uint16_t(j+1);
        }
  }
  c.grid.solids={c.solids.data(),c.solids.size()};
  c.grid.labels={c.labels.data(),c.labels.size()};
  return {};
}

Status sync_gas_solids(GasRun& run) {
  auto& c=run.input;
  std::uint64_t gas=std::count(c.labels.begin(),c.labels.end(),0);
  long double volume{};
  for(std::size_t i=0;i<c.labels.size();++i)
    if(!c.labels[i]) volume+=gas_volume(c.grid,i);
  if(MPI_Allreduce(MPI_IN_PLACE,&volume,1,MPI_LONG_DOUBLE,MPI_SUM,run.comm)!=MPI_SUCCESS)
    return kMpi;
  if(MPI_Allreduce(MPI_IN_PLACE,&gas,1,MPI_UINT64_T,MPI_SUM,run.comm)!=MPI_SUCCESS) return kMpi;
  if(!gas) return kSolid;
  if(c.grid.exchange) {
    auto status=output_collective_stage(run.comm,[&]() -> Status {
      c.labels.resize(run.exchange.storage());
      c.grid.labels={c.labels.data(),c.labels.size()};
      return {};
    });
    if(!status) return status;
    status=run.exchange.labels(c.labels.data());
    if(!status) return status;
  }
  if(!run.rank) {
    std::fprintf(stdout,"GAS %s=%zu fluid_cells=%llu volume_m3=%.17g\n",
                 c.solids.front().upper.x?"solid_boxes":"marker_regions",
                 c.solids.size(),static_cast<unsigned long long>(gas),double(volume));
  }
  return {};
}

Status write_gas_surfaces(GasRun& a,const ApplicationRunOptions& options,
                          ApplicationRunReport& report) {
  auto s=a.step.surfaces;
  if(MPI_Allreduce(MPI_IN_PLACE,s.data(),int(s.size()),MPI_DOUBLE,MPI_SUM,a.comm)!=MPI_SUCCESS)
    return kMpi;
  return output_collective_stage(a.comm,[&]() -> Status {
    if(a.rank) return {};
    const auto path=options.run_directory/"surface.csv";
    std::ostringstream log;
    if(!std::filesystem::exists(path))
      log<<"step,time_s,dt_s,location,side,area_m2,wall_pressure_Pa,"
           "mass_in_kg_s,momentum_x_in_N,momentum_y_in_N,momentum_z_in_N,energy_in_W,wall_area_m2\n";
    log<<std::setprecision(17);
    const char* names[]{"x-","x+","y-","y+","z-","z+"};
    const char* locations[]{"outer","solid","solid_inlet"};
    for(unsigned i=0;i<s.size()/8;++i) {
      const auto* v=s.data()+8*i;
      if(!(v[0]>0.)) continue;
      log<<report.accepted_steps<<','<<report.final_time<<','<<a.step.dt
         <<','<<locations[i/6]<<','<<names[i%6]<<','<<v[0]/a.step.dt<<',';
      if(v[7]>0.) log<<v[1]/v[7];
      for(unsigned k=2;k<8;++k) log<<','<<v[k]/a.step.dt;
      log<<'\n';
    }
    return output_write_file(path,log.str(),true,&report.io_failure)?Status{}:
           Status{StatusCode::io_failure,880U};
  },&report.io_failure);
}
#endif
}  // namespace hundun::detail
