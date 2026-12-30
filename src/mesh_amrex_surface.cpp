// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_detail.hpp"
#include "mesh_mask_detail.hpp"
#include "bc_inlet_rows_detail.hpp"
#include "bc_swirl_detail.hpp"

#include <AMReX_ParallelDescriptor.H>
#include <algorithm>
#include <cstdio>

namespace hundun::detail {

// Use the same physical owner for both the exterior state and its flux.
const GasPort& GasHierarchy::external_port(int lev,unsigned side,ax::IntVect cell) const {
  if(!input.patches.empty()) {
    const int u=side<2?1:0,v=side<4?2:1;
    if(lev) cell.coarsen(refRatio(0));
    for(const auto& p:input.patches)
      if(p.side==side && cell[0]>=p.lower.x && cell[0]<p.upper.x &&
         cell[1]>=p.lower.y && cell[1]<p.upper.y &&
         cell[2]>=p.lower.z && cell[2]<p.upper.z &&
         (p.rows.empty() || inlet_contains(p.rows,cell[u],cell[v]))) return p.port;
  }
  return input.grid.ports[side];
}

// Select material and rate on the parent marker, but sample the direction
// at the centre of the current face. Children of a patch have distinct radii.
namespace {
Real3 radius(const ax::Geometry& g,const InletSwirl& law,unsigned side,ax::IntVect i) {
  const auto position=[&](int d) {return g.ProbLo(d)+(i[d]+.5)*g.CellSize(d);};
  return inlet_radius(law,side,position(side<2?1:0),position(side<4?2:1));
}
}

bool GasHierarchy::orient_port(int lev,unsigned side,ax::IntVect i,GasPort& port) const {
  if(!port.patch_id) return true;
  const auto& law=input.patches[port.patch_id-1].swirl;
  return !law || inlet_direction(*law,side,radius(Geom(lev),*law,side,i),port.direction);
}

// The accepted inward momentum already contains the RK quadrature and
// the physical area. Its normal pressure force has zero axial moment.
void GasHierarchy::angular_rate(int lev,unsigned side,ax::IntVect i,std::size_t patch,Real3 f) {
  const auto& law=input.patches[patch-1].swirl;
  if(!law) return;
  const auto r=radius(Geom(lev),*law,side,i);
  const auto n=inlet_normal(side);
  torque[patch-1]+=n.x*(r.y*f.z-r.z*f.y)+n.y*(r.z*f.x-r.x*f.z)+n.z*(r.x*f.y-r.y*f.x);
}

void GasHierarchy::report_swirl(std::uint64_t index) {
  ax::ParallelDescriptor::ReduceRealSum(torque.data(),int(torque.size()));
  if(!run.rank) for(std::size_t j=0;j<torque.size();++j) if(input.patches[j].swirl)
    std::printf("AMR swirl step=%llu patch=%zu axial_moment_N_m=%.17g\n",
                static_cast<unsigned long long>(index),j+1,torque[j]);
}

// Covered mixed parents never provide interpolation through the wall.
// Resolve the children in the periodic image of the original fine cell.
bool GasHierarchy::solid(int lev,ax::IntVect i) const noexcept {
  if(input.fluid_marker.empty()) return false;
  const auto& g=Geom(lev);
  for(int d=0;d<3;++d) {
    const int n=g.Domain().length(d);
    if(i[d]>=0 && i[d]<n) continue;
    if(!g.isPeriodic(d)) return false;
    i[d]=(i[d]%n+n)%n;
  }
  const auto p=lev?ax::coarsen(i,refRatio(0)):i;
  const auto id=marker_index(input.mesh.exact_cells,p[0],p[1],p[2]);
  const auto value=input.fluid_marker[id];
  if(value!=2) return !value;
  const auto& geometry=input.amr.subcells;
  const auto j=i-p*geometry.ratio;
  return !lev || !geometry.gas(id,j[0],j[1],j[2]);
}

// Keep the geometry count in parent faces for the input receipt. The
// accepted heat is instead summed by the owners of the current leaves.
bool GasHierarchy::prepare_wall_zones() {
  if(input.wall_table.empty()) return true;
  const auto& gas=input.gas.thermo();
  if(!input.grid.transport || !wall_map.read(input.wall_table,input.fluid_marker,input.mesh,
      gas.minimum_temperature(),gas.maximum_temperature(),{},input.mesh.exact_cells)) return false;
  auto& tr=input.transport;
  tr.internal.zones=std::move(wall_map.zones);
  tr.stage_heat_w.resize(tr.internal.zones.size());
  if(run.rank) for(auto& zone:tr.internal.zones) {
    zone.area_m2=0.;
    zone.faces=0;
  }
  std::string{}.swap(input.wall_table);
  return true;
}

// The flux owner need not own the fluid cell. Include local halo slots
// and attach a zone only to children touching that particular parent face.
void GasHierarchy::bind_wall_zones(int lev,const ax::Box& region,const MeshBlock& view) {
  auto& tr=input.transport;
  auto& links=tr.internal.faces;
  links.clear();
  tr.on_wall.assign(traces.size(),false);
  std::fill(tr.stage_heat_w.begin(),tr.stage_heat_w.end(),0.);
  const auto local=region&Geom(lev).Domain();
  const auto parents=lev?ax::coarsen(local,refRatio(0)):local;
  const auto n=input.mesh.exact_cells;
  const auto& records=wall_map.faces;
  const auto ratio=lev?refRatio(0):ax::IntVect(1);
  for(int k=parents.smallEnd(2);k<=parents.bigEnd(2);++k)
    for(int j=parents.smallEnd(1);j<=parents.bigEnd(1);++j) {
      const auto first=marker_index(n,parents.smallEnd(0),j,k);
      const auto end=first+parents.length(0);
      auto link=std::lower_bound(records.begin(),records.end(),first*6,
        [](const WallFace& f,std::size_t key){return f.key<key;});
      for(;link!=records.end() && link->key/6<end;++link) {
        const unsigned side=link->key%6,d=side/2;
        const auto parent=marker_cell(n,link->key/6);
        ax::IntVect i(parent.x*ratio[0],parent.y*ratio[1],parent.z*ratio[2]);
        if(side%2) i[d]+=ratio[d]-1;
        for(int u=0;u<ratio[(d+1)%3];++u) for(int v=0;v<ratio[(d+2)%3];++v) {
          auto p=i;
          p[(d+1)%3]+=u;
          p[(d+2)%3]+=v;
          if(!local.contains(p)) continue;
          const auto id=view.offset(tuple(p));
          tr.on_wall[id]=true;
          links.push_back({std::uint32_t(6*id+side),link->region});
        }
      }
    }
  if(lev) std::sort(links.begin(),links.end(),[](const WallFace& a,const WallFace& b){
    return a.key<b.key;
  });
}

// Never infer a jump from a placeholder in a blocked cell. Keep the
// resolved wall stencil and the rims of partially open ports refined.
bool GasHierarchy::protect_wall(const ax::IntVect& i) const noexcept {
  const auto& g=Geom(0);
  for(int d=0;d<3;++d) {
    if(g.Domain().length(d)==1) continue;
    const auto e=ax::IntVect::TheDimensionVector(d);
    if(solid(0,i-e) || solid(0,i+e)) return true;
    if(g.isPeriodic(d)) continue;
    if(i[d]==0 && external_port(0,2*d,i).patch_id) return true;
    if(i[d]==g.Domain().bigEnd(d) && external_port(0,2*d+1,i).patch_id) return true;
  }
  return false;
}

// Include the transverse halo. A boundary gradient in a neighboring
// block must see the same aperture as its owned Riemann problem.
bool GasHierarchy::local_ports(int lev,const ax::Box& region,GasGrid& grid) {
  const auto& g=Geom(lev);
  for(unsigned side=0;side<6;++side) {
    if(!perforated[side]) continue;
    const int d=side/2,u=d==0?1:0,v=d==2?1:2;
    const int plane=side%2?g.Domain().bigEnd(d):0;
    if(plane<region.smallEnd(d) || plane>region.bigEnd(d)) continue;
    auto& ports=section_ports[side];
    ports.resize(std::size_t(region.length(u))*region.length(v));
    auto box=region;
    box.setSmall(d,plane);
    box.setBig(d,plane);
    std::size_t row{};
    for(ax::BoxIterator it(box);it.ok();++it) {
      auto i=it();
      for(int k:{u,v}) if(g.isPeriodic(k)) {
        const auto n=g.Domain().length(k);
        i[k]=(i[k]%n+n)%n;
      }
      auto& port=ports[row++];
      port=external_port(lev,side,i);
      if(!orient_port(lev,side,i,port)) return false;
    }
    grid.patches[side]={ports.data(),ports.size()};
  }
  return true;
}

// The positive normal points out of the gas. Pressure precedes the
// viscous correction, while the force uses the full momentum flux.
void GasHierarchy::surface(unsigned group,int side,double area_time,
                           const ax::Array4<const double>& f,const ax::IntVect& face,bool wall) {
  auto* v=run.step.surfaces.data()+8*group;
  v[0]+=area_time;
  if(wall) {
    v[1]+=area_time*f(face,columns);
    v[7]+=area_time;
  }
  for(int k=0;k<5;++k) v[2+k]-=side*area_time*f(face,k);
}

// Read the synchronized flux from the gas owner. A face owner can lie
// in the solid (also across a rank cut), so counting at the Riemann
// solve would mix physical and covered parent faces.
void GasHierarchy::wall_balance(int lev,GasStage clock) {
  const auto& g=Geom(lev);
  const auto& level=levels[lev];
  const bool masked=lev<finestLevel();
  for(ax::MFIter m(level.state);m.isValid();++m) {
    const auto active=masked?leaf.const_array(m):ax::Array4<const int>{};
    const auto view=block_view(m.validbox(),m.fabbox(),g);
    for(ax::BoxIterator it(m.validbox());it.ok();++it) {
      const auto& i=it();
      if((masked && !active(i)) || solid(lev,i)) continue;
      for(int d=0;d<3;++d) {
        if(g.Domain().length(d)==1) continue;
        const auto e=ax::IntVect::TheDimensionVector(d);
        for(int side:{-1,1}) {
          if(!solid(lev,side>0?i+e:i-e)) continue;
          const auto face=side>0?i+e:i;
          const auto f=level.flux[d].const_array(m);
          const double a=view.area(d)*clock.integral_s();
          surface(6+2*d+(side>0),side,a,f,face,true);
          for(int k=0;k<width;++k) run.step.boundary_change[k]-=side*a*f(face,k);
          if(!wall_map.faces.empty()) {
            const auto p=lev?ax::coarsen(i,refRatio(0)):i;
            const auto id=marker_index(input.mesh.exact_cells,p[0],p[1],p[2]);
            if(const auto* link=wall_map.find(id,2*d+(side>0))) {
              // No penetration or work at a stationary wall. Consume
              // only the final stage flux, never pressure trial sums.
              const double heat=-side*view.area(d)*f(face,4);
              input.transport.internal.zones[link->region].heat_w+=clock.quadrature*heat;
              trial[lev].heat+=heat;
            }
          }
          trial[lev].area+=view.area(d);
          trial[lev].sample+=.5*g.CellSize(d)*view.area(d);
        }
      }
    }
  }
}

}  // namespace hundun::detail
