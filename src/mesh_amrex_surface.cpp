// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_detail.hpp"
#include "mesh_mask_detail.hpp"

namespace hundun::detail {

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
void GasHierarchy::local_ports(int lev,const ax::Box& region,GasGrid& grid) {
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
      ports[row++]=external_port(lev,side,i);
    }
    grid.patches[side]={ports.data(),ports.size()};
  }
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
          trial[lev].area+=view.area(d);
          trial[lev].sample+=.5*g.CellSize(d)*view.area(d);
        }
      }
    }
  }
}

}  // namespace hundun::detail
