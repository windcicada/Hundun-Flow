// SPDX-License-Identifier: Apache-2.0
#include "supersonic_case_detail.hpp"
#include "mesh_plane_detail.hpp"
#ifndef HUNDUN_AMREX_RUNNER
#include "io_case_files_detail.hpp"
#endif
#include "io_case_json_detail.hpp"
#include "io_output_detail.hpp"

#include <algorithm>
#include <cmath>

namespace hundun::detail {

bool gas_mesh(yyjson_val* root,GasCase& c) {
  using namespace case_input;
  auto& m=c.mesh;
  if(!parse_positive_real3(yyjson_obj_get(root,"length_m"),m.upper) ||
     !parse_optional_cells(yyjson_obj_get(root,"cells"),m.has_exact_cells,m.exact_cells) ||
     !m.has_exact_cells) return false;
  const auto n=m.exact_cells;
  m.minimum_spacing={m.upper.x/n.x,m.upper.y/n.y,m.upper.z/n.z};
  if(auto* origin=yyjson_obj_get(root,"origin_m")) {
    if(!parse_real3(origin,m.lower)) return false;
    m.upper={m.lower.x+m.upper.x,m.lower.y+m.upper.y,m.lower.z+m.upper.z};
    if(!ordered_domain(m.lower,m.upper)) return false;
  }
  const int active=(n.x>1)+(n.y>1)+(n.z>1);
  if(c.control.scheme==GasScheme::teno) {
    if(!active) return false;
    for(int size:{n.x,n.y,n.z}) if(size!=1 && size<6) return false;
  }
  if((!active && (!c.grid.reaction || c.grid.transport)) || (c.control.scheme==GasScheme::sharp &&
      (active!=1 || std::max({n.x,n.y,n.z})<6))) return false;
  auto* areas=yyjson_obj_get(root,"area_m2");
  if(areas) {
    if(c.grid.transport || c.control.scheme==GasScheme::sharp || c.control.scheme==GasScheme::teno ||
       n.y!=1 || n.z!=1 || !yyjson_is_arr(areas) ||
       yyjson_arr_size(areas)!=std::size_t(n.x)+1) return false;
    c.areas.resize(yyjson_arr_size(areas));
    for(std::size_t i=0;i<c.areas.size();++i)
      if(!finite_real(yyjson_arr_get(areas,i),c.areas[i]) || !(c.areas[i]>0.)) return false;
  }
  m.limits={UINT64_C(1)<<32,UINT64_C(16)<<30};
  return true;
}

bool gas_channel(yyjson_val* list,GasCase& c) {
  using namespace case_input;
  if(!list) return true;
  const auto n=c.mesh.exact_cells;
  auto& g=c.grid;
  if(!yyjson_is_arr(list) || yyjson_arr_size(list)<2 ||
     n.x<2 || n.y<2 || !c.areas.empty() ||
     g.boundary[1]==GasBoundary::periodic ||
     c.control.scheme==GasScheme::teno || c.control.scheme==GasScheme::sharp) return false;
  // Data on x and z ports retain their Cartesian normal. A tilted y port
  // may be a wall, an extrapolation or use its exterior characteristic state.
  const auto supported=[](const GasPort& p) {
    return p.kind==GasPortKind::slip || p.kind==GasPortKind::no_slip ||
           p.kind==GasPortKind::extrapolate ||
           p.kind==GasPortKind::characteristic;
  };
  for(unsigned side:{2U,3U}) if(!supported(g.ports[side])) return false;
  for(const auto& p:c.patches) if(p.side/2==1 && !supported(p.port)) return false;
  auto& stations=c.channel.stations;
  for(std::size_t k=0;k<yyjson_arr_size(list);++k) {
    Real3 p;
    int ix{};
    if(!parse_real3(yyjson_arr_get(list,k),p) || !(p.z>p.y) ||
       !std::isfinite(p.z-p.y) || !mesh_plane(c.mesh,0,p.x,ix) ||
       (k?ix<=stations.back().index:ix!=0)) return false;
    stations.push_back({ix,p.x,p.y,p.z});
  }
  const auto& start=stations.front();
  const auto& end=stations.back();
  if(end.index!=n.x) return false;
  // Imposed y inlets use a Cartesian normal. A ramp elsewhere is allowed.
  for(const auto& box:c.solids) if(box.inlet_side/2==1) {
    for(std::size_t i=1;i<stations.size();++i) {
      const auto& left=stations[i-1];
      const auto& right=stations[i];
      if(left.index<box.upper.x && right.index>box.lower.x &&
         (left.lower!=right.lower || left.upper!=right.upper)) return false;
    }
  }
  const auto h0=start.upper-start.lower,h1=end.upper-end.lower;
  if(g.boundary[0]==GasBoundary::periodic && std::abs(h0-h1)>1.e-13*h0) return false;
  g.surface_budget=true;
  return true;
}

Real3 GasChannel::vertex(Int3 i) const noexcept {
  const auto lo=lower[i.x],hi=upper[i.x],t=eta[i.y];
  return {geometry->x().faces().data[i.x],t==1.?hi:lo+t*(hi-lo),
          geometry->z().faces().data[i.z]};
}

Real3 GasChannel::centre(Int3 i) const noexcept {
  const auto t=.5*(eta[i.y]+eta[i.y+1]);
  const auto lo=.5*(lower[i.x]+lower[i.x+1]),hi=.5*(upper[i.x]+upper[i.x+1]);
  return {geometry->x().centres().data[i.x],lo+t*(hi-lo),geometry->z().centres().data[i.z]};
}

Real3 GasChannel::face(Int3 i,unsigned side,double& area) const noexcept {
  const int delta=int(side%2);
  const auto& column=columns[i.x];
  const auto dx=geometry->x().widths().data[i.x],dz=geometry->z().widths().data[i.z];
  const auto dt=eta[i.y+1]-eta[i.y];
  auto p=centre(i);
  if(side<2) {
    area=dt*(delta?column.right:column.left)*dz;
    i.x+=delta;
    const auto edge=vertex(i);
    p.x=edge.x;
    p.y=.5*(edge.y+vertex({i.x,i.y+1,i.z}).y);
  } else if(side<4) {
    i.y+=delta;
    area=dx*std::hypot(1.,column.slope(eta[i.y]))*dz;
    p.y=.5*(vertex(i).y+vertex({i.x+1,i.y,i.z}).y);
  } else {
    area=dx*dt*.5*(column.left+column.right);
    p.z=geometry->z().faces().data[i.z+delta];
  }
  return p;
}

#ifndef HUNDUN_AMREX_RUNNER
namespace {
bool map_channel(GasRun& a) {
  auto& c=a.input.channel;
  const auto& geo=a.geometry;
  const auto x=geo.x().faces(),y=geo.y().faces();
  c.geometry=&geo;
  c.lower.resize(x.size);
  c.upper.resize(x.size);
  c.eta.resize(y.size);
  c.columns.resize(x.size-1);
  for(std::size_t j=0;j<y.size;++j)
    c.eta[j]=(y.data[j]-y.data[0])/(y.data[y.size-1]-y.data[0]);
  for(std::size_t k=1;k<c.stations.size();++k) {
    const auto l=c.stations[k-1],r=c.stations[k];
    const auto dx=x.data[r.index]-x.data[l.index];
    const auto low=(r.lower-l.lower)/dx,high=(r.upper-l.upper)/dx;
    if(!std::isfinite(low) || !std::isfinite(high)) return false;
    // Evaluate both endpoints from their input values. A straight wall
    // must have one slope on all its cells, even on a stretched grid.
    c.lower[l.index]=l.lower;
    c.upper[l.index]=l.upper;
    for(int i=l.index+1;i<=r.index;++i) {
      const double delta=x.data[i]-x.data[l.index];
      c.lower[i]=i==r.index?r.lower:l.lower+low*delta;
      c.upper[i]=i==r.index?r.upper:l.upper+high*delta;
      if(!(c.upper[i]>c.lower[i])) return false;
      c.columns[i-1]={c.upper[i-1]-c.lower[i-1],c.upper[i]-c.lower[i],low,high};
    }
  }
  const auto b=a.patch.begin,n=a.patch.cells;
  const auto widths=geo.x().widths().data;
  const int nx=int(c.columns.size());
  for(int i=0;i<nx;++i) {
    auto& col=c.columns[i];
    auto line=[&](int j) {
      if(j<0 || j>=nx) j=a.input.grid.boundary[0]==GasBoundary::periodic?(j<0?nx-1:0):i;
      const auto& other=c.columns[j];
      const double total=widths[i]+widths[j];
      return std::array<double,2>{(widths[i]*col.lower+widths[j]*other.lower)/total,
                                  (widths[i]*col.upper+widths[j]*other.upper)/total};
    };
    col.west=line(i-1);
    col.east=line(i+1);
  }
  // COAST axes round each vertex to binary32. A velocity tangent to the
  // declared segment then need not be tangent to the effective segment.
  // Accept either exact direction, rotate only the former at fixed speed.
  for(unsigned side:{2U,3U}) {
    if(side%2?b.y+n.y!=a.input.mesh.exact_cells.y:b.y!=0) continue;
    auto& ports=a.input.ports[side];
    const auto& base=a.input.grid.ports[side];
    for(std::size_t k=1;k<c.stations.size();++k) {
      const auto& l=c.stations[k-1];
      const auto& r=c.stations[k];
      const auto rise=side%2?r.upper-l.upper:r.lower-l.lower;
      const auto declared=rise/(r.x-l.x),s=c.columns[l.index].slope(side%2);
      for(int i=std::max(l.index,b.x);i<std::min(r.index,b.x+n.x);++i)
        for(int z=0;z<n.z;++z) {
          const auto j=std::size_t(z)*n.x+i-b.x;
          const auto& port=ports.empty()?base:ports[j];
          if(port.kind!=GasPortKind::no_slip) continue;
          const auto v=port.wall_velocity;
          const double eps=1.e-12*(std::abs(v.x)+std::abs(v.y));
          if(std::abs(v.y-s*v.x)<=eps) continue;
          if(a.input.mesh.axes_file.empty() || std::abs(v.y-declared*v.x)>eps) return false;
          if(ports.empty()) ports.assign(std::size_t(n.x)*n.z,base);
          const double u=std::copysign(std::hypot(v.x,v.y)/std::hypot(1.,s),v.x);
          ports[j].wall_velocity={u,s*u,v.z};
        }
    }
    if(!ports.empty()) a.input.grid.patches[side]={ports.data(),ports.size()};
  }
  a.input.grid.columns={c.columns.data()+b.x,std::size_t(n.x)};
  a.input.grid.eta={c.eta.data()+b.y,c.eta.size()-b.y};
  return true;
}
}  // namespace

Status gas_widths(GasRun& a) {
  auto& c=a.input;
  auto& grid=c.grid;
  const auto& geo=a.geometry;
  const auto b=a.patch.begin,n=a.patch.cells;
  const bool channel=!c.channel.stations.empty();
  if(channel && !map_channel(a)) return {StatusCode::invalid_case,882U};
  if(!channel && geo.kind()==GeometryKind::uniform) {
    grid.spacing={geo.x().uniform_width(),geo.y().uniform_width(),geo.z().uniform_width()};
    return {};
  }
  const auto x=geo.x().widths(),y=geo.y().widths(),z=geo.z().widths();
  auto minimum=[](Span<const double> s) {return *std::min_element(s.data,s.data+s.size);};
  grid.spacing={minimum(x),minimum(y),minimum(z)};
  c.widths.resize(std::size_t(n.x)*n.y*n.z);
  for(std::size_t i=0;i<c.widths.size();++i)
    c.widths[i]={x.data[b.x+i%n.x],y.data[b.y+i/n.x%n.y],z.data[b.z+i/n.x/n.y]};
  if(channel) {
    grid.spacing.y=c.channel.columns.front().left;
    for(std::size_t i=0;i<c.widths.size();++i) {
      const auto& column=grid.columns.data[i%n.x];
      const auto j=i/n.x%n.y;
      const auto dy=(grid.eta.data[j+1]-grid.eta.data[j])*.5*(column.left+column.right);
      grid.spacing.y=std::min(grid.spacing.y,dy);
      c.widths[i].y=dy;
    }
  }
  grid.widths={c.widths.data(),c.widths.size()};
  return {};
}

Status sync_gas_widths(GasRun& a) {
  auto& c=a.input;
  auto status=output_collective_stage(a.comm,[&]() -> Status {
    c.widths.resize(a.exchange.storage());
    c.grid.widths={c.widths.data(),c.widths.size()};
    return {};
  });
  if(!status) return status;
  return a.exchange.widths(c.widths.data());
}

#endif
}  // namespace hundun::detail
