// SPDX-License-Identifier: Apache-2.0
#include "bc_markers_detail.hpp"

#include <map>
#include <set>

namespace hundun::detail::metric {

void Selection::bind(MPI_Comm comm,const Block& b,const std::vector<Zone>& zones,
                     const BlockWalls& walls) {
  std::map<int,int> lookup;
  std::set<std::string> names;
  int id=0;
  for (const auto& z:zones) {
    if (z.markers.empty() || z.name.empty() || !names.insert(z.name).second ||
        (z.layers!=1 && z.layers!=2) || !std::isfinite(z.kg_s) || z.kg_s<0. ||
        (z.port.kind==GasPortKind::mass_flux_inlet)!=(z.kg_s>0.) ||
        ((z.normal || z.rotation) && !(z.kg_s>0.)) || (z.normal && z.rotation))
      throw std::invalid_argument("invalid marker zone "+z.name);
    for (int code:z.markers)
      if (code==-100 || !lookup.emplace(code,id).second)
        throw std::invalid_argument("repeated or nonphysical marker in "+z.name);
    ++id;
  }
  materials.clear();
  for(const auto& w:walls.zones) {
    if(!names.insert(w.name).second) throw std::invalid_argument("duplicate wall "+w.name);
    for(int code:w.markers)
      if(!code || code==-100 || !lookup.emplace(code,id).second)
        throw std::invalid_argument("duplicate or reserved wall marker in "+w.name);
    materials.push_back(w.value);
    ++id;
  }
  materials.push_back(walls.remainder);
  rows.assign(b.node.size(),-1);
  faces.clear();
  active.clear();
  totals.assign(zones.size(),{});
  std::vector<double> count(5*std::size_t(id));
  auto assign=[&](int p,int side,int ref) {
    if (rows[p]<0) {
      rows[p]=int(faces.size());
      faces.emplace_back().fill(-1);
    }
    faces[rows[p]][side]=ref;
  };
  auto select=[&](int p,int side,int marker) {
    const auto it=lookup.find(marker);
    if (it==lookup.end()) return;
    const int index=it->second;
    auto* r=count.data()+5*index;
    ++r[0];
    if(std::size_t(index)>=zones.size()) {
      Face f;
      if(!b.face(p,side,f)) { ++r[4]; return; }
      const int wall=index-int(zones.size());
      assign(p,side,-2-wall);
      ++r[1];
      r[2]+=std::sqrt(dot(f.area,f.area));
      return;
    }
    const auto& z=zones[index];
    if (z.layers==2 && !b.wet[p-b.step(side)]) return;
    Face f;
    if (!b.face(p,side,f)) { ++r[4]; return; }
    const auto area=std::sqrt(dot(f.area,f.area));
    const auto& port=z.port;
    auto direction=port.direction;
    if (z.kg_s>0.) {
      if (z.normal || z.rotation) {
        const auto a=f.area;
        const Real3 inward{-a.x/area,-a.y/area,-a.z/area};
        direction=inward;
        if (z.rotation && z.rotation->tangential_to_normal!=0.) {
          const auto& s=*z.rotation;
          if (!swirl_direction(inward,s.axis,difference(f.centre,s.center_m),
                               s.tangential_to_normal/s.radius_m,direction)) ++r[4];
        }
      }
      if (!(dot(direction,f.area)<0.)) ++r[4];
    } else {
      const auto v=port.reference.velocity;
      const double inward=-dot(v,f.area);
      const bool rest=v.x==0. && v.y==0. && v.z==0.;
      const bool ambient=port.kind==GasPortKind::pressure_outlet ||
          (port.kind==GasPortKind::characteristic && z.response==OutletResponse::characteristic);
      if (!(inward>0.) && !(rest && ambient)) ++r[4];
      r[3]+=inward*port.reference.density;
    }
    ++r[1];
    r[2]+=area;
    assign(p,side,int(active.size()));
    active.push_back({index,direction});
  };
  b.each([&](int p,int,int,int) {
    if (!b.wet[p]) return;
    for (int side=0;side<6;++side) {
      const int q=p+b.step(side);
      if (b.site[q]==Site::exterior) select(p,side,b.tag[q]);
    }
  });
  for (const auto& f:b.internal) select(f.cell,f.side,f.marker);
  if (!count.empty()) MPI_Allreduce(MPI_IN_PLACE,count.data(),int(count.size()),MPI_DOUBLE,MPI_SUM,comm);
  for (std::size_t i=0;i<zones.size();++i) {
    const auto* r=count.data()+5*i;
    const auto& z=zones[i];
    if (!r[1] || !(r[2]>0.) || !std::isfinite(r[2]) || r[4] || !std::isfinite(r[3]) ||
        !std::isfinite(z.kg_s/r[2]))
      throw std::invalid_argument("empty, reversed or invalid wet opening "+z.name);
    totals[i]={std::uint64_t(r[0]),std::uint64_t(r[1]),r[2],z.kg_s>0. ? z.kg_s : r[3]};
  }
  for(std::size_t i=0;i<walls.zones.size();++i) {
    const auto* r=count.data()+5*(zones.size()+i);
    if(!r[1] || !(r[2]>0.) || !std::isfinite(r[2]) || r[4])
      throw std::invalid_argument("empty or invalid wall "+walls.zones[i].name);
  }
}

}  // namespace hundun::detail::metric
