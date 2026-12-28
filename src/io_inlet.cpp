// SPDX-License-Identifier: Apache-2.0
#include "io_combustor_detail.hpp"
#include "mesh_mask_detail.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace hundun::detail::combustor {
namespace {
using Window=std::array<std::int32_t,4>;

// A rate applies to exposed physical faces, independent of MPI cuts or
// the number of rectangles used to describe an inlet.
struct Plane {
  const CartesianMeshSpec& mesh;
  std::string_view fluid;
  unsigned side, d, u, v;
  int n[3];

  Plane(const CartesianMeshSpec& m,std::string_view mask,unsigned f)
     : mesh(m),fluid(mask),side(f),d(f/2),u(d==0?1:0),v(d==2?1:2),
       n{m.exact_cells.x,m.exact_cells.y,m.exact_cells.z} {}

  double point(unsigned axis,int i) const {
    if(mesh.kind==GeometryKind::runtime_axes_v1) return mesh.runtime_faces[axis][i];
    const auto a=[axis](Real3 x) {return axis==0?x.x:axis==1?x.y:x.z;};
    if(i==n[axis]) return a(mesh.upper);
    return a(mesh.lower)+(a(mesh.upper)-a(mesh.lower))*(double(i)/n[axis]);
  }

  // The material inventory and exposed ports must see the same binary
  // marker and the same rounded grid planes used by the native readers.
  double volume() const {
    if(fluid.empty()) return (point(0,n[0])-point(0,0))*(point(1,n[1])-point(1,0))*
                              (point(2,n[2])-point(2,0));
    long double sum{};
    for(int z=0;z<n[2];++z) for(int y=0;y<n[1];++y) {
      const double area=(point(2,z+1)-point(2,z))*(point(1,y+1)-point(1,y));
      for(int x=0;x<n[0];++x) if(fluid[marker_index(mesh.exact_cells,x,y,z)])
        sum+=area*(point(0,x+1)-point(0,x));
    }
    return double(sum);
  }

  double area(const Window& w) const {
    if(fluid.empty()) return (point(u,w[2])-point(u,w[0]))*(point(v,w[3])-point(v,w[1]));
    const int layer=side%2?n[d]-1:0;
    long double sum=0.;
    for(int j=w[1];j<w[3];++j) {
      const double dv=point(v,j+1)-point(v,j);
      for(int i=w[0];i<w[2];++i) {
        const Int3 cell=d==0?Int3{layer,i,j}:d==1?Int3{i,layer,j}:Int3{i,j,layer};
        if(fluid[marker_index(mesh.exact_cells,cell.x,cell.y,cell.z)])
          sum+=(point(u,i+1)-point(u,i))*dv;
      }
    }
    return static_cast<double>(sum);
  }

  // Complete the default stream with disjoint windows. The pressure
  // constraint then covers every open face exactly once, including the
  // part outside explicitly labelled inlet zones.
  void remainder(Setup& s) const {
    std::vector<Window> used;
    std::vector<int> cuts{0,n[v]};
    for(const auto& p:s.patches) if(p.face==side) {
      used.push_back(p.window);
      cuts.push_back(p.window[1]);
      cuts.push_back(p.window[3]);
    }
    std::sort(used.begin(),used.end());
    std::sort(cuts.begin(),cuts.end());
    cuts.erase(std::unique(cuts.begin(),cuts.end()),cuts.end());
    std::vector<Window> extra;
    for(std::size_t k=1;k<cuts.size();++k) {
      const int j=cuts[k-1], end=cuts[k];
      int i=0;
      auto gap=[&](int finish) {
        if(i>=finish) return;
        Window w{i,j,finish,end};
        if(area(w)<=0.) return;
        for(auto& prior:extra)
          if(prior[0]==i && prior[2]==finish && prior[3]==j) {
            prior[3]=end;
            return;
          }
        if(s.patches.size()+extra.size()>=256)
          throw std::invalid_argument("too many inlet windows after mass-flow partitioning");
        extra.push_back(w);
      };
      for(auto w:used) if(w[1]<=j && w[3]>j) {
        gap(w[0]);
        i=w[2];
      }
      gap(n[u]);
    }
    if(extra.empty()) throw std::invalid_argument("no open area for parent mass flow");
    for(const auto& w:extra) {
      InletPatch p;
      p.face=side;
      p.lower={point(u,w[0]),point(v,w[1])};
      p.upper={point(u,w[2]),point(v,w[3])};
      p.window=w;
      p.state=s.faces[side].state;
      p.remainder=true;
      s.patches.push_back(std::move(p));
    }
  }
};

}  // namespace

void prepare_inlets(const CartesianMeshSpec& mesh,Setup& s,std::string_view fluid) {
  s.startup.volume_m3=Plane(mesh,fluid,0).volume();
  for(unsigned f=0;f<6;++f) {
    auto& parent=s.faces[f].state.supply;
    for(const auto& p:s.patches)
      if(p.face==f && p.state.supply.has_value()!=parent.has_value())
        throw std::invalid_argument("use one inlet condition type per side");
    if(s.faces[f].kind!=Port::pressure_outlet && s.faces[f].kind!=Port::inlet) continue;
    const Plane plane(mesh,fluid,f);
    s.faces[f].open_area_m2=plane.area({0,0,plane.n[plane.u],plane.n[plane.v]});
    if(!parent) {
      for(auto& p:s.patches) if(p.face==f) p.open_area_m2=plane.area(p.window);
      continue;
    }
    plane.remainder(s);
    struct Group { double rate{},area{}; };
    // Negative keys denote independent manual windows. Zero is the
    // parent stream and positive keys denote user-specified zones.
    std::map<int,Group> groups;
    auto key=[](const InletPatch& p,int index) {
      return p.remainder ? 0 : p.zone ? int(p.zone) : -index-1;
    };
    for(std::size_t i=0;i<s.patches.size();++i) {
      auto& p=s.patches[i];
      if(p.face!=f) continue;
      auto& group=groups[key(p,int(i))];
      const auto rate=p.state.supply->rate_kg_s;
      if(group.rate>0. && group.rate!=rate)
        throw std::invalid_argument("inconsistent total flows in one inlet zone");
      group.rate=rate;
      p.open_area_m2=plane.area(p.window);
      if(!(p.open_area_m2>0.)) throw std::invalid_argument("empty mass flow inlet");
      group.area+=p.open_area_m2;
    }
    double total=0.;
    for(std::size_t i=0;i<s.patches.size();++i) {
      auto& p=s.patches[i];
      if(p.face!=f) continue;
      const auto& group=groups.at(key(p,int(i)));
      auto& supply=*p.state.supply;
      supply.flux_kg_m2_s=group.rate/group.area;
      supply.rate_kg_s=supply.flux_kg_m2_s*p.open_area_m2;
      if(!(supply.rate_kg_s>0.) || !std::isfinite(supply.rate_kg_s))
        throw std::invalid_argument("invalid mass flow target");
      total+=supply.rate_kg_s;
    }
    parent->flux_kg_m2_s=groups.at(0).rate/groups.at(0).area;
    parent->rate_kg_s=total;
  }
}

}  // namespace hundun::detail::combustor
