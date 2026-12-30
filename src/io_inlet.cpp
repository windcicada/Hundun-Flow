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
  Real3 corner(Int3 c) const { return {point(0,c.x),point(1,c.y),point(2,c.z)}; }

  double volume(Int3 lo,Int3 hi) const {
    if(fluid.empty()) return (point(0,hi.x)-point(0,lo.x))*(point(1,hi.y)-point(1,lo.y))*
                              (point(2,hi.z)-point(2,lo.z));
    long double sum{};
    for(int z=lo.z;z<hi.z;++z) for(int y=lo.y;y<hi.y;++y) {
      const double area=(point(2,z+1)-point(2,z))*(point(1,y+1)-point(1,y));
      for(int x=lo.x;x<hi.x;++x) if(fluid[marker_index(mesh.exact_cells,x,y,z)])
        sum+=area*(point(0,x+1)-point(0,x));
    }
    return double(sum);
  }

  struct Opening { double area; std::uint64_t faces; };

  bool wet(int i,int j) const {
    if(fluid.empty()) return true;
    const int layer=side%2?n[d]-1:0;
    const Int3 cell=d==0?Int3{layer,i,j}:d==1?Int3{i,layer,j}:Int3{i,j,layer};
    return fluid[marker_index(mesh.exact_cells,cell.x,cell.y,cell.z)]!=0;
  }

  Opening opening(const Window& w) const {
    if(fluid.empty()) return {(point(u,w[2])-point(u,w[0]))*(point(v,w[3])-point(v,w[1])),
                              std::uint64_t(w[2]-w[0])*std::uint64_t(w[3]-w[1])};
    long double sum=0.;
    std::uint64_t faces=0;
    for(int j=w[1];j<w[3];++j) {
      const double dv=point(v,j+1)-point(v,j);
      for(int i=w[0];i<w[2];++i) {
        if(wet(i,j)) {
          sum+=(point(u,i+1)-point(u,i))*dv;
          ++faces;
        }
      }
    }
    return {static_cast<double>(sum),faces};
  }

  double area(const Window& w) const { return opening(w).area; }

  Opening patch_opening(const InletPatch& p) const {
    if(p.rows.empty()) return opening(p.window);
    long double sum=0.;
    std::uint64_t faces=0;
    for(const auto& [j,lo,hi]:p.rows) {
      const auto part=opening({lo,j,hi,j+1});
      if(part.faces!=std::uint64_t(hi-lo))
        throw std::invalid_argument("inlet rows must name exposed faces only");
      sum+=part.area;
      faces+=part.faces;
    }
    return {double(sum),faces};
  }

  void row_remainder(Setup& s) const {
    InletRows spans;
    for(const auto& p:s.patches) if(p.face==side)
      spans.insert(spans.end(),p.rows.begin(),p.rows.end());
    std::sort(spans.begin(),spans.end());
    InletPatch background;
    long double wall_area=0.;
    const bool wall=s.faces[side].perforated;
    auto it=spans.begin();
    for(int j=0;j<n[v];++j) {
      int i=0;
      auto gap=[&](int end) {
        if(i>=end) return;
        if(wall) {wall_area+=area({i,j,end,j+1});return;}
        while(i<end) {
          while(i<end && !wet(i,j)) ++i;
          const int begin=i;
          while(i<end && wet(i,j)) ++i;
          if(begin<i) background.rows.push_back({j,begin,i});
        }
      };
      while(it!=spans.end() && (*it)[0]==j) {
        gap((*it)[1]);
        i=(*it)[2];
        ++it;
      }
      gap(n[u]);
    }
    if(wall) {s.faces[side].wall_area_m2=double(wall_area);return;}
    if(background.rows.empty()) throw std::invalid_argument("no open area for parent mass flow");
    if(s.patches.size()>=256) throw std::invalid_argument("too many inlet regions");
    background.face=side;
    background.remainder=true;
    background.state=s.faces[side].state;
    s.patches.push_back(std::move(background));
  }

  // Integrate uncovered wet strips directly. A metered stream needs
  // disjoint windows there; a stationary wall needs only the area.
  void remainder(Setup& s) const {
    for(const auto& p:s.patches)
      if(p.face==side && !p.rows.empty()) return row_remainder(s);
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
    long double wall_area=0.;
    for(std::size_t k=1;k<cuts.size();++k) {
      const int j=cuts[k-1], end=cuts[k];
      int i=0;
      auto gap=[&](int finish) {
        if(i>=finish) return;
        Window w{i,j,finish,end};
        const double wet=area(w);
        if(wet<=0.) return;
        if(s.faces[side].perforated) {wall_area+=wet;return;}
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
    if(s.faces[side].perforated) {
      s.faces[side].wall_area_m2=double(wall_area);
      return;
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
  const Plane base(mesh,fluid,0);
  auto gas_volume=[&](Int3 lo,Int3 hi) {
    const double v=base.volume(lo,hi);
    const auto& children=s.hierarchy.subcells;
    if(children.mixed.empty()) return v;
    const auto a=base.corner({}),b=base.corner({1,1,1});
    return v-children.missing(lo,hi)*(b.x-a.x)*(b.y-a.y)*(b.z-a.z);
  };
  s.startup.volume_m3=gas_volume({},mesh.exact_cells);
  for(auto& r:s.regions) {
    r.volume_m3=gas_volume(r.lower,r.upper);
    if(!(r.volume_m3>0.)) throw std::invalid_argument("no fluid in initial region");
    r.lo_m=base.corner(r.lower);
    r.hi_m=base.corner(r.upper);
  }
  for(unsigned f=0;f<6;++f) {
    const bool wall=s.faces[f].perforated;
    auto& parent=s.faces[f].state.supply;
    for(const auto& p:s.patches)
      if(p.face==f && p.state.supply.has_value()!=(wall || parent.has_value()))
        throw std::invalid_argument("use one inlet condition type per side");
    if(!wall && s.faces[f].kind!=Port::pressure_outlet && s.faces[f].kind!=Port::inlet) continue;
    const Plane plane(mesh,fluid,f);
    const auto total_open=plane.opening({0,0,plane.n[plane.u],plane.n[plane.v]});
    s.faces[f].open_area_m2=total_open.area;
    for(auto& r:s.regions) {
      const int lo[]{r.lower.x,r.lower.y,r.lower.z},hi[]{r.upper.x,r.upper.y,r.upper.z};
      if(f%2?hi[plane.d]==plane.n[plane.d]:lo[plane.d]==0)
        r.opening_m2[f]=plane.area({lo[plane.u],lo[plane.v],hi[plane.u],hi[plane.v]});
    }
    if(!parent && !wall) {
      // Windows are disjoint. Count exposed faces exactly, even if a
      // nonuniform grid leaves a very small area on the background.
      std::uint64_t covered=0;
      for(auto& p:s.patches) if(p.face==f) {
        const auto patch=plane.patch_opening(p);
        p.open_area_m2=patch.area;
        covered+=patch.faces;
      }
      if(s.faces[f].kind==Port::inlet)
        s.faces[f].background_active=covered<total_open.faces;
      continue;
    }
    plane.remainder(s);
    struct Group { double rate{},area{}; std::string split; };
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
      if(group.rate>0. && (group.rate!=rate || group.split!=p.state.supply->split_from))
        throw std::invalid_argument("inconsistent metering in one inlet zone");
      group.rate=rate;
      group.split=p.state.supply->split_from;
      p.open_area_m2=plane.patch_opening(p).area;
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
    if(parent) {
      parent->flux_kg_m2_s=groups.at(0).rate/groups.at(0).area;
      parent->rate_kg_s=total;
    }
  }
}

void check_split_rates(const Setup& s) {
  // The parent carries a side total. Count only its disjoint open
  // windows, including any that were generated by Plane::remainder.
  for(const auto& [key,mix]:s.premixes) if(mix.split_kg_s>0.) {
    double fuel=0., oxidizer=0.;
    for(const auto& p:s.patches) {
      const auto& supply=p.state.supply;
      if(!supply || supply->split_from!=key) continue;
      (p.state.stream==mix.fuel?fuel:oxidizer)+=supply->rate_kg_s;
    }
    if(std::abs(fuel-mix.fuel_kg_s())>1.e-12*mix.fuel_kg_s() ||
       std::abs(oxidizer-mix.oxidizer_kg_s())>1.e-12*mix.oxidizer_kg_s())
      throw std::invalid_argument("fuel and oxidizer shares must each sum to one in "+key);
  }
}

}  // namespace hundun::detail::combustor
