// SPDX-License-Identifier: Apache-2.0
#include "io_deck_detail.hpp"
#include "app_identity_detail.hpp"
#include "io_case_json_detail.hpp"
#include "mesh_mask_detail.hpp"
#include "mesh_plane_detail.hpp"

#include <deque>
#include <stdexcept>

namespace hundun::detail::combustor {
namespace {
using namespace case_input;
using Marker=std::string;
using Value=yyjson_val*;

void check(bool ok,const char* message) {
  if(!ok) throw std::invalid_argument(message);
}

Int3 corner(Value box,const char* key,const CartesianMeshSpec& mesh) {
  Int3 q;
  Real3 p;
  check(parse_real3(yyjson_obj_get(box,key),p) &&
        mesh_plane(mesh,0,p.x,q.x) && mesh_plane(mesh,1,p.y,q.y) && mesh_plane(mesh,2,p.z,q.z),
        "solid edges must lie on grid faces");
  return q;
}

Marker cells(const Path& root,Value domain,const CartesianMeshSpec& mesh) {
  const auto n=mesh.exact_cells;
  const auto size=marker_size(n);
  check(size>0,"fluid marker exceeds the cell budget");
  Marker mask(size,1);
  if(object_has_exact_keys(domain,{"type","file"}) ||
     object_has_exact_keys(domain,{"type","file","subcells"})) {
    const auto name=string_value(domain,"file");
    check(name && !name->empty() && name->find('\0')==std::string_view::npos,
          "missing fluid marker file");
    std::ifstream in(root/Path(*name),std::ios::binary);
    check(in.read(mask.data(),std::streamsize(size)) && in.peek()==EOF && valid_marker(n,mask),
          "expected one byte per cell with solid=0, fluid=1 and x fastest");
  } else {
    auto* boxes=yyjson_obj_get(domain,"boxes");
    check(object_has_exact_keys(domain,{"type","boxes"}) && yyjson_is_arr(boxes) &&
          yyjson_arr_size(boxes)>0,"use a fluid marker file or a list of solid boxes");
    for(std::size_t i=0;i<yyjson_arr_size(boxes);++i) {
      auto* box=yyjson_arr_get(boxes,i);
      check(object_has_exact_keys(box,{"lo_m","hi_m"}),"expected lo_m and hi_m in solid box");
      const auto lo=corner(box,"lo_m",mesh),hi=corner(box,"hi_m",mesh);
      check(lo.x<hi.x && lo.y<hi.y && lo.z<hi.z,"empty solid box");
      for(int z=lo.z;z<hi.z;++z)
        for(int y=lo.y;y<hi.y;++y)
          std::fill_n(mask.begin()+marker_index(n,lo.x,y,z),hi.x-lo.x,0);
    }
  }
  return mask;
}

// Port support is the intersection of the exterior plane with actual
// fluid. An internal mask may extend to the inlet or the outlet.
void openings(const Setup& s,const Marker& mask) {
  const auto n=s.cells;
  const int count[]{n.x,n.y,n.z};
  for(unsigned side=0;side<6;++side) {
    const auto kind=s.faces[side].kind;
    if(kind==Port::slip || (kind==Port::no_slip && !s.faces[side].perforated)) continue;
    const auto d=side/2,u=d==0?1U:0U,v=d==2?1U:2U;
    const int plane=side%2?count[d]-1:0;
    auto active=[&](int k,int i,int j) {
      return mask[d==0?marker_index(n,k,i,j):
                  d==1?marker_index(n,i,k,j):marker_index(n,i,j,k)]!=0;
    };
    if(kind==Port::periodic) {
      if(side%2) continue;
      for(int j=0;j<count[v];++j) for(int i=0;i<count[u];++i)
        check(active(0,i,j)==active(count[d]-1,i,j),"unmatched fluid masks on periodic planes");
      continue;
    }
    const auto any_fluid=[&](std::array<int,4> box) {
      for(int j=box[1];j<box[3];++j)
        for(int i=box[0];i<box[2];++i)
          if(active(plane,i,j)) return true;
      return false;
    };
    check(any_fluid({0,0,count[u],count[v]}),"an inlet or outlet has no exposed faces");
    for(const auto& p:s.patches) if(p.face==side && p.rows.empty())
      check(any_fluid(p.window),"an inlet patch is entirely covered by solid cells");
  }
}

std::size_t connected(const Setup& s,Marker& mask) {
  const auto n=s.cells;
  const bool px=s.faces[0].kind==Port::periodic,py=s.faces[2].kind==Port::periodic,
             pz=s.faces[4].kind==Port::periodic;
  // A wall-bounded cavity with no face connection must not acquire the
  // pressure reference or boundary conditions of the open component.
  std::deque<std::uint32_t> queue;
  auto visit=[&](std::uint32_t i) {
    if(mask[i]==1) {
      queue.push_back(i);
      mask[i]=2;
    }
  };
  const auto plane=std::uint32_t(n.x)*n.y;
  std::size_t count=0;
  const auto first=mask.find(char(1));
  check(first!=Marker::npos,"empty flow domain");
  visit(std::uint32_t(first));
  while(!queue.empty()) {
    ++count;
    const auto i=queue.front();
    queue.pop_front();
    const auto x=i%std::uint32_t(n.x),y=i%plane/n.x;
    if(x) visit(i-1);
    else if(px) visit(i+n.x-1);
    if(x+1<std::uint32_t(n.x)) visit(i+1);
    else if(px) visit(i+1-n.x);
    if(y) visit(i-n.x);
    else if(py) visit(i+plane-n.x);
    if(y+1<std::uint32_t(n.y)) visit(i+n.x);
    else if(py) visit(i+n.x-plane);
    if(i>=plane) visit(i-plane);
    else if(pz) visit(i+std::uint32_t(mask.size())-plane);
    if(i+plane<mask.size()) visit(i+plane);
    else if(pz) visit(i+plane-std::uint32_t(mask.size()));
  }
  check(count<mask.size() || !s.hierarchy.subcells.mixed.empty(),"no solid cells in the marker");
  check(std::find(mask.begin(),mask.end(),1)==mask.end(),"disconnected fluid cavity in marker");
  std::replace(mask.begin(),mask.end(),char(2),char(1));
  return count;
}
}  // namespace

void prepare_obstacles(yyjson_val* spec,yyjson_val* walls,yyjson_val* inlets,
                       const Path& root,const Path& stage,
                       const CartesianMeshSpec& mesh,Setup& s) {
  check(string_value(spec,"type")=="no_slip","internal walls must be no_slip");
  auto marker=cells(root,spec,mesh);
  if(!s.hierarchy.subcell_digest.empty()) {
    std::ifstream in(stage/"subcells.d",std::ios::binary);
    const std::string text{std::istreambuf_iterator<char>(in),{}};
    check(!in.bad() && s.hierarchy.subcells.read(text,s.cells,marker),
          "invalid subcells or mixed parent outside the interior fluid support");
  }
  openings(s,marker);
  prepare_inlets(mesh,s,{marker.data(),marker.size()});
  s.fluid_cells=connected(s,marker);
  if(inlets) prepare_internal_inlets(inlets,root,stage,mesh,marker,s);
  if(walls) prepare_walls(walls,root,stage,mesh,marker,s);
  RuntimeSha256Digest digest{};
  if(!runtime_sha256_bytes({reinterpret_cast<const std::uint8_t*>(marker.data()),marker.size()},digest))
    throw std::runtime_error("cannot fingerprint fluid marker");
  s.marker_digest=digest.data();
  auto out=file(stage/"fluid.d");
  out.write(marker.data(),std::streamsize(marker.size()));
  out.close();
}
}  // namespace hundun::detail::combustor
