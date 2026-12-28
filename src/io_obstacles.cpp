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
  if(object_has_exact_keys(domain,{"type","file"})) {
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

// This initial common geometry describes internal obstacles. The complete
// exterior fluid layer preserves every declared port and periodic connection.
std::size_t connected(Int3 n,Marker& mask) {
  for(int z=0;z<n.z;++z) for(int y=0;y<n.y;++y) {
    const bool rim=z==0 || z==n.z-1 || y==0 || y==n.y-1;
    const auto start=marker_index(n,0,y,z);
    if(rim) check(std::find(mask.begin()+start,mask.begin()+start+n.x,0)==mask.begin()+start+n.x,
                  "internal obstacles must leave the outer grid layer open");
    else check(mask[start] && mask[start+n.x-1],"internal obstacles touch the outer grid layer");
  }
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
  visit(0);
  while(!queue.empty()) {
    ++count;
    const auto i=queue.front();
    queue.pop_front();
    const auto x=i%std::uint32_t(n.x),y=i%plane/n.x;
    if(x) visit(i-1);
    if(x+1<std::uint32_t(n.x)) visit(i+1);
    if(y) visit(i-n.x);
    if(y+1<std::uint32_t(n.y)) visit(i+n.x);
    if(i>=plane) visit(i-plane);
    if(i+plane<mask.size()) visit(i+plane);
  }
  check(count<mask.size(),"no solid cells in the marker");
  check(std::find(mask.begin(),mask.end(),1)==mask.end(),"disconnected fluid cavity in marker");
  std::replace(mask.begin(),mask.end(),char(2),char(1));
  return count;
}
}  // namespace

void prepare_obstacles(yyjson_val* spec,const Path& root,const Path& stage,
                       const CartesianMeshSpec& mesh,Setup& s) {
  check(string_value(spec,"type")=="no_slip","internal walls must be adiabatic no_slip");
  auto marker=cells(root,spec,mesh);
  s.fluid_cells=connected(mesh.exact_cells,marker);
  RuntimeSha256Digest digest{};
  if(!runtime_sha256_bytes({reinterpret_cast<const std::uint8_t*>(marker.data()),marker.size()},digest))
    throw std::runtime_error("cannot fingerprint fluid marker");
  s.marker_digest=digest.data();
  auto out=file(stage/"fluid.d");
  out.write(marker.data(),std::streamsize(marker.size()));
  out.close();
}
}  // namespace hundun::detail::combustor
