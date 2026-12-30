// SPDX-License-Identifier: Apache-2.0
#include "bc_solid_detail.hpp"
#include "mesh_mask_detail.hpp"

#include <cmath>
#include <limits>
#include <locale>
#include <sstream>
#include <string>

namespace hundun::detail {
namespace {

double width(const CartesianMeshSpec& m, unsigned axis, int cell) {
  if (m.kind == GeometryKind::runtime_axes_v1) {
    const auto& x = m.runtime_faces[axis];
    return x.at(cell+1) - x.at(cell);
  }
  const auto n = m.exact_cells;
  if (axis == 0) return (m.upper.x - m.lower.x) / n.x;
  if (axis == 1) return (m.upper.y - m.lower.y) / n.y;
  return (m.upper.z - m.lower.z) / n.z;
}

}  // namespace

double wet_area(const CartesianMeshSpec& m,std::uint32_t key) {
  const auto cell=marker_cell(m.exact_cells,key/6);
  const int index[]{cell.x,cell.y,cell.z};
  const unsigned d=key%6/2, u=(d+1)%3, v=(d+2)%3;
  return width(m,u,index[u])*width(m,v,index[v]);
}

// The file references the same one-based patch ids as the port budget.
// Validate it before decomposition. At run time a rank can reopen just
// the sealed sparse table without allocating another global cell mask.
bool inlet_links(std::string_view input,const CartesianMeshSpec& mesh,
                 const std::vector<unsigned>& sides,std::vector<WallFace>& out,
                 std::string_view mask,const WallMap* walls) {
  const auto n=mesh.exact_cells;
  if(input.empty() || input.size()>kMaxReferencedFileBytes || !marker_size(n) ||
     (!mask.empty() && mask.size()!=marker_size(n))) return false;
  std::istringstream in{std::string(input)};
  in.imbue(std::locale::classic());
  std::string tag;
  std::size_t count{};
  if(!(in>>tag>>count) || tag!="HUNDUN_INLETS_1" || !count ||
     count>6*marker_size(n) || count>input.size()/4) return false;
  std::vector<bool> found(sides.size());
  std::vector<WallFace> links;
  links.reserve(count);
  for(std::size_t j=0;j<count;++j) {
    std::uint32_t key{},slot{};
    std::size_t solid{};
    if(!(in>>key>>slot) || !slot || slot>sides.size() || sides[slot-1]!=key%6 ||
       (j && key<=links.back().key) || !solid_neighbor(n,key/6,key%6,solid) ||
       (!mask.empty() && (mask[key/6]!=1 || mask[solid]!=0)) ||
       (walls && walls->find(key/6,key%6))) return false;
    found[slot-1]=true;
    links.push_back({key,slot-1});
  }
  in>>std::ws;
  if(!in.eof()) return false;
  for(std::size_t j=0;j<sides.size();++j)
    if(found[j]!=(sides[j]<6)) return false;
  out=std::move(links);
  return true;
}

bool WallMap::read(std::string_view input, std::string_view mask, const CartesianMeshSpec& mesh,
                   double minimum, double maximum, Int3 begin, Int3 cells) {
  const auto n = mesh.exact_cells;
  if (input.empty() || input.size() > kMaxReferencedFileBytes ||
      mask.size() != marker_size(n) || !marker_size(cells) ||
      begin.x < 0 || begin.y < 0 || begin.z < 0 ||
      begin.x > n.x - cells.x || begin.y > n.y - cells.y || begin.z > n.z - cells.z)
    return false;
  std::istringstream in{std::string(input)};
  in.imbue(std::locale::classic());
  std::string tag;
  std::size_t groups{}, count{};
  if (!(in >> tag >> groups >> count) || tag != "HUNDUN_WALLS_1" || !groups ||
      groups > count || count > 6 * mask.size() || count > input.size()/4)
    return false;
  WallMap map;
  for (std::size_t i=0; i<groups; ++i) {
    std::int64_t zone{};
    double t{};
    if (!(in >> zone >> t) || zone <= 0 || zone > INT32_MAX ||
        (i && zone <= map.zones.back().id) ||
        !std::isfinite(t) || t < minimum || t > maximum || t <= 0.)
      return false;
    map.zones.push_back({std::uint32_t(zone), t});
  }
  // The geometry and labels are validated globally before local indexing.
  // Omitting a face is the only way to leave it adiabatic.
  std::vector<bool> represented(groups);
  std::uint32_t prev{};
  for (std::size_t i=0; i<count; ++i) {
    std::uint32_t key{}, slot{};
    if (!(in >> key >> slot) || (i && key <= prev) || key/6 >= mask.size() ||
        slot >= groups || mask[key/6] != 1) return false;
    prev=key;
    const std::size_t cell=key/6;
    std::size_t solid{};
    if (!solid_neighbor(n,cell,key%6,solid) || mask[solid]!=0) return false;
    represented[slot]=true;
    const auto pos=marker_cell(n,cell);
    const int x=pos.x-begin.x, y=pos.y-begin.y, z=pos.z-begin.z;
    if (x<0 || x>=cells.x || y<0 || y>=cells.y || z<0 || z>=cells.z) continue;
    const double area=wet_area(mesh,key);
    if (!std::isfinite(area) || !(area>0.)) return false;
    auto& row=map.zones[slot];
    ++row.faces;
    row.area_m2+=area;
    map.faces.push_back({std::uint32_t(6*marker_index(cells,x,y,z)+key%6),slot});
  }
  in >> std::ws;
  if (!in.eof() || std::find(represented.begin(),represented.end(),false)!=represented.end())
    return false;
  *this=std::move(map);
  return true;
}

}  // namespace hundun::detail
