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
  const int dims[]{n.x,n.y,n.z};
  const std::size_t stride[]{1, std::size_t(n.x), std::size_t(n.x)*n.y};
  std::vector<bool> represented(groups);
  std::uint32_t prev{};
  for (std::size_t i=0; i<count; ++i) {
    std::uint32_t key{}, slot{};
    if (!(in >> key >> slot) || (i && key <= prev) || key/6 >= mask.size() ||
        slot >= groups || mask[key/6] != 1) return false;
    prev=key;
    const std::size_t cell=key/6;
    const unsigned d=(key%6)/2;
    const int index[]{int(cell%n.x), int(cell/n.x%n.y), int(cell/stride[2])};
    if (key%2 ? index[d]+1 >= dims[d] : index[d] == 0) return false;
    if (mask[key%2 ? cell+stride[d] : cell-stride[d]] != 0) return false;
    represented[slot]=true;
    const int x=index[0]-begin.x, y=index[1]-begin.y, z=index[2]-begin.z;
    if (x<0 || x>=cells.x || y<0 || y>=cells.y || z<0 || z>=cells.z) continue;
    const auto u=(d+1)%3, v=(d+2)%3;
    const double area=width(mesh,u,index[u])*width(mesh,v,index[v]);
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
