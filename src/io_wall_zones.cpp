// SPDX-License-Identifier: Apache-2.0
#include "io_deck_detail.hpp"
#include "bc_solid_detail.hpp"
#include "io_case_json_detail.hpp"
#include "mesh_mask_detail.hpp"

#include <charconv>
#include <sstream>
#include <stdexcept>

namespace hundun::detail::combustor {
namespace {
using namespace case_input;
using Value = yyjson_val*;

double temperature(Value row, const Setup& setup) {
  double t{};
  if (!object_has_exact_keys(row, {"temperature_k"}) ||
      !finite_real(yyjson_obj_get(row,"temperature_k"),t) ||
      t < setup.thermo.minimum_temperature || t > setup.thermo.maximum_temperature)
    throw std::invalid_argument("internal wall temperature outside the gas mechanism interval");
  return t;
}

void all_contacts(Int3 n, std::string_view mask, std::vector<WallFace>& faces) {
  const int dims[]{n.x,n.y,n.z};
  const std::size_t stride[]{1,std::size_t(n.x),std::size_t(n.x)*n.y};
  for (std::size_t i=0; i<mask.size(); ++i) {
    if (!mask[i]) continue;
    const int pos[]{int(i%n.x),int(i/n.x%n.y),int(i/stride[2])};
    for (unsigned d=0; d<3; ++d) {
      if (pos[d] && !mask[i-stride[d]])
        faces.push_back({std::uint32_t(6*i+2*d),0});
      if (pos[d]+1<dims[d] && !mask[i+stride[d]])
        faces.push_back({std::uint32_t(6*i+2*d+1),0});
    }
  }
}
}  // namespace

void prepare_walls(yyjson_val* walls, const Path& root, const Path& stage,
                   const CartesianMeshSpec& mesh, std::string_view mask, Setup& setup) {
  const auto n = mesh.exact_cells;
  std::map<int,std::pair<double,std::uint32_t>> zones;
  std::vector<WallFace> faces;
  if (object_has_exact_keys(walls, {"temperature_k"})) {
    zones[1].first = temperature(walls,setup);
    all_contacts(n,mask,faces);
  } else {
    auto* states=yyjson_obj_get(walls,"states");
    const auto name=string_value(walls,"file");
    if (!object_has_exact_keys(walls, {"file","states"}) || !states || !yyjson_is_obj(states) ||
        !name || name->empty() || name->find('\0')!=std::string_view::npos)
      throw std::invalid_argument("internal_walls requires temperature_k or a face file and states");
    std::size_t i{}, size{};
    Value key{}, row{};
    yyjson_obj_foreach(states,i,size,key,row) {
      const std::string_view label(yyjson_get_str(key),yyjson_get_len(key));
      int id{};
      const auto parsed=std::from_chars(label.data(),label.data()+label.size(),id);
      if (parsed.ec!=std::errc{} || parsed.ptr!=label.data()+label.size() ||
          id<=0 || std::to_string(id)!=label || zones.count(id))
        throw std::invalid_argument("expected unique positive integer internal wall zones");
      zones[id].first=temperature(row,setup);
    }
    std::uint32_t slot{};
    for (auto& z:zones) z.second.second=slot++;
    std::ifstream in(root/Path(*name));
    in.imbue(std::locale::classic());
    if (!in) throw std::invalid_argument("cannot read the internal wall face file");
    std::string line;
    while (std::getline(in,line)) {
      std::istringstream fields(line);
      int x{},y{},z{},id{};
      std::string side, extra;
      if (!(fields>>x>>y>>z>>side>>id) || (fields>>extra) ||
          x<0 || y<0 || z<0 || x>=n.x || y>=n.y || z>=n.z || !zones.count(id))
        throw std::invalid_argument("expected zero-based fluid i j k, side and wall zone");
      unsigned dir{};
      while (dir<6 && side!=sides[dir]) ++dir;
      if (dir==6 || faces.size()>=6*mask.size())
        throw std::invalid_argument("invalid internal wall face or direction");
      const auto link=std::uint32_t(6*marker_index(n,x,y,z)+dir);
      faces.push_back({link,zones.at(id).second});
    }
    if (!in.eof()) throw std::runtime_error("incomplete internal wall face file");
    std::sort(faces.begin(),faces.end(),[](const auto& a,const auto& b){return a.key<b.key;});
  }
  std::ostringstream out;
  out.imbue(std::locale::classic());
  out<<std::setprecision(17)<<"HUNDUN_WALLS_1 "<<zones.size()<<' '<<faces.size()<<'\n';
  for (const auto& z:zones) out<<z.first<<' '<<z.second.first<<'\n';
  for (const auto& f:faces) out<<f.key<<' '<<f.region<<'\n';
  const auto text=out.str();
  WallMap decoded;
  if (!decoded.read(text,mask,mesh,setup.thermo.minimum_temperature,
                    setup.thermo.maximum_temperature,{},n))
    throw std::invalid_argument("wall faces must be unique fluid-to-solid links covering every listed zone");
  setup.internal_walls=std::move(decoded.zones);
  auto data=file(stage/"walls.d");
  data<<text;
  data.close();
}

}  // namespace hundun::detail::combustor
