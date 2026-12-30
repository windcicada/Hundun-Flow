// SPDX-License-Identifier: Apache-2.0
#include "io_deck_detail.hpp"
#include "io_case_json_detail.hpp"
#include "mesh_mask_detail.hpp"

#include <charconv>
#include <cmath>
#include <sstream>
#include <stdexcept>

namespace hundun::detail::combustor {

std::vector<WallFace> read_face_zones(const Path& path,Int3 n) {
  std::ifstream in(path);
  in.imbue(std::locale::classic());
  if(!in) throw std::invalid_argument("cannot open internal face file");
  std::vector<WallFace> faces;
  std::string line;
  const auto cells=marker_size(n);
  while(std::getline(in,line)) {
    std::istringstream row(line);
    row.imbue(std::locale::classic());
    int x{},y{},z{},id{};
    std::string side,extra;
    if(!(row>>x>>y>>z>>side>>id) || row>>extra || id<=0 ||
       x<0 || y<0 || z<0 || x>=n.x || y>=n.y || z>=n.z)
      throw std::invalid_argument("expected zero-based gas i j k, side and positive zone");
    unsigned f{};
    while(f<6 && side!=sides[f]) ++f;
    if(f==6 || faces.size()>=6*cells)
      throw std::invalid_argument("invalid internal face or direction");
    faces.push_back({std::uint32_t(6*marker_index(n,x,y,z)+f),std::uint32_t(id)});
  }
  if(!in.eof() || faces.empty()) throw std::invalid_argument("empty or incomplete internal face file");
  std::sort(faces.begin(),faces.end(),[](const auto& a,const auto& b){return a.key<b.key;});
  for(std::size_t i=1;i<faces.size();++i)
    if(faces[i-1].key==faces[i].key) throw std::invalid_argument("duplicate internal face");
  return faces;
}

void prepare_internal_inlets(yyjson_val* spec,const Path& root,const Path& stage,
                             const CartesianMeshSpec& mesh,std::string_view mask,Setup& s) {
  using namespace case_input;
  auto* states=yyjson_obj_get(spec,"states");
  const auto name=string_value(spec,"file");
  if(!object_has_exact_keys(spec,{"file","states"}) || !states || !yyjson_is_obj(states) ||
     !name || name->empty() || name->find('\0')!=std::string_view::npos)
    throw std::invalid_argument("internal_inlets requires a gas-side face file and states");

  struct Group {
    yyjson_val* state{};
    std::array<double,6> area{};
    std::array<std::uint32_t,6> patch{};
    double total{};
  };
  std::map<int,Group> groups;
  std::size_t i{},size{};
  yyjson_val *key{},*row{};
  yyjson_obj_foreach(states,i,size,key,row) {
    const std::string_view text(yyjson_get_str(key),yyjson_get_len(key));
    int zone{};
    const auto id=std::from_chars(text.data(),text.data()+text.size(),zone);
    if(id.ec!=std::errc{} || id.ptr!=text.data()+text.size() || zone<=0 ||
       std::to_string(zone)!=text || groups.count(zone))
      throw std::invalid_argument("expected unique positive internal inlet zones");
    groups[zone].state=row;
  }

  auto& links=s.internal_inlets;
  links=read_face_zones(root/Path(*name),mesh.exact_cells);
  for(const auto& link:links) {
    const auto side=link.key%6,owner=link.key/6;
    std::size_t solid{};
    if(!groups.count(link.region) || !solid_neighbor(mesh.exact_cells,owner,side,solid) ||
       !mask[owner] || mask[solid])
      throw std::invalid_argument("internal inlet needs a known zone and a gas-to-solid link");
    const double area=wet_area(mesh,link.key);
    if(!(area>0.) || !std::isfinite(area)) throw std::invalid_argument("invalid internal area");
    auto& g=groups.at(link.region);
    g.area[side]+=area;
    g.total+=area;
  }

  // A physical zone has one prescribed rate. Orientation changes divide
  // it into native patches without multiplying the user-specified supply.
  for(auto& [zone,g]:groups) {
    if(!(g.total>0.)) throw std::invalid_argument("unused internal inlet zone");
    for(unsigned f=0;f<6;++f) if(g.area[f]>0.) {
      if(s.patches.size()>=256) throw std::invalid_argument("too many native inlet groups");
      InletPatch p;
      p.immersed=true;
      p.face=f;
      p.zone=zone;
      p.open_area_m2=g.area[f];
      p.state=internal_state(g.state,s,f);
      auto& q=*p.state.supply;
      q.flux_kg_m2_s=q.rate_kg_s/g.total;
      q.rate_kg_s=q.flux_kg_m2_s*p.open_area_m2;
      if(!(q.rate_kg_s>0.) || !std::isfinite(q.rate_kg_s))
        throw std::invalid_argument("invalid internal inlet rate");
      p.reference_kg_s=q.rate_kg_s;
      g.patch[f]=std::uint32_t(s.patches.size());
      s.patches.push_back(std::move(p));
    }
  }
  auto out=file(stage/"inlets.d");
  out<<"HUNDUN_INLETS_1 "<<links.size()<<'\n';
  for(auto& link:links) {
    link.region=groups.at(link.region).patch[link.key%6];
    out<<link.key<<' '<<link.region+1<<'\n';
  }
  out.close();
  if(std::filesystem::file_size(stage/"inlets.d")>kMaxReferencedFileBytes)
    throw std::invalid_argument("internal inlet file exceeds the marker budget");
}

}  // namespace hundun::detail::combustor
