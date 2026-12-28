// SPDX-License-Identifier: Apache-2.0
#include "io_combustor_detail.hpp"
#include "io_case_json_detail.hpp"
#include "app_identity_detail.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <memory>
#include <stdexcept>

namespace hundun::detail::combustor {
using namespace case_input;

void prepare_initial_field(yyjson_val* spec,const Path& base,const Path& stage,Setup& s) {
  if (s.spray || s.hierarchy.block_cells || !s.regions.empty() ||
      !object_has_exact_keys(spec,{"file"}))
    throw std::invalid_argument("initial_field requires fixed-grid gas without initial_regions");
  const auto name=string_value(spec,"file");
  if (!name || name->empty() || name->find('\0')!=std::string_view::npos)
    throw std::invalid_argument("expected initial_field.file");
  const auto path=base/Path(*name);
  std::ifstream in(path,std::ios::binary|std::ios::ate);
  const auto size=in.tellg();
  if (size<=0 || size>1024*1024) throw std::invalid_argument("missing or invalid field descriptor");
  std::string text(std::size_t(size),'\0');
  if (!in.seekg(0).read(text.data(),size)) throw std::runtime_error("cannot read gas descriptor");
  std::unique_ptr<yyjson_doc,decltype(&yyjson_doc_free)> doc(
      yyjson_read(text.data(),text.size(),0),yyjson_doc_free);
  auto* obj=yyjson_doc_get_root(doc.get());
  if (!obj || !yyjson_is_obj(obj) || has_duplicate_keys(obj,0) ||
      string_value(obj,"schema")!="gas-si-le64-1")
    throw std::invalid_argument("invalid gas field schema");
  const auto get=[&](const char* key){return yyjson_obj_get(obj,key);};
  const auto digest=[&](const char* key) {
    const auto v=string_value(obj,key);
    if (!v || v->size()!=64 || v->find_first_not_of("0123456789abcdef")!=std::string_view::npos)
      throw std::invalid_argument("missing gas field identity");
    return std::string(*v);
  };
  auto* names=get("species");
  if (digest("mechanism_sha256")!=s.digest || string_value(obj,"phase")!=s.phase ||
      !yyjson_is_arr(names) || yyjson_arr_size(names)!=s.names.size())
    throw std::invalid_argument("initial_field mechanism or phase changed");
  for (std::size_t i=0;i<s.names.size();++i) {
    const auto item=yyjson_arr_get(names,i);
    if (!yyjson_is_str(item) || std::string_view(yyjson_get_str(item),yyjson_get_len(item))!=s.names[i])
      throw std::invalid_argument("initial_field species order or closure changed");
  }
  const auto matches=[&](const char* key,Real3 ref) {
    Real3 parsed{};
    return parse_real3(get(key),parsed) && ref.x==parsed.x && ref.y==parsed.y && ref.z==parsed.z;
  };
  const auto cells=s.cells;
  bool present=false;
  Int3 n{};
  if (!parse_optional_cells(get("cells"),present,n) || !present ||
      n.x!=cells.x || n.y!=cells.y || n.z!=cells.z ||
      !matches("origin_m",s.origin) || !matches("length_m",s.length) ||
      string_value(obj,"axes_sha256")!=(s.axes_digest.empty()?"-":s.axes_digest) ||
      string_value(obj,"mask_sha256")!=(s.marker_digest.empty()?"-":s.marker_digest))
    throw std::invalid_argument("initial_field grid, axes or fluid mask changed");
  std::uint64_t total=1;
  const auto width=(s.names.size()+6)*8;
  for (auto extent:{n.x,n.y,n.z}) {
    if (extent<=0 || total>std::uint64_t(INT64_MAX)/width/extent)
      throw std::invalid_argument("invalid initial_field dimensions");
    total*=extent;
  }
  auto& info=s.field;
  info.digest=digest("sha256");
  info.inputs=digest("input_sha256");
  const auto source=string_value(obj,"solver");
  double volume{};
  if ((source!="pressure" && source!="density") ||
      !yyjson_is_uint(get("fluid_cells")) ||
      yyjson_get_uint(get("fluid_cells"))!=(s.marker_digest.empty()?total:s.fluid_cells) ||
      !yyjson_is_uint(get("step")) || !finite_real(get("time_s"),info.time) || info.time<0. ||
      !finite_real(get("volume_m3"),volume) || volume<=0. ||
      std::abs(volume-s.startup.volume_m3)>1.e-10*volume ||
      !finite_real(get("mass_kg"),s.startup.mass_kg) || !(s.startup.mass_kg>0.) ||
      !finite_real(get("total_energy_j"),info.energy))
    throw std::invalid_argument("invalid initial_field inventory or time");
  const auto out=get("outward_kg_s");
  if (!yyjson_is_arr(out) || yyjson_arr_size(out)!=6)
    throw std::invalid_argument("missing initial_field face estimates");
  s.startup.outward_kg_s=0.;
  for (unsigned i=0;i<6;++i) {
    if (s.faces[i].kind!=Port::pressure_outlet) continue;
    if (!finite_real(yyjson_arr_get(out,i),s.faces[i].reference_kg_s))
      throw std::invalid_argument("invalid initial_field outlet estimate");
    s.startup.outward_kg_s+=s.faces[i].reference_kg_s;
  }
  info.source=std::string(*source);
  info.step=yyjson_get_uint(get("step"));
  const auto data=path.parent_path()/"gas.bin";
  if (std::filesystem::file_size(data)!=width*total)
    throw std::invalid_argument("initial_field size does not match the declared grid");
  // The source may move after preparation. Keep an independent copy in
  // the staged case and let write_case_inputs verify its bytes in one pass.
  std::filesystem::copy_file(data,stage/"initial.gas");
}

}  // namespace hundun::detail::combustor
