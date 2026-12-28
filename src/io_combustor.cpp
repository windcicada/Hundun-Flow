// SPDX-License-Identifier: Apache-2.0
#include "io_combustor_detail.hpp"
#include "app_case_detail.hpp"
#include "app_identity_detail.hpp"
#include "chem_material_detail.hpp"
#include "data_feed_detail.hpp"
#include "io_case_json_detail.hpp"
#include "io_case_files_detail.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <memory>
#include <stdexcept>

namespace hundun::detail::combustor {
namespace {
using namespace case_input;
using Value=yyjson_val*;

void require(bool ok,const std::string& reason) {
  if(!ok) throw std::invalid_argument(reason);
}

std::string read_file(const Path& path,std::uint64_t limit) {
  std::ifstream in(path,std::ios::binary|std::ios::ate);
  const auto size=in.tellg();
  require(size>0 && std::uint64_t(size)<=limit,"missing, empty or oversized file "+path.string());
  std::string bytes(std::size_t(size),'\0');
  if(!in.seekg(0).read(bytes.data(),size)) throw std::runtime_error("cannot read "+path.string());
  return bytes;
}

bool clean(std::string_view name) {
  return !name.empty() && std::none_of(name.begin(),name.end(),
      [](unsigned char c){return c<32;});
}

std::string label(Value obj,const char* key) {
  const auto field=string_value(obj,key);
  require(field && clean(*field),std::string("expected nonempty ")+key);
  return std::string(*field);
}

std::string name(Value v) {
  require(yyjson_is_str(v),"expected text");
  std::string item(yyjson_get_str(v),yyjson_get_len(v));
  require(clean(item),"invalid name");
  return item;
}

double positive(Value obj,const char* key) {
  double v{};
  require(finite_real(yyjson_obj_get(obj,key),v) && v>0.,
          std::string("expected positive ")+key);
  return v;
}

std::uint64_t count(Value obj,const char* key) {
  auto* v=yyjson_obj_get(obj,key);
  require(yyjson_is_uint(v) && yyjson_get_uint(v)<=INT64_MAX,
          std::string("invalid count ")+key);
  return yyjson_get_uint(v);
}

std::string copy_input(const Path& source,const Path& target,std::uint64_t limit) {
  const auto data=read_file(source,limit);
  RuntimeSha256Digest id{};
  if(!runtime_sha256_bytes({reinterpret_cast<const std::uint8_t*>(data.data()),data.size()},id))
    throw std::runtime_error("cannot fingerprint "+source.string());
  std::ofstream out(target,std::ios::binary);
  out.exceptions(std::ios::badbit|std::ios::failbit);
  out<<data;
  out.close();
  return id.data();
}

void material(Value obj,const Path& root,const Path& staging,Setup& s) {
  require(object_has_exact_keys(obj,{"file","phase","closure"}),"invalid mechanism");
  s.phase=label(obj,"phase");
  s.closure=label(obj,"closure");
  const auto path=staging/"mechanism.yaml";
  s.digest=copy_input(root/label(obj,"file"),path,kMaxThermophysicalFileBytes);
  GasMechanism gas;
  require(bool(gas.open(path,s.phase,s.digest,s.closure,s.thermo)),
          "cannot bind ideal-gas mechanism, NASA7, closure or transport");
  s.names=gas.names();
  s.weights=gas.weights();
  for(const auto& species:s.names) require(clean(species),"invalid species name");
}

void grid(Value mesh,const Path& root,const Path& staging,Setup& s) {
  if(object_has_exact_keys(mesh,{"axes_file"})) {
    const auto file=staging/"axes.dat";
    s.axes_digest=copy_input(root/label(mesh,"axes_file"),file,kMaxJsonBytes);
    std::array<std::vector<double>,3> nodes;
    const MeshLimits limits{UINT64_C(1)<<32,UINT64_C(16)<<30};
    require(bool(read_runtime_axes(read_file(file,kMaxJsonBytes),limits,nodes)),
            "invalid RUNTIME_AXES grid");
    // Coordinates are narrowed once by the native mesh reader. Both
    // solvers derive their extents from exactly those face locations.
    auto axis=[&](unsigned i,auto& count,double& origin,double& length,
                  double& smallest,double& largest) {
      const auto& a=nodes[i];
      require(a.size()>2,"expected a three-dimensional Cartesian mesh");
      count=static_cast<std::int32_t>(a.size()-1);
      origin=a.front();
      length=a.back()-origin;
      double last=smallest=largest=a[1]-origin;
      for(std::size_t j=2;j<a.size();++j) {
        const double dx=a[j]-a[j-1];
        smallest=std::min(smallest,dx);
        largest=std::max(largest,dx);
        s.max_growth=std::max({s.max_growth,last/dx,dx/last});
        last=dx;
      }
    };
    axis(0,s.cells.x,s.origin.x,s.length.x,s.min_spacing.x,s.max_spacing.x);
    axis(1,s.cells.y,s.origin.y,s.length.y,s.min_spacing.y,s.max_spacing.y);
    axis(2,s.cells.z,s.origin.z,s.length.z,s.min_spacing.z,s.max_spacing.z);
    return;
  }
  auto* origin=yyjson_obj_get(mesh,"origin_m");
  bool explicit_cells{};
  require((origin ? object_has_exact_keys(mesh,{"length_m","cells","origin_m"}) :
                    object_has_exact_keys(mesh,{"length_m","cells"})) &&
          parse_positive_real3(yyjson_obj_get(mesh,"length_m"),s.length) &&
          parse_optional_cells(yyjson_obj_get(mesh,"cells"),explicit_cells,s.cells) &&
          explicit_cells && std::min({s.cells.x,s.cells.y,s.cells.z})>1 &&
          (!origin || parse_real3(origin,s.origin)),"expected a three-dimensional Cartesian mesh");
  const auto& o=s.origin;
  const auto& l=s.length;
  s.min_spacing={((o.x+l.x)-o.x)/s.cells.x,((o.y+l.y)-o.y)/s.cells.y,
                 ((o.z+l.z)-o.z)/s.cells.z};
}

void mixtures(Value obj,Setup& s) {
  require(yyjson_is_obj(obj) && yyjson_obj_size(obj)>0,"expected named streams");
  std::size_t i{},n{};
  Value key{},v{};
  yyjson_obj_foreach(obj,i,n,key,v) {
    const auto id=name(key);
    auto* active=yyjson_obj_get(v,"combustibles");
    auto* amounts=yyjson_obj_get(v,"composition");
    require(yyjson_is_obj(amounts) && (active ?
            object_has_exact_keys(v,{"basis","composition","combustibles"}) :
            object_has_exact_keys(v,{"basis","composition"})),"invalid stream "+id);
    FuelStream recipe;
    recipe.basis=label(v,"basis");
    std::size_t j{},m{};
    Value species{},amount{};
    yyjson_obj_foreach(amounts,j,m,species,amount) {
      double a{};
      require(finite_real(amount,a),"invalid amount in "+id);
      recipe.composition.emplace_back(name(species),a);
    }
    std::sort(recipe.composition.begin(),recipe.composition.end());
    auto& stream=s.streams[id];
    if(active) {
      require(yyjson_is_arr(active),"invalid combustible list in "+id);
      yyjson_arr_foreach(active,j,m,species) recipe.combustibles.push_back(name(species));
      require(feed_mass(recipe,s.names,s.weights,stream.mass),"invalid fuel recipe "+id);
      stream.combustibles=std::move(recipe.combustibles);
    } else {
      require(mixture_mass(recipe.basis,recipe.composition,s.names,s.weights,stream.mass),
              "invalid composition or species in "+id);
    }
  }
}

State state(Value obj,const Setup& s,const std::string& id) {
  State q;
  require(object_has_exact_keys(obj,{"pressure_pa","temperature_k","velocity_m_s","stream"}) &&
          parse_real3(yyjson_obj_get(obj,"velocity_m_s"),q.velocity),"invalid state at "+id);
  q.pressure=positive(obj,"pressure_pa");
  q.temperature=positive(obj,"temperature_k");
  q.stream=label(obj,"stream");
  require(s.streams.count(q.stream)!=0,"unknown stream "+q.stream+" at "+id);
  require(q.temperature>=s.thermo.minimum_temperature && q.temperature<=s.thermo.maximum_temperature,
          "temperature outside mechanism interval at "+id);
  return q;
}

void boundaries(Value obj,Setup& s) {
  require(object_has_exact_keys(obj,{"x-","x+","y-","y+","z-","z+"}),"expected six face roles");
  for(unsigned i=0;i<s.faces.size();++i) {
    auto* row=yyjson_obj_get(obj,sides[i]);
    auto& face=s.faces[i];
    const auto type=label(row,"type");
    if(type=="inlet" || type=="pressure_outlet") {
      const bool inlet=type=="inlet";
      const char* key=inlet?"state":"backflow";
      require(object_has_exact_keys(row,{"type",key}),"expected "+type+" with "+key);
      face.kind=inlet ? Port::inlet : Port::pressure_outlet;
      face.state=state(yyjson_obj_get(row,key),s,sides[i]);
      const auto& u=face.state.velocity;
      const double normal=i<2?u.x:(i<4?u.y:u.z);
      require((i%2 ? normal : -normal)<0.,std::string("expected inward velocity at ")+sides[i]);
    } else {
      require(object_has_exact_keys(row,{"type"}),"unexpected wall or periodic data");
      if(type=="periodic") face.kind=Port::periodic;
      else if(type=="slip") face.kind=Port::slip;
      else if(type=="no_slip") face.kind=Port::no_slip;
      else throw std::invalid_argument("unsupported port "+type);
    }
    if(i%2) require((face.kind==Port::periodic)==(s.faces[i-1].kind==Port::periodic),
                    "periodic faces must be paired");
  }
}

}  // namespace

Setup read_setup(const Path& input,const Path& staging) {
  std::string text=read_file(input,kMaxJsonBytes);
  std::unique_ptr<yyjson_doc,decltype(&yyjson_doc_free)> doc(
      yyjson_read(text.data(),text.size(),0),yyjson_doc_free);
  auto* root=yyjson_doc_get_root(doc.get());
  require(root && !has_duplicate_keys(root,0) &&
          (yyjson_obj_get(root,"pressure") ?
            object_has_exact_keys(root,{"units","solver","mechanism","mesh","streams",
                                        "initial","boundaries","pressure","run"}) :
            object_has_exact_keys(root,{"units","solver","mechanism","mesh","streams",
                                        "initial","boundaries","run"})) &&
          label(root,"units")=="SI","invalid setup keys or units");
  Setup s;
  const auto route=label(root,"solver");
  require(route=="pressure" || route=="density","solver must be pressure or density");
  s.pressure_based=route=="pressure";
  material(yyjson_obj_get(root,"mechanism"),input.parent_path(),staging,s);
  mixtures(yyjson_obj_get(root,"streams"),s);
  s.initial=state(yyjson_obj_get(root,"initial"),s,"initial");
  boundaries(yyjson_obj_get(root,"boundaries"),s);

  grid(yyjson_obj_get(root,"mesh"),input.parent_path(),staging,s);
  auto* p=yyjson_obj_get(root,"pressure");
  if(s.pressure_based || p) {
    require(object_has_exact_keys(p,{"molecular_schmidt","turbulent_schmidt","transport"}),
            "invalid pressure solver data");
    s.molecular_schmidt=positive(p,"molecular_schmidt");
    s.turbulent_schmidt=positive(p,"turbulent_schmidt");
    s.transport=label(p,"transport");
    require(s.transport=="wilke_reference" || s.transport=="mixture","unsupported pressure transport");
  }
  auto* run=yyjson_obj_get(root,"run");
  require(object_has_exact_keys(run,{"output","steps","max_dt","restart_interval","output_interval"}),
          "invalid run settings");
  s.steps=count(run,"steps");
  require(s.steps>0,"zero steps");
  s.max_dt=positive(run,"max_dt");
  s.restart_interval=count(run,"restart_interval");
  s.output_interval=count(run,"output_interval");
  s.output=label(run,"output");
  return s;
}

}  // namespace hundun::detail::combustor
