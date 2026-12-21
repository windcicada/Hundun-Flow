// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "io_case_json_detail.hpp"
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <locale>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace hundun::detail::release {

using Path = std::filesystem::path;

// Inspection only. File presence and record headers do not certify a usable
// restart. Do not pass a release deck to the linked mechanism reader.
struct Config {
  Path root, decomp, restart, boundary, registry, fuel_root, restart_output;
  std::string mechanism, fuel, kinetics, mode, mixing, coefficient_mode, kappa;
  std::string mesh, topology, integrator, turbulence, screen;
  std::vector<std::string> species;
  std::vector<std::string> issues;
  int ranks{}, threads{}, fields{}, outer{}, initial{}, last{}, save{}, plot{};
  double boundary_pa{}, reference_pa{}, coefficient{}, lambda{}, end_s{}, limit_s{};
  bool pdf{}, noise{}, pasr{}, spray{}, evaporation{}, resize{}, remap{};
  bool read_flow{}, read_pdf{}, write_flow{}, write_pdf{}, chemkin{}, has_rates{};
  int flow_headers{}, pdf_headers{}, incomplete{}, step{}, stored_fields{}, stored_species{};
  float time_s{}, dt_s{};
};

inline void check(bool ok, const std::string& reason) {
  if (!ok) throw std::runtime_error("COAST release "+reason);
}

struct Input {
  yyjson_val* root;

  yyjson_val* find(const std::string& key) const {
    auto* item=root;
    std::size_t pos=0;
    while (item) {
      const auto end=key.find('.',pos);
      item=yyjson_obj_get(item,key.substr(pos,end-pos).c_str());
      if (end==std::string::npos) break;
      pos=end+1;
    }
    return item;
  }

  std::string text(const std::string& key) const {
    auto* item=find(key);
    check(yyjson_is_str(item) && yyjson_get_len(item)>0 &&
          yyjson_get_len(item)==std::strlen(yyjson_get_str(item)),key+" requires a string");
    return yyjson_get_str(item);
  }

  bool flag(const std::string& key) const {
    auto* item=find(key);
    check(yyjson_is_bool(item),key+" requires a boolean");
    return yyjson_get_bool(item);
  }

  template<typename T=int>
  T number(const std::string& key) const {
    auto* item=find(key);
    check(yyjson_is_raw(item),key+" requires a number");
    std::istringstream in(std::string(yyjson_get_raw(item),yyjson_get_len(item)));
    in.imbue(std::locale::classic());
    T result{};
    char tail{};
    check(bool(in>>result) && !(in>>tail) && std::isfinite(result),key+" invalid number");
    return result;
  }

  Path relative(const std::string& key) const {
    const Path path=text(key);
    check(!path.has_root_path(),key+" must be relative");
    for (const auto& part:path) check(part!="..",key+" escapes root");
    return path.lexically_normal();
  }
};

inline Path resolve(const Path& root, const Path& path) {
  const auto base=std::filesystem::weakly_canonical(root);
  const auto target=std::filesystem::weakly_canonical(base/path);
  const auto relative=target.lexically_relative(base);
  check(!relative.empty() && *relative.begin()!="..",path.string()+" escapes "+base.string());
  return target;
}

inline bool present(Config& c, const Path& path) {
  if (std::filesystem::is_regular_file(path) && std::filesystem::file_size(path)) return true;
  c.issues.push_back("missing or empty "+path.string());
  return false;
}

inline void mechanism(Config& c, const Input& source) {
  // The launcher installs registry/ and Fuels/ together, outside the case.
  const char* location=std::getenv("HUNDUN_COAST_DATA");
  const auto assets=location && *location ? std::filesystem::absolute(location) : c.root;
  c.registry=resolve(assets,source.relative("paths.mechanism_registry"));
  if (!present(c,c.registry)) {
    c.issues.push_back("set HUNDUN_COAST_DATA to the installed registry and Fuels root");
    return;
  }
  yyjson_read_err err{};
  std::unique_ptr<yyjson_doc,decltype(&yyjson_doc_free)> doc(
      yyjson_read_file(c.registry.string().c_str(),YYJSON_READ_NUMBER_AS_RAW,nullptr,&err),
      yyjson_doc_free);
  check(bool(doc),c.registry.string()+" invalid JSON at byte "+std::to_string(err.pos));
  const Input table{yyjson_doc_get_root(doc.get())};
  check(!case_input::has_duplicate_keys(table.root,0),c.registry.string()+" duplicate or deep keys");
  const Input entry{yyjson_obj_get(table.find("mechanisms"),c.mechanism.c_str())};
  check(yyjson_is_obj(entry.root),c.registry.string()+" missing mechanism "+c.mechanism);
  c.fuel=entry.text("fuel");
  c.kinetics=entry.text("reaction_mechanism");
  c.fuel_root=resolve(assets,entry.relative("root"));
  check(entry.flag("chemkin_format")==c.chemkin,"registry conflicts with solver.chemkin_format");
  check(!c.spray || entry.flag("spray_compatible"),c.mechanism+" does not support spray");
  present(c,resolve(c.fuel_root,"therm.d"));
  const auto chemistry=resolve(c.fuel_root,"chemistry.d");
  if (!present(c,chemistry)) return;
  std::ifstream in(chemistry);
  std::string line, key;
  std::set<std::string> names;
  bool species=false, rates=false;
  while (std::getline(in,line)) {
    std::istringstream row(line.substr(0,line.find('!')));
    while (row>>key) {
      if (key=="END") { species=false; rates=false; break; }
      if (key=="SPECIES") { species=true; continue; }
      if (key=="REACTIONS") { rates=true; break; }
      if (species) {
        check(names.insert(key).second,chemistry.string()+" duplicate species "+key);
        c.species.push_back(key);
      } else if (rates) c.has_rates=true;
    }
  }
  check(!c.species.empty() && !species,chemistry.string()+" invalid SPECIES section");
  if (!c.has_rates) c.issues.push_back("empty REACTIONS in "+chemistry.string()+
                                       ", requires linked rates for "+c.kinetics);
}

// Read only the first little-endian Fortran record of each requested stream.
// The actual clock belongs to the flow archive, not restart.initial_step.
inline void headers(Config& c) {
  if (!c.read_flow && !c.read_pdf) return;
  if (!std::filesystem::is_directory(c.restart)) {
    c.issues.push_back("missing "+c.restart.string());
    return;
  }
  for (int rank=0;rank<c.ranks;++rank) {
    std::ostringstream suffix;
    suffix<<'.'<<std::setw(3)<<std::setfill('0')<<rank;
    for (bool pdf:{false,true}) {
      if (pdf ? !c.read_pdf : !c.read_flow) continue;
      const auto path=resolve(c.restart,(pdf ? "restart_pdf" : "restart")+suffix.str());
      std::ifstream in(path,std::ios::binary);
      if (!in) {
        c.issues.push_back("missing "+path.string());
        return;
      }
      const int bytes=pdf ? 8 : 12;
      std::array<std::int32_t,5> words{};
      check(bool(in.read(reinterpret_cast<char*>(words.data()),bytes+8)) &&
            words[0]==bytes && words[1+bytes/4]==bytes,path.string()+" invalid record header");
      if (in.peek()==std::char_traits<char>::eof()) ++c.incomplete;
      if (pdf) {
        if (!c.pdf_headers) { c.stored_fields=words[1]; c.stored_species=words[2]; }
        check(words[1]>0 && words[2]>0 && c.stored_fields==words[1] &&
              c.stored_species==words[2],path.string()+" inconsistent PDF layout");
        ++c.pdf_headers;
      } else {
        float time{},dt{};
        static_assert(sizeof(float)==4);
        std::memcpy(&time,&words[2],4);
        std::memcpy(&dt,&words[3],4);
        if (!c.flow_headers) { c.step=words[1]; c.time_s=time; c.dt_s=dt; }
        check(c.step>=0 && c.step==words[1] && std::isfinite(time) && time>=0 &&
              std::isfinite(dt) && dt>0 && c.time_s==time && c.dt_s==dt,
              path.string()+" invalid or inconsistent clock");
        ++c.flow_headers;
      }
    }
  }
  if (c.incomplete) c.issues.push_back("header-only restart files="+std::to_string(c.incomplete));
  if (c.read_pdf) {
    check(c.resize || c.stored_fields==c.fields,"restart field count differs and resize is off");
    check(c.species.empty() || c.species.size()==std::size_t(c.stored_species),
          "restart species count differs from "+c.mechanism);
  }
}

inline Config read(yyjson_val* root, const Path& file) {
  check(!case_input::has_duplicate_keys(root,0),"duplicate or deep keys in "+file.string());
  const Input input{root};
  Config c;
  c.root=resolve(std::filesystem::absolute(file).parent_path(),input.relative("paths.input_root"));
  c.decomp=resolve(c.root,input.relative("paths.decomp_dir"));
  c.restart=resolve(c.root,input.relative("paths.restart_dir"));
  c.ranks=input.number("resources.expected_ranks");
  c.threads=input.number("resources.threads_per_rank");
  check(c.ranks>0 && c.threads>0,"nonpositive resources");
  c.mesh=input.text("mesh.source");
  c.topology=input.text("mesh.runtime_topology");
  c.mechanism=input.text("chemistry.mechanism_id");
  c.mode=input.text("combustion.mode");
  c.mixing=input.text("combustion.micro_mixing.model");
  c.coefficient_mode=input.text("combustion.micro_mixing.coefficient_mode");
  c.coefficient=input.number<double>("combustion.micro_mixing.coefficient");
  if (input.find("combustion.micro_mixing.kappa_mode"))
    c.kappa=input.text("combustion.micro_mixing.kappa_mode");
  // Published schema defaults. Other omitted execution controls are unresolved.
  c.pdf=!input.find("combustion.pdf.enabled") || input.flag("combustion.pdf.enabled");
  c.fields=input.find("combustion.pdf.nfield") ? input.number("combustion.pdf.nfield") :
      (c.mode=="tcr_phi_pasr" ? 1 : 4);
  c.noise=input.flag("combustion.pdf.noise_reduction");
  c.pasr=input.find("combustion.pasr.enabled") ?
      input.flag("combustion.pasr.enabled") : c.mode!="tpdf_cdphyso_tcr";
  c.lambda=input.find("combustion.pasr.lambda_min") ?
      input.number<double>("combustion.pasr.lambda_min") : 0.2;
  check(c.fields>0 && c.coefficient>0 && c.lambda>=0 && c.lambda<=1,"invalid mixing controls");
  c.spray=input.flag("spray.enabled");
  c.evaporation=input.flag("spray.evaporation");
  c.chemkin=input.flag("solver.chemkin_format");
  c.integrator=input.text("solver.chemistry_solver");
  c.turbulence=input.text("solver.sgs_viscosity");
  c.outer=input.number("solver.pressure_iterations");
  c.reference_pa=input.number<double>("solver.reference_pressure_pa");
  c.end_s=input.number<double>("solver.end_time_s");
  c.limit_s=input.number<double>("solver.execution_limit_s");
  c.boundary_pa=input.number<double>("boundary_conditions.reference_pressure_pa");
  check(c.reference_pa>0 && c.boundary_pa>0 && c.outer>0,"invalid pressure controls");
  c.read_flow=input.flag("restart.read_flow");
  c.read_pdf=input.flag("restart.read_pdf");
  c.write_flow=input.flag("restart.write_flow");
  c.write_pdf=input.flag("restart.write_pdf");
  c.initial=input.number("restart.initial_step");
  c.resize=input.flag("restart.allow_pdf_field_resize");
  c.remap=input.flag("restart_remap.enabled");
  c.restart_output=input.relative("output.restart_dir");
  c.screen=input.relative("output.screen_file").string();
  c.last=input.number("output.last_step");
  c.save=input.number("output.step_save");
  c.plot=input.number("output.step_plot");
  if (input.find("boundary_conditions.file")) {
    check(!input.find("boundary_conditions.patches"),"both boundary file and inline patches");
    c.boundary=resolve(c.root,input.relative("boundary_conditions.file"));
    present(c,c.boundary);
  } else c.issues.push_back("boundary_conditions.file absent, inline patches not bound");
  mechanism(c,input);
  const auto config=resolve(c.decomp,"config");
  if (c.mesh!="generate" && present(c,config)) {
    std::ifstream in(config);
    std::string key;
    int ranks{};
    check(bool(in>>key>>ranks) && key=="Globals:" && ranks==c.ranks,
          config.string()+" Globals rank count differs from resources.expected_ranks");
  }
  if (c.mesh=="restart") present(c,resolve(c.restart,"runtime_mesh/mesh_identity.txt"));
  headers(c);
  return c;
}

inline std::string diagnostic(const Config& c) {
  std::ostringstream out;
  out<<"COAST release preflight only, execution unavailable"
     <<" ranks="<<c.ranks<<" threads="<<c.threads<<" mechanism="<<c.mechanism
     <<" species="<<(c.species.empty() ? "unresolved" : std::to_string(c.species.size()))
     <<" mode="<<c.mode<<" mixing="<<c.mixing<<"/"<<c.coefficient_mode<<"/"<<c.kappa
     <<" fields="<<c.fields<<" noise="<<c.noise<<" pasr="<<c.pasr
     <<" mesh="<<c.mesh<<"/"<<c.topology<<" boundary="<<c.boundary.string()
     <<" boundary_pa="<<c.boundary_pa<<" reference_pa="<<c.reference_pa
     <<" read="<<c.read_flow<<"/"<<c.read_pdf<<" write="<<c.write_flow<<"/"<<c.write_pdf
     <<" resize="<<c.resize<<" remap="<<c.remap<<" initial_step="<<c.initial
     <<" headers="<<c.flow_headers<<"/"<<c.pdf_headers;
  if (c.flow_headers) out<<" step="<<c.step<<" time_s="<<c.time_s<<" dt_s="<<c.dt_s;
  if (c.pdf_headers) out<<" stored_fields="<<c.stored_fields<<" stored_species="<<c.stored_species;
  for (const auto& issue:c.issues) out<<"\n  "<<issue;
  out<<"\n  no verified release binding for "<<c.mechanism<<" + "<<c.mode
     <<" with "<<c.fields<<" fields, no solver fallback";
  return out.str();
}

}  // namespace hundun::detail::release
