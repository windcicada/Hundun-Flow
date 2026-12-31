// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "io_coast_case_detail.hpp"
#include "chem_coast_detail.hpp"
#include "yyjson.h"
#include "io_release_detail.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace hundun::detail {
namespace {
namespace fs = std::filesystem;
using Path = fs::path;
using Words = std::vector<std::string>;

void require(bool ok, const std::string& message) {
  if (!ok) throw std::runtime_error(message);
}

std::string lower(std::string text) {
  for (char& ch : text) ch = char(std::tolower(static_cast<unsigned char>(ch)));
  return text;
}

enum class Kind { record, text, logical, number };

struct Value {
  std::string at, text;
  Kind kind{Kind::record};

  template<class T> T as() const {
    if constexpr (std::is_same_v<T,std::string>) {
      require((kind==Kind::record || kind==Kind::text) &&
              text.find('\0')==std::string::npos, at+" needs a string");
      return text;
    } else if constexpr (std::is_same_v<T,bool>) {
      const auto word = lower(text);
      if (kind==Kind::record || kind==Kind::logical) {
        if (word=="true" || word==".true." || word=="t" || word==".t." || word=="on") return true;
        if (word=="false" || word==".false." || word=="f" || word==".f." || word=="off") return false;
      }
      throw std::runtime_error(at+" needs a logical value");
    } else {
      require(kind==Kind::record || kind==Kind::number,at+" needs a number");
      auto token = text;
      if constexpr (std::is_floating_point_v<T>)
        for (char& ch : token) if (ch=='D' || ch=='d') ch='e';
      std::istringstream in(token);
      in.imbue(std::locale::classic());
      T value{};
      char extra{};
      require(bool(in>>value) && !(in>>extra) && std::isfinite(value),
              at+" invalid number "+text);
      return value;
    }
  }
};

// Every main-deck field is consumed once, regardless of its source syntax.
struct Values {
  std::map<std::string,Value> items;
  std::ostringstream parameters;

  void add(const std::string& key, const Value& value) {
    require(items.emplace(key,value).second,value.at+" duplicate "+key);
  }

  template<class T> T get(const std::string& key) {
    auto entry = items.extract(key);
    require(!entry.empty(),"missing "+key);
    const auto value=entry.mapped().as<T>();
    parameters<<key<<'='<<std::setprecision(17)<<value<<'\n';
    return value;
  }

  void done() const {
    if (!items.empty()) throw std::runtime_error(items.begin()->second.at+
                                               " unsupported "+items.begin()->first);
  }
};

// This deck uses scalar records, scalar namelist assignments and quoted paths.
// Keep slash-prefixed directory records separate from slash comments.
Words split(const std::string& line, const std::string& at, bool directory=false) {
  Words words;
  auto i = line.find_first_not_of(" \t\r");
  if (i==std::string::npos ||
      ((line[i]=='C' || line[i]=='c') &&
       (i+1==line.size() || std::string(" \t.=-").find(line[i+1])!=std::string::npos)))
    return {};
  while (i<line.size()) {
    const char ch = line[i];
    if (ch=='!' || ch=='#') break;
    if (ch=='/' && !directory) {
      const auto tail=line.find_first_not_of(" \t\r",i+1);
      if (tail==std::string::npos || line[tail]=='!' || line[tail]=='#')
        words.emplace_back("/");
      break;
    }
    if (ch==',' || std::isspace(static_cast<unsigned char>(ch))) { ++i; continue; }
    if (ch=='=') { words.emplace_back("="); ++i; continue; }
    if (ch=='\'' || ch=='"') {
      const auto end = line.find(ch,i+1);
      require(end!=std::string::npos,at+" unterminated quote");
      words.push_back(line.substr(i+1,end-i-1));
      i=end+1;
    } else {
      const auto end = line.find_first_of(directory ? " \t\r,=!#" : " \t\r,=!#/",i);
      words.push_back(line.substr(i,end-i));
      i=end;
    }
  }
  return words;
}

struct Records {
  std::ifstream file;
  std::string name, at;
  unsigned line{};
  explicit Records(const Path& path) : file(path), name(path.string()) {
    require(bool(file),"cannot open "+name);
  }

  Words next(bool directory=false) {
    std::string raw;
    while (std::getline(file,raw)) {
      at=name+":"+std::to_string(++line);
      auto words=split(raw,at,directory);
      if (!words.empty()) return words;
    }
    require(file.eof(),name+" read error");
    return {};
  }

  Words fourth() {
    std::string raw;
    while (line<4) {
      require(bool(std::getline(file,raw)),name+" missing record 4");
      ++line;
    }
    at=name+":4";
    return split(raw,at);
  }

  // Parse the named suffix of input.d or a companion namelist.
  void named(Values& values, bool models=false) {
    std::string group;
    for (;;) {
      const auto words=next();
      if (words.empty()) break;
      std::size_t i=0;
      if (!words[0].empty() && words[0].front()=='&') {
        require(group.empty() && words[0].size()>1,at+" bad namelist");
        group=lower(words[0].substr(1));
        ++i;
      }
      while (i<words.size()) {
        if (words[i]=="/") {
          require(!group.empty() && i+1==words.size(),at+" unexpected terminator");
          group.clear();
          break;
        }
        const auto key=lower(words[i++]);
        if (group.empty()) require(models,at+" key outside namelist");
        else require(i<words.size() && words[i++]=="=",at+" expected '='");
        require(i<words.size() && words[i]!="/",at+" missing "+key);
        values.add((group.empty() ? "models" : group)+"."+key,{at+" "+key,words[i++]});
        if (group.empty()) require(i==words.size(),at+" extra model data");
      }
    }
    require(group.empty(),name+" unterminated "+group);
  }
};

Values read_deck(const Path& path,const SharedInput& shared) {
  Records rows(path);
  Values values;
  auto row=[&](const std::string& names, bool directory=false) {
    auto words=rows.next(directory);
    if (!directory && !words.empty() && words.back()=="/") words.pop_back();
    const bool thesis=names=="mixing cd_mode cd" && words.size()==4;
    std::istringstream keys(thesis ? names+" variant" : names);
    std::size_t i=0;
    for (std::string key; keys>>key; ++i) {
      require(i<words.size(),rows.at+" missing "+key);
      values.add("input."+key,{rows.at+" "+key,words[i]});
    }
    require(i==words.size(),rows.at+" extra data in "+names);
  };
  row("load_bal");
  row("geodir",true);
  row("resdir",true);
  row("statdir",true);
  row("form");
  row("read_restart write_restart");
  if (!shared) row("restart_regrid_replace_mesh");
  row("lstep");
  row("stepsave");
  row("stepplot");
  row("sgs_viscosity");
  row("dyn_restart_stress");
  row("cs0");
  if (shared) {
    row("turbstat turbread");
    values.add("input.statistics_start_step",{rows.at,"0"});
  } else row("turbstat turbread statistics_start_step");
  row("reserved");
  row("itnum");
  row("tlast");
  row("nskip");
  row("cflmin cflmax cfl_ok");
  row("texec");
  row("rhoair rhojet visco pressure");
  for (const std::string name : {"u","v","w","dp","z","h"})
    row(name+"_cycles "+name+"_tol");
  row("fuel");
  row("mechanism");
  row("co2_content h2_content");
  row("burn chemkin_format solver");
  row("pdf");
  row("fields");
  row("read_pdf write_pdf");
  row("noise_reduction");
  row("pdf_cycles pdf_tol");
  row("species_output");
  row("read_heat_release_rate");
  row("radiate");
  row("ignite");
  row("phase_averaging restart_phase_averaging");
  row("frequency start_time");
  row("compressible");
  row("sigma length");
  if (shared.kind==SharedInput::bluff) {
    values.add("input.restart_regrid_replace_mesh",{rows.at,"false"});
  } else if (shared) {
    auto compatibility=rows.next();
    require(compatibility.size()==2 && lower(compatibility.front())=="legacy_pdf_compatibility",
            rows.at+" missing PDF compatibility flag");
    values.add("models.legacy_pdf_compatibility",{rows.at,compatibility.back()});
    row("restart_regrid_replace_mesh");
  }
  row("mixing cd_mode cd");
  rows.named(values,true);
  return values;
}

using Document = std::unique_ptr<yyjson_doc,decltype(&yyjson_doc_free)>;

Document read_document(const Path& path) {
  yyjson_read_err error{};
  // Parse numeric lexemes directly into the same precision as the .d fields.
  Document doc(yyjson_read_file(path.string().c_str(),YYJSON_READ_NUMBER_AS_RAW,
                                 nullptr,&error),yyjson_doc_free);
  if (!doc) throw std::runtime_error(path.string()+" byte "+std::to_string(error.pos)+
                                      " "+(error.msg ? error.msg : "invalid JSON"));
  require(yyjson_is_obj(yyjson_doc_get_root(doc.get())),path.string()+" expected JSON object");
  return doc;
}

bool coupled_case(yyjson_val* root) {
  const auto solver=yyjson_obj_get(root,"solver");
  return yyjson_equals_str(yyjson_obj_get(solver,"coupling"),"coast");
}

bool release_case(yyjson_val* root) {
  return yyjson_obj_get(root,"paths") && yyjson_obj_get(root,"combustion") &&
         yyjson_obj_get(root,"resources") && yyjson_obj_get(root,"chemistry");
}

std::string json_string(yyjson_val* value) {
  require(yyjson_is_str(value),"expected JSON string");
  std::string text(yyjson_get_str(value),yyjson_get_len(value));
  require(text.find('\0')==std::string::npos,"embedded NUL in JSON string");
  return text;
}

void read_feed(yyjson_val* object, CoastFuel& feed) {
  require(yyjson_is_obj(object) && yyjson_obj_size(object)==2,
          "fuel requires basis and composition");
  feed.basis=json_string(yyjson_obj_get(object,"basis"));
  require(feed.basis=="mole" || feed.basis=="mass","fuel.basis must be mole or mass");
  auto* composition=yyjson_obj_get(object,"composition");
  require(yyjson_is_obj(composition) && yyjson_obj_size(composition)>0,
          "fuel.composition must be a nonempty species map");
  std::size_t i,n;
  yyjson_val *key,*item;
  yyjson_obj_foreach(composition,i,n,key,item) {
    const auto name=json_string(key);
    const auto id="fuel.composition."+name;
    require(name=="CH4" || name=="H2",id+" is not a supported JL4 inlet fuel");
    require(yyjson_is_raw(item),id+" requires a numeric amount");
    const auto x=Value{id,std::string(yyjson_get_raw(item),yyjson_get_len(item)),
                       Kind::number}.as<double>();
    require(x>=0. && feed.composition.emplace(name,x).second,id+" negative or duplicate");
  }
}

// The structured SI schema selects the coupled algorithm explicitly.
// Only translate ownership of keys here. read_primary, read_controls and
// read_models remain the sole readers of physical values and defaults.
bool physical_key(const std::string& section,const std::string& name) {
  static const std::map<std::string,std::set<std::string>> fields{
    {"mesh",{"load_bal","geodir"}},
    {"flow",{"compressible","rhoair","rhojet","visco","pressure","sigma","length"}},
    {"solver",{"itnum"}},
    {"time",{"lstep","tlast","texec","cflmin","cflmax","cfl_ok"}},
    {"turbulence",{"sgs_viscosity","dyn_restart_stress","cs0"}},
    {"thermophysics",{"fuel","mechanism","co2_content","h2_content","chemkin_format"}},
    {"reaction",{"burn","solver","pdf","fields","noise_reduction","species_output",
                 "radiate","ignite","mixing","cd_mode","cd","variant"}},
    {"restart",{"resdir","statdir","form","read_restart","write_restart","restart_regrid_replace_mesh",
                "stepsave","stepplot","turbstat","turbread","statistics_start_step","reserved",
                "nskip","read_pdf","write_pdf","read_heat_release_rate","phase_averaging",
                "restart_phase_averaging","frequency","start_time"}},
    {"schemes",{"u_cycles","u_tol","v_cycles","v_tol","w_cycles","w_tol","dp_cycles",
                "dp_tol","z_cycles","z_tol","h_cycles","h_tol","pdf_cycles","pdf_tol"}}
  };
  const auto it=fields.find(section);
  if (it==fields.end()) return false;
  require(it->second.count(name)!=0,"unsupported physical setting "+section+"."+name);
  return true;
}

Values read_json(const Path& path, CoastCase& c) {
  const auto doc=read_document(path);
  auto* root=yyjson_doc_get_root(doc.get());
  if (release_case(root))
    throw std::runtime_error(release::diagnostic(release::read(root,path)));
  require(!case_input::has_duplicate_keys(root,0),"duplicate or deep JSON keys");
  const bool coupled=coupled_case(root);
  std::set<std::string> groups{"output_control","time_control","flow_control","debug_control","models"};
  if (coupled) {
    groups.insert({"schema_version","units","mesh","flow","solver","time","turbulence",
                   "thermophysics","reaction","restart","boundaries","schemes"});
    auto* version=yyjson_obj_get(root,"schema_version");
    require(yyjson_is_raw(version) && std::string(yyjson_get_raw(version),yyjson_get_len(version))=="1" &&
            yyjson_equals_str(yyjson_obj_get(root,"units"),"SI"),"expected schema_version 1 and SI");
    require(yyjson_equals_str(yyjson_obj_get(yyjson_obj_get(root,"mesh"),"kind"),"partitioned"),
            "coast coupling requires a partitioned structured grid");
    auto* bc=yyjson_obj_get(root,"boundaries");
    require(yyjson_obj_size(bc)==1 && yyjson_equals_str(yyjson_obj_get(bc,"data_file"),"boundary_conditions.d"),
            "expected boundaries.data_file boundary_conditions.d");
  } else {
    require(yyjson_equals_str(yyjson_obj_get(root,"format"),"coast-jl4-iem"),
            "expected an explicit solver.coupling or a known case format");
    groups.insert({"format","input"});
  }
  for (const char* optional : {"fuel","chemistry"})
    if (yyjson_obj_get(root,optional)) groups.insert(optional);
  Values values;
  std::size_t i,n;
  yyjson_val *section,*object;
  yyjson_obj_foreach(root,i,n,section,object) {
    const auto name=json_string(section);
    require(groups.erase(name)==1,"unknown or repeated JSON group "+name);
    if (name=="format" || name=="units" || name=="schema_version" || name=="boundaries") continue;
    if (name=="fuel") {
      read_feed(object,c.feed);
      continue;
    }
    if (name=="chemistry") {
      auto* order=yyjson_obj_get(object,"species");
      auto* backend=yyjson_obj_get(object,"backend");
      std::size_t keys=std::size_t(order!=nullptr)+std::size_t(backend!=nullptr);
      for (const char* field:{"temperature_min_k","temperature_max_k"}) {
        if (auto* item=yyjson_obj_get(object,field)) {
          const auto id=name+"."+field;
          require(yyjson_is_raw(item),id+" needs a number");
          values.add(id,{id,std::string(yyjson_get_raw(item),yyjson_get_len(item)),Kind::number});
          ++keys;
        }
      }
      require(yyjson_is_obj(object) && keys && (!order || backend) && yyjson_obj_size(object)==keys,
              "expected a linked chemistry backend, species order or reaction temperatures");
      if (order) {
        require(yyjson_is_arr(order) && yyjson_arr_size(order)>0,"expected chemistry.species list");
        std::size_t k,count;
        yyjson_val* entry;
        yyjson_arr_foreach(order,k,count,entry) c.species.push_back(json_string(entry));
      }
      if (backend) c.backend=json_string(backend);
      require(c.backend!="kinetix",
              "JL4 KinetiX unavailable: specified orders and low-concentration extension unverified");
      require(c.backend=="auto" || c.backend=="native","expected chemistry.backend auto or native");
      continue;
    }
    require(yyjson_is_obj(object),name+" needs an object");
    std::size_t j,m;
    yyjson_val *key,*item;
    yyjson_obj_foreach(object,j,m,key,item) {
      const auto label=json_string(key);
      auto id=name+"."+label;
      if (coupled && (id=="solver.coupling" || id=="mesh.kind")) continue;
      if (coupled && physical_key(name,label)) id="input."+label;
      if (yyjson_is_str(item)) values.add(id,{id,json_string(item),Kind::text});
      else if (yyjson_is_bool(item))
        values.add(id,{id,yyjson_get_bool(item) ? "true" : "false",Kind::logical});
      else if (yyjson_is_raw(item))
        values.add(id,{id,std::string(yyjson_get_raw(item),yyjson_get_len(item)),Kind::number});
      else throw std::runtime_error("expected JSON scalar at "+id);
    }
  }
  if (!groups.empty()) throw std::runtime_error("missing JSON group "+*groups.begin());
  return values;
}

Path relative_path(std::string text, const std::string& key, bool deck_directory=false) {
  if (deck_directory && !text.empty() && text.front()=='/') text.erase(0,1);
  if (!text.empty() && text.back()=='/') text.pop_back();
  Path path(text);
  require(!text.empty() && !path.has_root_path() && text.find('\\')==std::string::npos &&
          text.find(':')==std::string::npos,key+" needs a case-relative path");
  for (const auto& part : path) require(part!="..",key+" escapes the case root");
  return path.lexically_normal();
}

void read_initial(Values& v,CoastCase& c) {
  require(!c.json && !c.spray() && !c.turbread && c.start_time==0.f,
          "zero-time start requires a gas deck without sampling history");
  std::ifstream file(c.root/"initial.d");
  std::string key,profile,extra;
  int version{};
  require((file>>key>>version>>profile) && key=="HUNDUN_INITIAL" && version==1,
          "missing or invalid initial.d for a zero-time gas start");
  auto& a=c.initial;
  if (c.shared.kind==SharedInput::paired) {
    require(profile=="two_stream" &&
            (file>>a.lean>>a.rich>>a.fuel>>a.progress>>a.sign>>a.consumed) &&
            a.lean>=0 && a.rich>=0 && a.lean!=a.rich && a.consumed>=0 &&
            std::abs(a.sign)==1., "initial.d: two_stream reference");
  } else if (c.shared.kind==SharedInput::jet) {
    require(profile=="inlet","initial.d: expected inlet");
  } else {
    if (c.shared.kind==SharedInput::bluff) {
      require(profile=="wake" && (file>>a.center>>a.width>>a.temperature),
              "initial.d: expected wake center, width and temperature");
    } else {
      // The same JL4 ring seeds either pressure convention. The field
      // initializer imports absolute pressure only for the IEM deck.
      const bool gas=c.mixing=="tcr" || (c.mixing=="iem" && c.compressible);
      require(profile=="annulus" && gas &&
              (file>>a.center>>a.radius>>a.width>>a.temperature>>a.phi) &&
              a.radius>0. && a.phi>0., "initial.d: expected JL4 annulus");
    }
    require(a.width>0. && a.temperature>0.,"invalid initial temperature or length");
  }
  require(!(file>>extra) && file.eof(),"initial.d: unexpected values");
  std::ifstream record(c.root/"initial.d");
  v.parameters<<"initial="<<record.rdbuf()<<'\n';
}

void read_primary(Values& v, CoastCase& c) {
  const auto dir=[&](const std::string& key) {
    return relative_path(v.get<std::string>("input."+key),key,!c.json);
  };
  const auto geo=dir("geodir"), res=dir("resdir");
  c.stats_out=dir("statdir");
  // The supported runtime names its files Decomp/config, Restart/restart.*.
  // statdir is the statistics directory, not a second flow restart path.
  require(geo=="Decomp" && res=="Restart" && c.stats_out=="Restart",
          "only the native Decomp and Restart layout is supported");
  c.decomp=c.root/geo;
  c.restart=c.root/res;
  c.restart_out=res;
  c.load_bal=v.get<bool>("input.load_bal");
  c.form=v.get<bool>("input.form");
  c.read_restart=v.get<bool>("input.read_restart");
  c.write_restart=v.get<bool>("input.write_restart");
  c.restart_regrid_replace_mesh=v.get<bool>("input.restart_regrid_replace_mesh");
  c.lstep=v.get<int>("input.lstep");
  c.stepsave=v.get<int>("input.stepsave");
  c.stepplot=v.get<int>("input.stepplot");
  c.sgs_viscosity=v.get<std::string>("input.sgs_viscosity");
  c.dyn_restart_stress=v.get<bool>("input.dyn_restart_stress");
  c.cs0=v.get<float>("input.cs0");
  c.turbstat=v.get<bool>("input.turbstat");
  c.turbread=v.get<bool>("input.turbread");
  c.statistics_start_step=v.get<int>("input.statistics_start_step");
  require(!v.get<bool>("input.reserved"),"reserved input switch is enabled");
  c.itnum=v.get<int>("input.itnum");
  c.tlast=v.get<float>("input.tlast");
  c.nskip=v.get<int>("input.nskip");
  c.cflmin=v.get<float>("input.cflmin");
  c.cflmax=v.get<float>("input.cflmax");
  c.cfl_ok=v.get<float>("input.cfl_ok");
  c.texec=v.get<float>("input.texec");
  c.rhoair=v.get<float>("input.rhoair");
  c.rhojet=v.get<float>("input.rhojet");
  c.visco=v.get<float>("input.visco");
  c.pressure=v.get<float>("input.pressure");
  std::size_t slot=0;
  for (const std::string name : {"u","v","w","dp","z","h","pdf"}) {
    c.icycl[slot]=v.get<int>("input."+name+"_cycles");
    c.tol[slot]=v.get<float>("input."+name+"_tol");
    require(c.icycl[slot]>=0 && c.tol[slot]>0,"invalid iterations or tolerance for "+name);
    ++slot;
  }
  c.fuel_name=v.get<std::string>("input.fuel");
  c.mechanism=v.get<std::string>("input.mechanism");
  const bool spray=c.spray();
  for (std::size_t i=0; i<c.icycl.size(); ++i) {
    // This spray deck transports Z and h in the PDF system only.
    const bool inactive=(spray || c.shared) && (i==4 || i==5);
    require(inactive ? c.icycl[i]==0 : c.icycl[i]>0,"unsupported flow/PDF cycle count");
  }
  c.co2_content=v.get<float>("input.co2_content");
  c.h2_content=v.get<float>("input.h2_content");
  c.burn=v.get<bool>("input.burn");
  c.chemkin_format=v.get<bool>("input.chemkin_format");
  c.solver=v.get<std::string>("input.solver");
  c.pdf=v.get<bool>("input.pdf");
  c.fields=v.get<int>("input.fields");
  c.read_pdf=v.get<bool>("input.read_pdf");
  c.write_pdf=v.get<bool>("input.write_pdf");
  c.noise_reduction=v.get<bool>("input.noise_reduction");
  c.species_output=v.get<std::string>("input.species_output");
  c.read_heat_release_rate=v.get<bool>("input.read_heat_release_rate");
  c.radiate=v.get<bool>("input.radiate");
  c.ignite=v.get<bool>("input.ignite");
  c.phase_averaging=v.get<bool>("input.phase_averaging");
  c.restart_phase_averaging=v.get<bool>("input.restart_phase_averaging");
  c.frequency=v.get<float>("input.frequency");
  c.start_time=v.get<float>("input.start_time");
  c.compressible=v.get<bool>("input.compressible");
  c.sigma=v.get<float>("input.sigma");
  c.length=v.get<float>("input.length");
  c.mixing=lower(v.get<std::string>("input.mixing"));
  c.cd_mode=lower(v.get<std::string>("input.cd_mode"));
  c.cd=v.get<float>("input.cd");
  if (spray) {
    require(!c.compressible && c.mixing=="tcr" && c.cd_mode=="dynamic" &&
            lower(v.get<std::string>("input.variant"))=="cdphyso",
            "expected low-Mach dynamic CD-PhySO TCR");
  } else if (c.mixing=="tcr") {
    require(!c.compressible && lower(v.get<std::string>("input.variant"))=="thesis",
            "expected low-Mach thesis TCR");
    int scheme=0;
    require((std::ifstream(c.root/"tcr_scheme_d.d")>>scheme>>c.tcr_scale) && scheme==1 &&
            c.tcr_scale>0. && (std::ifstream(c.root/"tcr_da_selection.d")>>c.tcr_da) &&
            c.tcr_da>0. && (std::ifstream(c.root/"tcr_weak_rate.d")>>c.tcr_weak) &&
            c.tcr_weak>=0. && !std::filesystem::exists(c.root/"tcr_progress.d"),
            "expected Scheme D scale, Da and weak-rate settings and default progress mapping");
    v.parameters<<"tcr.scale="<<c.tcr_scale<<"\ntcr.da="<<c.tcr_da<<"\ntcr.weak="<<c.tcr_weak<<'\n';
  }

  require(c.read_restart==c.read_pdf && !c.load_bal && !c.restart_regrid_replace_mesh &&
          c.form,"expected paired flow and PDF inputs without remapping");
  if (!c.read_restart) read_initial(v,c);
  require(c.write_restart==c.write_pdf,"a restartable reacting case requires paired flow/PDF saves");
  require(c.lstep>0 && c.itnum>0 && c.stepsave>0 && c.stepplot>0 && c.tlast>0,
          "invalid lstep, itnum, stepsave, stepplot or tlast");
  require(c.cflmin>=0 && c.cflmin<=c.cfl_ok && c.cfl_ok<=c.cflmax && c.cfl_ok>0,
          "invalid CFL interval or target");
  const bool lilly=c.shared && c.sgs_viscosity=="dyn_stress_lilly";
  require((lilly || c.sgs_viscosity==(spray ? "smagorinsky" : "vreman")) && c.cs0>0 &&
          !c.dyn_restart_stress && (c.compressible || c.mixing=="tcr"),
          "unsupported flow or SGS model");
  require(c.pressure>0 && c.visco>0 && c.rhoair>0 && c.rhojet>0 && c.length>0,
          "invalid reference state or boundary length");
  if (c.shared) {
    require(c.compressible && c.mixing=="iem" && c.burn && c.solver=="vode" &&
            c.co2_content==0 && (c.h2_content==0 || c.h2_content==1) && !c.turbread &&
            !c.turbstat,"unsupported shared LES controls");
    for (auto name:{c.fuel_name,c.mechanism})
      require(!name.empty() && name.find_first_not_of(
          "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-")==std::string::npos,
          "invalid mechanism component");
  } else require((spray ? !c.chemkin_format :
           c.fuel_name=="methane" && c.mechanism=="jl4" && c.chemkin_format) &&
          c.burn && c.solver=="vode" && c.co2_content==0 && c.h2_content==0,
          "expected linked JL4 or a built-in four-step kerosene spray mechanism");
  require(c.pdf && c.fields==JlSpecies::fields && c.noise_reduction &&
          (c.mixing=="iem" || c.mixing=="tcr") &&
          (spray || c.cd_mode=="manual") && c.cd>0,"unsupported PDF fields or mixing controls");
  require((!c.turbread || c.turbstat) && c.statistics_start_step>=0 && !c.phase_averaging &&
          !c.restart_phase_averaging,"unsupported statistics or phase averaging");
  require(!c.read_heat_release_rate && !c.radiate && !c.ignite &&
          c.species_output=="mass_fraction","unsupported heat, ignition or species output controls");
  c.fuel=c.root/"Fuels"/c.fuel_name/c.mechanism;
}

void read_shared(Values& v,CoastCase& c) {
  auto& a=c.shared;
  const bool bluff=a.kind==SharedInput::bluff;
  const std::string prefix=bluff ? "bluff_shared_control." :
                           a.kind==SharedInput::jet ? "j12." : "research_shared.";
  const char* file=bluff ? "bluff_shared.d" :
                   a.kind==SharedInput::jet ? "j12_shared.d" : "research_shared.d";
  Records(c.root/file).named(v);
  a.tcr=v.get<bool>(prefix+"shared_tcr");
  a.first=v.get<int>(prefix+"start_step");
  a.dt=v.get<float>(prefix+"fixed_dt");
  a.snapshot=v.get<int>(prefix+"snapshot_every");
  v.get<bool>(prefix+"diagnostics");
  if (!bluff) {
    require(v.get<bool>(prefix+"shared_enabled") && !v.get<bool>(prefix+"halo_diagnostic_only"),
            "expected a shared LES continuation");
    v.get<bool>(prefix+"transport_trace");
    a.refine=v.get<int>(prefix+"wiener_refine_factor");
    a.rounds=v.get<int>(prefix+"halo_exchange_rounds");
    require(v.get<std::string>("models.pdf_wiener_model")=="schmidt" &&
            v.get<float>("models.pdf_wiener_sct")==.7f &&
            v.get<float>("models.pdf_wiener_sc_mol")==.7f,"unsupported Wiener scaling");
  } else {
    a.start_time=v.get<double>(prefix+"start_time");
    v.get<int>(prefix+"mid_steps");
    v.get<int>(prefix+"window_steps");
    Records(c.root/"bluff_native.d").named(v);
    require(!v.get<bool>("bluff_native_control.zero_only") &&
            v.get<bool>("bluff_native_control.native_restore")==c.read_restart &&
            v.get<float>("bluff_native_control.fixed_dt")==a.dt,"bluff history mismatch");
  }
  a.seed=v.get<int>("models.tcr_wiener_counter_seed");
  require(c.read_restart || (a.first==0 && a.start_time==0.),"fresh LES history must start at zero");
  require(a.first>=0 && a.dt>0 && a.snapshot>0 && a.rounds>=1 && a.rounds<=8 &&
          (a.refine==1 || a.refine==2 || a.refine==4),"invalid shared time or stencil");
  require(v.get<bool>("models.legacy_pdf_compatibility"),"expected legacy PDF format");
  for (std::string name:{"tcr_root_transport","tcr_root_scientific_gate","tcr_root_source_control",
                         "tcr_root_spatial_transport","tcr_root_restart_readback_check",
                         "tcr_root_operator_budget","tcr_pdf_restart_respread"}) {
    auto key="models."+name;
    if (v.items.count(key)) require(!v.get<bool>(key),"unrecognized shared model extension "+name);
  }
  c.pressure_solver_backend=v.get<std::string>("models.pressure_solver_backend");
  if (v.items.count("models.pressure_solver_fallback"))
    require(v.get<std::string>("models.pressure_solver_fallback")=="none","pressure fallback");
  if (v.items.count("models.pressure_solver_report_frequency"))
    c.pressure_solver_report_frequency=v.get<int>("models.pressure_solver_report_frequency");
  require(c.pressure_solver_backend=="legacy_iccg" ||
          c.pressure_solver_backend=="hypre_ij_boomeramg","unknown LES pressure backend");
  c.high_mach_tvd_threshold=.6f;
  c.screen_file="screen";
  c.log_dir="Log";
  c.info_dir="Info";
  c.performance_monitor=true;
  c.boundary=c.root/"boundary_conditions.d";
  c.vtk=c.root/"vtk_output.d";
  std::string tag;
  require((std::ifstream(c.decomp/"config")>>tag>>c.ranks) && tag=="Globals:" &&
          c.ranks>0 && c.ranks<=1000,"missing decomposition");
  c.blocks_x=c.ranks;
  c.blocks_z=1;
  c.parameters=v.parameters.str();
  v.done();
}

void read_controls(Values& v, CoastCase& c) {
  c.rank_info=v.get<bool>("output_control.rank_info");
  c.parallel_info=v.get<bool>("output_control.parallel_info");
  auto output=[&](const std::string& key, const std::string& fallback) {
    auto path=v.get<std::string>("output_control."+key);
    return relative_path(path.empty() ? fallback : path,key);
  };
  c.log_dir=output("log_dir","Log");
  c.info_dir=output("info_dir","Info");
  c.screen_file=output("screen_file","Log/screen");
  if (c.spray()) {
    // This deck omits time_control and the legacy velocity clip. Preserve
    // the reported defaults and the original relaxation data for comparison.
    c.time_step_max=-1.f;
    c.time_step_growth_limit=1.25f;
    c.mach_velocity_limit_enabled=true;
    c.mach_velocity_limit=.9f;
    c.high_mach_tvd_threshold=.6f;
    const std::string prefix="flow_control.mach_relaxation_";
    c.inactive[prefix+"enabled"]=v.get<bool>(prefix+"enabled");
    for (const char* key : {"target","time","gamma"})
      c.inactive[prefix+key]=v.get<double>(prefix+key);
  } else {
    c.time_step_cap_enabled=v.get<bool>("time_control.time_step_cap_enabled");
    c.time_step_max=v.get<float>("time_control.time_step_max");
    c.time_step_growth_limit=std::clamp(v.get<float>("time_control.time_step_growth_limit"),
                                        1.f,10.f);
    if (c.time_step_max<=0.f) {
      c.time_step_cap_enabled=false;
      c.time_step_max=-1.f;
    }
    c.mach_velocity_limit_enabled=v.get<bool>("flow_control.mach_velocity_limit_enabled");
    c.mach_velocity_limit=v.get<float>("flow_control.mach_velocity_limit");
    c.high_mach_tvd_threshold=v.get<float>("flow_control.high_mach_tvd_threshold");
  }
  c.debug_mode=v.get<bool>("debug_control.debug_mode");
  c.debug_hooks=v.get<bool>("debug_control.debug_hooks");
  c.debug_io=v.get<bool>("debug_control.debug_io");
  c.debug_boundary=v.get<bool>("debug_control.debug_boundary");
  c.debug_ibm=v.get<bool>("debug_control.debug_ibm");
  c.debug_spray=v.get<bool>("debug_control.debug_spray");
}

void read_models(Values& v, CoastCase& c) {
  c.performance_monitor=v.get<bool>("models.performance_monitor");
  c.acceleration=v.get<std::string>("models.chemistry_acceleration");
  c.integrator=v.get<std::string>("models.chemistry_integrator");
  c.rhs_backend=v.get<std::string>("models.chemistry_rhs_backend");
  c.jacobian_backend=v.get<std::string>("models.chemistry_jacobian_backend");
  c.dvode_mf=v.get<int>("models.chemistry_dvode_mf");
  c.dvode_fallback_mf22=v.get<bool>("models.chemistry_dvode_fallback_mf22");
  const bool spray=c.spray();
  if (!spray) {
    c.ode_detail_report_frequency=v.get<int>("models.chemistry_ode_detail_report_frequency");
    c.vode_initial_step_fraction=v.get<double>("models.chemistry_vode_initial_step_fraction");
    c.vode_max_internal_steps=v.get<int>("models.chemistry_vode_max_internal_steps");
  }
  c.pressure_solver_backend=v.get<std::string>("models.pressure_solver_backend");
  c.pressure_solver_fallback=v.get<std::string>("models.pressure_solver_fallback");
  c.pressure_solver_report_frequency=v.get<int>("models.pressure_solver_report_frequency");
  require(c.acceleration=="off" && c.integrator=="dvode" && c.rhs_backend=="coast_legacy" &&
          c.jacobian_backend=="internal_finite_difference" && c.dvode_mf==22 &&
          c.vode_initial_step_fraction==0. && c.vode_max_internal_steps==0,
          "unsupported chemistry backend or DVODE controls");
  const bool ij=c.pressure_solver_backend=="hypre_ij_boomeramg";
  require((ij ? !c.compressible : (!spray && c.pressure_solver_backend=="legacy_iccg")) &&
          c.pressure_solver_fallback=="none","unsupported pressure backend or fallback");
// Retain the archive backend tag in the case identity. The single-device
  // executable uses its own pressure operator and never calls CPU IJ.
#if !defined(HUNDUN_COAST_IJ) && !defined(HUNDUN_CUDA_RUNNER)
  require(!ij,"hypre_ij_boomeramg requires a build with the COAST IJ library");
#endif

  if (spray) {
    require(v.get<bool>("models.legacy_pdf_compatibility") &&
            v.get<double>("models.chemistry_heat_release_scale")==1.,
            "unsupported spray PDF layout or heat release scale");
    c.seed[0]=v.get<int>("models.tcr_wiener_counter_seed");
    for (const std::string key : {"tcr_pdf_restart_respread","tcr_chemistry_pdf_conditioning_model",
         "tcr_chemistry_progress_cap_model","tcr_root_transport","tcr_root_scientific_gate",
         "tcr_root_source_control","tcr_root_spatial_transport","tcr_root_restart_readback_check",
         "tcr_root_operator_budget","chemistry_initial_guess_enabled","chemistry_cache_low_activity_bypass"}) {
      require(!v.get<bool>("models."+key),"unsupported enabled spray control "+key);
      c.inactive[key]=false;
    }
    return;
  }

  // None of these modes may silently change the active solver.
  for (const std::string key : {"tcr_chemistry_progress_cap_model","tcr_root_transport",
       "tcr_root_scientific_gate","tcr_root_source_control","tcr_root_spatial_transport",
       "tcr_root_restart_readback_check","tcr_root_operator_budget","chemistry_spatial_gate",
       "chemistry_initial_guess_enabled","chemistry_cache_low_activity_bypass",
       "pressure_hypre_cache_enabled"}) {
    if (c.mixing=="tcr") {
      if (key=="tcr_root_transport") {
        require(v.get<std::string>("models."+key)=="validated","expected validated root transport");
        continue;
      }
      if (key=="tcr_root_scientific_gate" || key=="tcr_root_restart_readback_check") {
        require(v.get<bool>("models."+key),"missing TCR guard "+key);
        continue;
      }
    }
    require(!v.get<bool>("models."+key),"unsupported enabled control "+key);
    c.inactive[key]=false;
  }
  for (const std::string key : {"tcr_pasr_tau_c_mode","tcr_pasr_tau_m_mode",
       "chemistry_initial_guess_mode","pressure_multigrid_kind","pressure_hypre_struct_solver"})
    c.inactive[key]=v.get<std::string>("models."+key);
  for (const std::string key : {"tcr_chemistry_progress_cap_report_frequency",
       "chemistry_cache_size","chemistry_cache_report_frequency",
       "chemistry_initial_guess_report_frequency"})
    c.inactive[key]=v.get<int>("models."+key);
  for (const std::string key : {"tcr_chemistry_progress_cap_strength",
       "tcr_chemistry_progress_cap_lambda_min","tcr_pasr_lambda_min","tcr_pasr_lambda_max",
       "tcr_root_z_value","chemistry_cache_tolerance","chemistry_cache_species_tolerance",
       "chemistry_cache_density_tolerance","chemistry_cache_dt_tolerance",
       "chemistry_cache_min_temperature","chemistry_cache_low_activity_temperature",
       "chemistry_cache_mass_tolerance","chemistry_cache_negative_tolerance",
       "chemistry_cache_max_delta","chemistry_initial_guess_vode_step_fraction",
       "chemistry_initial_guess_temperature_delta_limit",
       "chemistry_initial_guess_species_delta_limit","chemistry_initial_guess_mass_tolerance",
       "chemistry_initial_guess_negative_tolerance"})
    c.inactive[key]=v.get<double>("models."+key);
  c.inactive["chemistry_initial_guess_fallback_to_detail_on_reject"]=
      v.get<bool>("models.chemistry_initial_guess_fallback_to_detail_on_reject");
}

void read_topology(CoastCase& c) {
  Records identity(c.runtime/"mesh_identity.txt");
  require(identity.next()==Words{"COAST_RUNTIME_MESH_IDENTITY","1"},
          "unsupported runtime mesh identity");
  std::set<std::string> seen;
  bool retained=false;
  for (;;) {
    const auto words=identity.next();
    if (words.empty() || words[0]=="source_identity_begin") break;
    const auto& key=words[0];
    if (key=="marker_mode") retained=words==Words{"marker_mode","retained_authoritative_runtime_marker"};
    if (key!="ranks" && key!="rank_count" && key!="grid" && key!="aligned_factors" &&
        key!="nonmatching_interfaces") continue;
    require(seen.insert(key).second,identity.at+" repeated "+key);
    const bool triple=key=="grid" || key=="aligned_factors";
    require(words.size()==(triple ? 4U : 2U),identity.at+" invalid "+key);
    if (key=="nonmatching_interfaces") {
      require(!Value{identity.at,words[1]}.as<bool>(),identity.at+" nonmatching mesh");
      continue;
    }
    auto number=[&](std::size_t i) {
      const int n=Value{identity.at,words[i]}.as<int>();
      require(n>0,identity.at+" invalid "+key);
      return n;
    };
    if (!triple) {
      const int ranks=number(1);
      require(!c.ranks || c.ranks==ranks,identity.at+" inconsistent rank counts");
      c.ranks=ranks;
    } else if (key=="grid") {
      c.grid={number(1),number(2),number(3)};
    } else {
      c.blocks_x=number(1);
      require(number(2)==1,identity.at+" unsupported y decomposition");
      c.blocks_z=number(3);
    }
  }
  require(c.ranks>0 && seen.count("grid") && seen.count("nonmatching_interfaces"),
          identity.name+" missing aligned decomposition");
  Records config(c.decomp/"config");
  const auto words=config.next();
  require(words.size()>=6 && words[0]=="Globals:" && words[2]==":" &&
          Value{config.at,words[1]}.as<int>()==c.ranks,config.name+" invalid global rank count");
  for (std::size_t i=0; i<c.grid.size(); ++i)
    require(Value{config.at,words[3+i]}.as<int>()==1LL+c.grid[i],
            config.at+" global vertex counts disagree with cell grid");
  if (retained && !seen.count("aligned_factors")) {
    // Original retained-marker meshes predate the lineage and interface
    // sidecars. The first x row of Decomp determines the number of blocks.
    int width=0;
    while (width<c.grid[0] && c.blocks_x<c.ranks) {
      const auto row=config.next();
      require(row.size()==9 && row[0]=="Domains:" && row[2]==":" &&
              Value{config.at,row[1]}.as<int>()==c.blocks_x && row[3]=="2",
              config.at+" invalid retained domain");
      const int last=Value{config.at,row[4]}.as<int>();
      require(last>=3 && last<=c.grid[0]+1,config.at+" invalid retained width");
      width+=last-1;
      ++c.blocks_x;
    }
    require(width==c.grid[0] && c.blocks_x>0,config.at+" incomplete retained x row");
    c.blocks_z=c.ranks/c.blocks_x;
  }
  require(static_cast<long long>(c.blocks_x)*c.blocks_z==c.ranks,
          identity.name+" inconsistent aligned decomposition");
}

void read_mesh_controls(CoastCase& c) {
  Values v;
  Records(c.ibm).named(v);
  require(!v.get<bool>("mesh_control.enabled") && !v.get<bool>("mesh_regrid.enabled") &&
          !v.get<bool>("mesh5_auto_refine.enabled"),"mesh generation or regridding is enabled");
  require(v.get<std::string>("mesh_runtime.mesh_source")=="runtime_conformal" &&
          !v.get<bool>("mesh_runtime.allow_run_from_decomp"),"expected runtime_conformal mesh");
  // The runtime mesh owns the marker. The legacy cache flag is used by
  // the Fortran reader only if a runtime mesh has not been activated.
  const bool legacy_cache=v.get<bool>("ibm_control.read_mesh_cache");
  if (!legacy_cache) c.mesh_options.emplace("ibm_control.read_mesh_cache","false");
  require(v.get<bool>("ibm_control.enabled") && !v.get<bool>("ibm_control.solid_model") &&
          !v.get<bool>("ibm_control.spray_mesh") && v.get<bool>("ibm_control.orthogonality") &&
          !v.get<bool>("ibm_control.write_mesh_cache") &&
          !v.get<bool>("ibm_control.fix_holes"),"unsupported IBM mesh options");
  c.export_decomp=v.get<bool>("mesh_runtime.export_decomp");
  c.validate_decomp_export=v.get<bool>("mesh_runtime.validate_decomp_export");
  c.require_mesh_manifest_match=v.get<bool>("mesh_runtime.require_mesh_manifest_match");
  c.normal_mode=v.get<int>("ibm_control.normal_mode");
  c.wall_damping=v.get<bool>("ibm_control.wall_damping");
  c.wall_target_cfl=v.get<float>("ibm_control.wall_target_cfl");
  c.wall_max_multiplier=v.get<float>("ibm_control.wall_max_multiplier");
  c.geometry=c.root/relative_path(v.get<std::string>("ibm_control.geometry"),"geometry");
  require(c.normal_mode==1 && !c.wall_damping,"unsupported IBM normal mode or wall damping");
  // Generation settings describe the original geometry. The active grid and
  // rank count come from the runtime identity and are checked against Decomp.
  for (const auto& [key,value] : v.items) c.mesh_options.emplace(key,value.text);
}

void read_spray_mesh(CoastCase& c) {
  Values v;
  Records(c.ibm).named(v);
  const auto source=v.get<std::string>("mesh_runtime.mesh_source");
  require(source=="legacy_decomp" && v.get<bool>("mesh_runtime.allow_run_from_decomp"),
          "expected the original Decomp mesh for the spray restart");
  c.mesh_options.emplace("mesh_runtime.mesh_source",source);
  c.geometry=c.root/relative_path(v.get<std::string>("ibm_control.geometry"),"geometry");
  c.normal_mode=v.get<int>("ibm_control.normal_mode");
  const int axis=v.get<int>("ibm_control.scan_direction");
  require(axis==3 && c.normal_mode==1 && v.get<bool>("ibm_control.enabled") &&
          !v.get<bool>("ibm_control.solid_model") && v.get<bool>("ibm_control.orthogonality") &&
          !v.get<bool>("ibm_control.read_mesh_cache") && !v.get<bool>("ibm_control.write_mesh_cache") &&
          !v.get<bool>("ibm_control.spray_mesh") && !v.get<bool>("ibm_control.fix_holes"),
          "unsupported spray IBM scan or mesh options");
  c.mesh_options.emplace("ibm_control.scan_direction",std::to_string(axis));
  v.done();
  // Globals can have overflowing display widths (****). Only the rank
  // count is meaningful here. The Decomp reader owns the directed ranges.
  Records config(c.decomp/"config");
  const auto row=config.next();
  require(row.size()>=6 && row[0]=="Globals:" && row[2]==":",config.at+" missing Globals");
  c.ranks=Value{config.at,row[1]}.as<int>();
  require(c.ranks>0,config.at+" invalid rank count");
  for (const auto& file : {c.geometry,c.root/"spray.d"})
    require(fs::is_regular_file(file),"missing "+file.string());
}

void read_companions(CoastCase& c) {
  c.runtime=c.root/"runtime_mesh";
  c.boundary=c.root/"boundary_conditions.d";
  c.ibm=c.root/"ibm_mesh.d";
  c.vtk=c.root/"vtk_output.d";
  const bool spray=c.spray();
  if (spray) {
    read_spray_mesh(c);
  } else {
    read_topology(c);
    read_mesh_controls(c);
  }
  // The corresponding readers own boundary selectors, VTK field names,
  // CHEMKIN data and rank-local restart records.
  if (c.read_restart) require(fs::is_directory(c.restart),"missing "+c.restart.string());
  else require(c.time_step_cap_enabled && c.time_step_max>0.,
               "zero-time JL4 start needs a positive step ceiling");
  for (const auto& file : {c.boundary,c.vtk,c.fuel/"chemistry.d",c.fuel/"therm.d"})
    require(fs::is_regular_file(file),"missing "+file.string());

  if (!spray) {
    require(fs::is_regular_file(c.fuel/"linkfile.d"),"missing "+(c.fuel/"linkfile.d").string());
    Records seeds(c.root/"rng_seed.d");
    std::size_t count=0;
    for (;;) {
      const auto words=seeds.next();
      if (words.empty()) break;
      for (const auto& word : words) {
        require(count<c.seed.size(),seeds.at+" excess seed values");
        c.seed[count++]=Value{seeds.at,word}.as<int>();
      }
    }
    require(count==c.seed.size(),seeds.name+" incomplete random seed");
  }

  Records probe(c.root/"probe.d");
  const auto row=probe.fourth();
  require(row.size()==2,probe.name+" expected probe controls in record 4");
  c.probe=Value{probe.at,row[0]}.as<bool>();
  c.probe_step=Value{probe.at,row[1]}.as<int>();
  if (c.probe) {
    const auto size=probe.next();
    require(size.size()==1 && c.probe_step>0,probe.at+" expected number of probes and positive interval");
    const int count=Value{probe.at,size[0]}.as<int>();
    require(count>0 && count<=99,probe.at+" probe index must fit two digits");
    const auto resume=probe.next();
    require(resume.size()==1,probe.at+" missing probe append flag");
    c.read_probes=Value{probe.at,resume[0]}.as<bool>();
    c.probes.resize(count);
    for (auto& point:c.probes) {
      const auto xyz=probe.next();
      require(xyz.size()==3,probe.at+" expected probe x y z in metres");
      for (int j=0;j<3;++j) point[j]=Value{probe.at,xyz[j]}.as<double>();
    }
  }
  if (fs::exists(c.root/"spark.d")) {
    Records spark(c.root/"spark.d");
    const auto enable=spark.fourth();
    require(enable.size()==1,spark.name+" expected spark switch in record 4");
    c.spark=Value{spark.at,enable[0]}.as<bool>();
    require(!c.spark,spark.at+" active sparks unsupported");
  }
  if (fs::exists(c.root/"hot_seed.d")) {
    Records hot(c.root/"hot_seed.d");
    require(hot.next()==Words{"COAST_HOT_SEED_V1"},hot.name+" unsupported header");
    const auto enable=hot.next();
    require(enable.size()==1,hot.name+" missing hot seed switch");
    c.hot_seed=Value{hot.at,enable[0]}.as<bool>();
    require(!c.hot_seed,hot.at+" active hot seed unsupported");
  }
  if (fs::exists(c.root/"outlet_relaxation.d")) {
    Values v;
    Records(c.root/"outlet_relaxation.d").named(v);
    c.outlet_relaxation=v.get<bool>("outlet_relaxation.enabled");
    c.y_start=v.get<float>("outlet_relaxation.y_start");
    c.y_full=v.get<float>("outlet_relaxation.y_full");
    c.strength=v.get<float>("outlet_relaxation.strength");
    v.done();
    require(!c.outlet_relaxation,"active outlet relaxation unsupported");
  }
  require(spray || !fs::exists(c.root/"spray.d"),"spray.d is unsupported on the JL4 path");
}

}  // namespace

int CoastCase::target_step(int initial_step) const {
  require(initial_step>=0 && lstep>0 && lstep<=std::numeric_limits<int>::max()-initial_step,
          "invalid restart step or lstep overflow");
  return initial_step+lstep;
}

int CoastCase::cycles(int slot) const {
  const int stride=shared ? int(species.size())+1 : JlSpecies::components;
  require(slot>=0 && slot<PdfPlan::flow+(fields+1)*stride,"invalid transport slot");
  if (pdf && slot==5) return 0;
  return icycl[std::size_t(std::min(slot,6))];
}

float CoastCase::tolerance(int slot) const {
  const int stride=shared ? int(species.size())+1 : JlSpecies::components;
  require(slot>=0 && slot<PdfPlan::flow+(fields+1)*stride,"invalid transport slot");
  return tol[std::size_t(std::min(slot,6))];
}

bool is_coast_json(const Path& file) {
  const auto doc=read_document(file);
  auto* root=yyjson_doc_get_root(doc.get());
  return coupled_case(root) || release_case(root) || yyjson_equals_str(yyjson_obj_get(root,"format"),"coast-jl4-iem");
}

// The CLI, application API and partition runner must agree before any
// rank opens a mesh. A named file wins. Use the same directory precedence
// as the historical CLI, retaining the product JSON schema separately.
CaseSource case_source(const Path& root) {
  Path file=root;
  if (fs::is_directory(root)) {
    if (fs::exists(root/"input.d")) file/="input.d";
    else if (fs::exists(root/"coast.in")) file/="coast.in";
    else if (fs::is_regular_file(root/"case.json")) file/="case.json";
    else return {root,CaseSource::product};
  }
  if (file.filename()=="coast.in") {
    const auto dir=file.has_parent_path()?file.parent_path():Path(".");
    return {dir,CaseSource::partitions};
  }
  if (file.filename()=="input.d" ||
      (file.extension()==".json" && fs::is_regular_file(file) && is_coast_json(file)))
    return {file,CaseSource::deck};
  return {root,CaseSource::product};
}

CoastCase read_coast_input(const Path& input) {
  CoastCase c;
  c.input=fs::absolute(input.empty() ? Path(".") : input).lexically_normal();
  if (fs::is_directory(c.input)) {
    const auto source=case_source(c.input);
    require(source.kind==CaseSource::deck,c.input.string()+" expected a physical deck");
    c.input=source.input;
  }
  c.json=c.input.extension()==".json";
  c.root=c.input.parent_path();
  require(c.json || c.input.filename()=="input.d","expected input.d or a COAST JSON file");
  try {
    if (!c.json) {
      auto detect=[&](const char* file,SharedInput::Kind kind) {
        if (!fs::is_regular_file(c.root/file)) return;
        require(!c.shared,"ambiguous LES history controls");
        c.shared.kind=kind;
      };
      detect("j12_shared.d",SharedInput::jet);
      detect("research_shared.d",SharedInput::paired);
      detect("bluff_shared.d",SharedInput::bluff);
    }
    auto values=c.json ? read_json(c.input,c) : read_deck(c.input,c.shared);
    auto& control=c.activation;
    if (values.items.count("chemistry.temperature_min_k")) {
      control.min_explicit=true;
      control.range.minimum_k=values.get<double>("chemistry.temperature_min_k");
    }
    if (values.items.count("chemistry.temperature_max_k")) {
      control.max_explicit=true;
      control.range.maximum_k=values.get<double>("chemistry.temperature_max_k");
    }
    require(control.valid(),"expected finite 0 < chemistry.temperature_min_k < chemistry.temperature_max_k");
    read_primary(values,c);
    if (c.shared) {
      read_shared(values,c);
      return c;
    }
    read_controls(values,c);
    read_models(values,c);
    values.done();
    if (!c.feed.composition.empty()) {
      values.parameters<<"fuel.basis="<<c.feed.basis<<'\n';
      for (const auto& part:c.feed.composition)
        values.parameters<<"fuel.composition."<<part.first<<'='<<part.second<<'\n';
    }
    if (c.backend!="native") values.parameters<<"chemistry.backend="<<c.backend<<'\n';
    c.parameters=values.parameters.str();
    read_companions(c);
  } catch (const std::runtime_error& error) {
    throw std::runtime_error(c.input.string()+" "+error.what());
  }
  return c;
}

}  // namespace hundun::detail
