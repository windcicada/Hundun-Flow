// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Year.M: 2026.09
#include "app.hpp"
#include "io_combustor_detail.hpp"
#include <charconv>
#include <stdexcept>
#include "io_coast_case_detail.hpp"
#include <cstdio>
#include "io_output_detail.hpp"
#include "yyjson.h"

#include <fstream>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <map>
#include <set>
#include <sstream>

namespace hundun {
namespace {
constexpr std::uint32_t kRunInput=10510U;
constexpr std::size_t kRunLimit=1024U*1024U;
struct Document {
  yyjson_doc* value{};
  ~Document(){yyjson_doc_free(value);}
};
Status run_tokens(const std::filesystem::path& file, const std::string& case_root,
                  std::vector<std::string>& tokens) {
  std::ifstream input(file,std::ios::binary|std::ios::ate);
  if(!input) return {StatusCode::io_failure,kRunInput};
  const auto size=input.tellg();
  if(size<=0 || size>static_cast<std::streamoff>(kRunLimit))
    return {StatusCode::invalid_case,kRunInput};
  std::string text(static_cast<std::size_t>(size),'\0');
  input.seekg(0);
  if(!input.read(text.data(),size))return {StatusCode::io_failure,kRunInput};
  Document doc{yyjson_read(text.data(),text.size(),0)};
  auto* root=doc.value ? yyjson_doc_get_root(doc.value) : nullptr;
  if(!yyjson_is_obj(root))return {StatusCode::invalid_case,kRunInput};
  std::set<std::string> keys;
  std::size_t idx,max;
  yyjson_val *key,*value;
  const std::set<std::string> allowed{"mode","steps","end_time","output","restart","output_interval",
      "restart_interval","monitor_interval","diagnostics_interval","max_dt","initial_state","initial_regions","initial_field","visit_format"};
  yyjson_obj_foreach(root,idx,max,key,value) {
    const std::string name(yyjson_get_str(key),yyjson_get_len(key));
    if(!allowed.count(name) || !keys.insert(name).second)
      return {StatusCode::invalid_case,kRunInput};
  }
  const auto string_value=[](yyjson_val* v,std::string& out) {
    if(!yyjson_is_str(v) || yyjson_get_len(v)==0)return false;
    out.assign(yyjson_get_str(v),yyjson_get_len(v));
    return out.find('\0')==std::string::npos;
  };
  std::string mode,output,restart;
  if(!string_value(yyjson_obj_get(root,"mode"),mode) ||
     (mode!="new" && mode!="restart") ||
     !string_value(yyjson_obj_get(root,"output"),output))
    return {StatusCode::invalid_case,kRunInput};
  if(mode=="restart") {
    if(!string_value(yyjson_obj_get(root,"restart"),restart) || keys.count("initial_state"))
      return {StatusCode::invalid_case,kRunInput};
  } else if(keys.count("restart")) return {StatusCode::invalid_case,kRunInput};
  auto* steps=yyjson_obj_get(root,"steps");
  auto* end_time=yyjson_obj_get(root,"end_time");
  if((steps && (!yyjson_is_uint(steps) || yyjson_get_uint(steps)==0)) ||
     (!steps && !end_time) || (end_time && (!yyjson_is_num(end_time) ||
       !std::isfinite(yyjson_get_num(end_time)) || yyjson_get_num(end_time)<=0)))
    return {StatusCode::invalid_case,kRunInput};
  const auto path=[&](const std::string& name) {
    const std::filesystem::path p{name};
    return (p.is_absolute() ? p : file.parent_path()/p).lexically_normal().string();
  };
  tokens={"run",case_root,"--output",path(output),"--steps",std::to_string(steps ? yyjson_get_uint(steps) : INT64_MAX)};
  if(end_time) {
    std::ostringstream out;out<<std::setprecision(17)<<yyjson_get_num(end_time);
    tokens.push_back("--until");tokens.push_back(out.str());
  }
  if(mode=="restart") { tokens.push_back("--restart");tokens.push_back(path(restart)); }
  for(auto name:{"output_interval","restart_interval","monitor_interval","diagnostics_interval"}) {
    if(auto* v=yyjson_obj_get(root,name)) {
      if(!yyjson_is_uint(v))return {StatusCode::invalid_case,kRunInput};
      std::string flag=name;
      std::replace(flag.begin(),flag.end(),'_','-');
      tokens.push_back("--"+flag);tokens.push_back(std::to_string(yyjson_get_uint(v)));
    }
  }
  if(auto* v=yyjson_obj_get(root,"visit_format")) {
    std::string format;
    if(!string_value(v,format) || (format!="legacy" && format!="xml"))
      return {StatusCode::invalid_case,kRunInput};
    tokens.push_back("--visit-format");tokens.push_back(format);
  }
  if(auto* v=yyjson_obj_get(root,"max_dt")) {
    const double dt=yyjson_get_num(v);
    if(!yyjson_is_num(v) || !std::isfinite(dt) || dt<=0)
      return {StatusCode::invalid_case,kRunInput};
    std::ostringstream out;out<<std::setprecision(17)<<dt;
    tokens.push_back("--max-dt");tokens.push_back(out.str());
  }
  const auto append_initial=[&](yyjson_val* v,const char* option,std::size_t base) -> Status {
    if(!yyjson_is_arr(v) || yyjson_arr_size(v)<base || yyjson_arr_size(v)>base+kTransportedScalarLimit)
      return {StatusCode::invalid_case,kRunInput};
    std::ostringstream out;out<<std::setprecision(17);
    std::size_t i,count; yyjson_val* component;
    yyjson_arr_foreach(v,i,count,component) {
      if(!yyjson_is_num(component) || !std::isfinite(yyjson_get_num(component)))
        return {StatusCode::invalid_case,kRunInput};
      if(i)out<<',';
      out<<yyjson_get_num(component);
    }
    tokens.push_back(option);tokens.push_back(out.str());
    return {};
  };
  if(auto* v=yyjson_obj_get(root,"initial_field")) {
    std::string digest;
    if(mode!="new" || keys.count("initial_regions") || !string_value(v,digest)
       || digest.size()!=64 || digest.find_first_not_of("0123456789abcdef")!=std::string::npos)
      return {StatusCode::invalid_case,kRunInput};
    tokens.insert(tokens.end(),{"--initial-field",digest});
  }
  if(auto* v=yyjson_obj_get(root,"initial_state")) {
    auto status=append_initial(v,"--initial-state",5);
    if(!status) return status;
  }
  if(auto* boxes=yyjson_obj_get(root,"initial_regions")) {
    if(!keys.count("initial_state") || !yyjson_is_arr(boxes) ||
       yyjson_arr_size(boxes)==0 || yyjson_arr_size(boxes)>256)
      return {StatusCode::invalid_case,kRunInput};
    for(std::size_t i=0;i<yyjson_arr_size(boxes);++i) {
      auto status=append_initial(yyjson_arr_get(boxes,i),"--initial-region",7);
      if(!status) return status;
    }
  }
  return {};
}

namespace fs=std::filesystem;

// Readers validate the checkpoint and all physics/version identities. This
// resolves only the committed directory, never a screen or visualization step.
fs::path prepared_checkpoint(const fs::path& previous,bool generations,
                             const std::string& selected) {
  const auto base=previous/"Restart";
  if(generations) {
    if(!selected.empty())
      throw std::invalid_argument("--from-step needs numbered Restart/sN checkpoints");
    if(!fs::is_regular_file(base/"current"))
      throw std::invalid_argument("missing pressure checkpoint pointer "+(base/"current").string());
    return base;
  }
  if(!selected.empty()) {
    std::uint64_t step{};
    const auto* end=selected.data()+selected.size();
    const auto parsed=std::from_chars(selected.data(),end,step);
    if(parsed.ec!=std::errc{} || parsed.ptr!=end || !step)
      throw std::invalid_argument("--from-step must be a positive checkpoint number");
    const auto path=base/("s"+std::to_string(step));
    if(!fs::is_regular_file(path/"manifest"))
      throw std::invalid_argument("missing selected checkpoint manifest under "+path.string());
    return path;
  }
  std::uint64_t newest{};
  fs::path found;
  for(const auto& item:fs::directory_iterator(base)) {
    const auto name=item.path().filename().string();
    if(name.size()<2 || name[0]!='s' || !item.is_directory()) continue;
    std::uint64_t step{};
    const auto* end=name.data()+name.size();
    const auto parsed=std::from_chars(name.data()+1,end,step);
    if(parsed.ec!=std::errc{} || parsed.ptr!=end || name!="s"+std::to_string(step)) continue;
    if(found.empty() || step>newest) {
      newest=step;
      found=item.path();
    }
  }
  if(found.empty() || !fs::is_regular_file(found/"manifest"))
    throw std::invalid_argument("missing numbered checkpoint or manifest under "+base.string());
  return found;
}

// Storage and method are independent on blocks and AMReX hierarchies.
const char* prepared_solver(const fs::path& root,bool generations) {
  if(generations) return "pressure";
  Document doc{yyjson_read_file((root/"material.json").string().c_str(),0,nullptr,nullptr)};
  const auto* label=doc.value?
      yyjson_get_str(yyjson_obj_get(yyjson_doc_get_root(doc.value),"solver")):nullptr;
  if(label && std::string_view(label)=="pressure") return "pressure";
  return label && std::string_view(label)=="density" ? "density" : "unknown";
}

Status prepared_tokens(int argc,char** argv,std::vector<std::string>& tokens,
                       std::string* case_inputs) {
  const bool resume=std::string_view(argv[1])=="resume";
  const auto invalid=[](const std::string& why) {
    std::fprintf(stderr,"prepared run: %s\n",why.c_str());
    return Status{StatusCode::invalid_case,kRunInput};
  };
  try {
    if(argc<3 || !*argv[2]) return invalid("expected prepared directory or input");
    // Only run controls may override the prepared input. In particular, never
    // pass arbitrary flags through after checking the material and initial state.
    const std::set<std::string> controls{"--max-dt","--output-interval","--restart-interval",
      "--monitor-interval","--diagnostics-interval","--visit-format","--chemistry-distribution"};
    std::map<std::string,std::string> args;
    bool trace=false;
    for(int i=3;i<argc;) {
      const std::string key=argv[i++];
      if(key=="--trace-stages") {
        if(trace) return invalid("repeated --trace-stages");
        trace=true;
        continue;
      }
      const bool valid=key=="--steps" || key=="--output" || controls.count(key) ||
        (resume?(key=="--from" || key=="--from-step" || key=="--until"):(key=="--case" || key=="--solver"));
      if(!valid || i>=argc || !*argv[i] || !args.emplace(key,argv[i++]).second)
        return invalid("unknown, repeated or incomplete option "+key);
    }
    if(resume && (!args.count("--from") || !args.count("--output") ||
                  args.count("--steps")+args.count("--until")!=1))
      return invalid("resume needs --from, --output and either --steps or --until");
    const auto steps=args.find("--steps");
    if(steps!=args.end()) {
      const auto& s=steps->second;
      std::uint64_t n{};
      const auto* end=s.data()+s.size();
      const auto parsed=std::from_chars(s.data(),end,n);
      if(parsed.ec!=std::errc{} || parsed.ptr!=end || !n)
        return invalid("steps must be a positive integer");
    }
    const auto root=fs::absolute(args.count("--case")?fs::path(args.at("--case")):fs::path(argv[2]));
    if(args.count("--solver") && !args.count("--case"))
      return invalid("--solver only applies to a new case");
    if(args.count("--case")) {
      const auto result=detail::prepare_case(argv[2],root,args["--solver"]);
      if(!result) return result;
    }
    const bool generations=fs::is_regular_file(root/"case.json");
    if(!fs::is_regular_file(root/"material.json") ||
       generations==fs::is_regular_file(root/"supersonic.json"))
      return invalid("expected a directory made by prepare, or start SETUP --case NEW_DIR");
    std::vector<std::string> base;
    const auto status=run_tokens(root/"run.json",root.string(),base);
    if(!status) return status;
    const auto record=detail::check_case_inputs(root,base,
        resume ? fs::absolute(args.at("--from")) : fs::path{});
    if(case_inputs) *case_inputs=record;
    tokens={base[0],base[1]};
    fs::path output;
    for(std::size_t i=2;i<base.size();i+=2) {
      const auto& key=base[i];
      if(key=="--restart") return invalid("keep the original new-run configuration");
      if((resume || steps!=args.end()) && key=="--steps") continue;
      if((key=="--output" || controls.count(key)) && args.count(key)) continue;
      if(resume && (key=="--until" ||
                    key=="--initial-state" || key=="--initial-region")) continue;
      if(key=="--output") output=base[i+1];
      tokens.push_back(key);
      tokens.push_back(base[i+1]);
    }
    if(steps!=args.end()) tokens.insert(tokens.end(),{"--steps",steps->second});
    for(const auto& key:controls)
      if(args.count(key)) tokens.insert(tokens.end(),{key,args.at(key)});
    if(trace) tokens.push_back("--trace-stages");
    if(args.count("--output")) {
      output=fs::absolute(args.at("--output"));
      tokens.insert(tokens.end(),{"--output",output.string()});
    }
    if(resume) {
      const auto checkpoint=prepared_checkpoint(fs::absolute(args.at("--from")),generations,
                                                args["--from-step"]);
      tokens.insert(tokens.end(),{"--restart",checkpoint.string()});
      const bool timed=steps==args.end();
      if(timed) tokens.insert(tokens.end(),{"--steps",std::to_string(INT64_MAX),
                                            "--until",args.at("--until")});
      std::printf("RESUME solver=%s checkpoint=%s %s=%s\n",
                  prepared_solver(root,generations),checkpoint.string().c_str(),
                  timed?"end_time_s":"additional_steps",
                  timed?args.at("--until").c_str():steps->second.c_str());
    }
    if(output.empty() || fs::exists(output))
      return invalid("choose a new output directory, already present or empty: "+output.string());
    std::printf("RUN case=%s output=%s\n",root.string().c_str(),output.string().c_str());
    return {};
  } catch(const std::exception& e) {
    return invalid(e.what());
  }
}
} // namespace

void detail::record_case_inputs(const std::filesystem::path& root) {
  std::vector<std::string> base;
  if(!run_tokens(root/"run.json",root.string(),base))
    throw std::invalid_argument("generated initial state cannot be parsed");
  write_case_inputs(root,base);
}

Status expand_run_arguments(MPI_Comm comm,int argc,char** argv,
                            std::vector<std::string>& arguments,
                            std::string* case_inputs) noexcept {
  if(case_inputs) case_inputs->clear();
  int rank{};
  if(comm==MPI_COMM_NULL || MPI_Comm_rank(comm,&rank)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,kRunInput};
  std::string wire;
  auto status=detail::output_collective_stage(comm,[&]() -> Status {
    if(rank!=0)return {};
    std::vector<std::string> tokens;
    bool configured=argc==1;
    std::filesystem::path file=std::filesystem::current_path()/"run.json";
    std::string case_root=std::filesystem::current_path().string();
    std::vector<std::string> overrides;
    if(argc>=3 && std::string_view(argv[1])=="run") {
      case_root=argv[2];
      for(int i=3;i<argc;++i) {
        if(std::string_view(argv[i])=="--config") {
          if(configured || i+1==argc)return {StatusCode::invalid_case,kRunInput};
          file=std::filesystem::absolute(argv[++i]);configured=true;
        } else overrides.emplace_back(argv[i]);
      }
    }
    const auto root=std::filesystem::path(case_root);
    const bool direct_file=argc==2 && (std::filesystem::path(argv[1]).filename()=="input.d" ||
                                         std::filesystem::path(argv[1]).extension()==".json");
    const bool request=direct_file || argc==1 || (argc>=3 && std::string_view(argv[1])=="run");
    const auto source=request ? detail::case_source(direct_file ? std::filesystem::path(argv[1]) : root)
                              : detail::CaseSource{};
    const bool physical=source.kind==detail::CaseSource::deck;
    if(argc>=2 && (std::string_view(argv[1])=="start" || std::string_view(argv[1])=="resume")) {
      const auto result=prepared_tokens(argc,argv,tokens,case_inputs);
      if(!result) return result;
    } else if(configured || physical) {
      if (physical) {
        if (configured && argc!=1) return {StatusCode::invalid_case,kRunInput};
        try {
          const auto c=detail::read_coast_input(source.input);
          if (c.mesh_options.count("mesh_runtime.mesh_source") &&
              c.mesh_options.at("mesh_runtime.mesh_source")=="legacy_decomp" &&
              c.spray()) {
            const auto step=std::find(overrides.begin(),overrides.end(),"--steps");
            if (step==overrides.end() || step+1==overrides.end() ||
                std::count(overrides.begin(),overrides.end(),"--steps")!=1) {
              std::fprintf(stderr,"COAST spray requires explicit run <case> --steps N\n");
              return {StatusCode::invalid_case,kRunInput};
            }
          }
          tokens={"run",c.input.string(),"--output",c.root.string(),"--steps",
                  std::to_string(c.lstep),"--restart-interval","0","--solver-mode","coast"};
        } catch (const std::exception& e) {
          std::fprintf(stderr,"COAST input: %s\n",e.what());
          return {StatusCode::invalid_case,kRunInput};
        }
      } else {
        auto result=run_tokens(file,case_root,tokens);
        if(!result)return result;
      }
      // A CLI key replaces its matching run.json key. Cross-key conflicts
      // (for example fresh initial state plus Restart) remain explicit errors.
      std::set<std::string> flags;
      for(const auto& word:overrides) if(word.rfind("--",0)==0)flags.insert(word);
      std::vector<std::string> merged{tokens[0],tokens[1]};
      for(std::size_t i=2;i<tokens.size();i+=2) if(!flags.count(tokens[i])) {
        merged.push_back(tokens[i]);merged.push_back(tokens[i+1]);
      }
      merged.insert(merged.end(),overrides.begin(),overrides.end());
      tokens=std::move(merged);
    } else for(int i=1;i<argc;++i)tokens.emplace_back(argv[i]);
    tokens.insert(tokens.begin(),argv[0]);
    for(const auto& token:tokens) {wire+=token;wire+='\0';}
    if(wire.size()>kRunLimit)return {StatusCode::invalid_case,kRunInput};
    return {};
  });
  if(!status)return status;
  std::uint64_t length=wire.size();
  if(MPI_Bcast(&length,1,MPI_UINT64_T,0,comm)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,kRunInput};
  status=detail::output_collective_stage(comm,[&]() -> Status {wire.resize(length);return {};});
  if(!status)return status;
  if(MPI_Bcast(wire.data(),static_cast<int>(length),MPI_CHAR,0,comm)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,kRunInput};
  return detail::output_collective_stage(comm,[&]() -> Status {
    arguments.clear();
    for(std::size_t start=0;start<wire.size();) {
      const auto end=wire.find('\0',start);
      if(end==std::string::npos)return {StatusCode::invalid_case,kRunInput};
      arguments.push_back(wire.substr(start,end-start));start=end+1;
    }
    return {};
  });
}
} // namespace hundun
