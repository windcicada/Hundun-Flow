// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "app_driver_detail.hpp"
#include "io_coast_case_detail.hpp"

#include <charconv>
#include <climits>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <string>
#include <string_view>

namespace {
namespace fs = std::filesystem;
using hundun::ApplicationRunOptions;
using hundun::ApplicationRunReport;

void usage(std::FILE* out) {
  std::fputs(
      "Usage: hundun_gpu run <input.d|case-directory> --output <new-directory> --steps N\n"
      "       --acoustic (--mean-outlet | --radiation-outlet) [--solver-mode coast]\n"
      "       [--device cuda-resident] [--restart <coast.N|directory>]\n"
      "       [--restart-interval N] [--trace-stages]\n"
      "One CUDA device, JL4 IEM or TCR, one MPI rank per original x/z partition.\n"
      "Steps count from the loaded state. The native restart interval defaults to 1,\n"
      "0 disables scheduled checkpoints. VisIt follows the physical input deck.\n"
      "Choose a new output directory outside the source, case and restart trees.\n",out);
}

bool number(std::string_view word,std::uint64_t& value) {
  const auto* end=word.data()+word.size();
  const auto result=std::from_chars(word.data(),end,value);
  return result.ec==std::errc{} && result.ptr==end;
}

bool parse(int argc,char** argv,ApplicationRunOptions& o,bool& trace) {
  if(argc<3 || std::string_view(argv[1])!="run" || !*argv[2])return false;
  o.case_root=argv[2];
  o.source_root=HUNDUN_SOURCE_ROOT;
  o.resident_cuda=true;
  bool mode=false,device=false,interval=false;
  for(int i=3;i<argc;) {
    const std::string_view key=argv[i++];
    if(key=="--acoustic" && !o.acoustic)o.acoustic=true;
    else if(key=="--trace-stages" && !trace)trace=true;
    else if(key=="--mean-outlet" && !o.mean_outlet)o.mean_outlet=true;
    else if(key=="--radiation-outlet" && !o.radiation_outlet)o.radiation_outlet=true;
    else {
      if(i==argc || !*argv[i] || std::string_view(argv[i]).substr(0,2)=="--")return false;
      const std::string_view value=argv[i++];
      if(key=="--output" && o.run_directory.empty())o.run_directory=value;
      else if(key=="--steps" && !o.steps) {
        if(!number(value,o.steps) || !o.steps)return false;
      } else if(key=="--restart" && o.restart_directory.empty())o.restart_directory=value;
      else if(key=="--restart-interval" && !interval) {
        if(!number(value,o.restart_interval))return false;
        interval=true;
      } else if(key=="--solver-mode" && !mode && value=="coast")mode=true;
      else if(key=="--device" && !device && value=="cuda-resident")device=true;
      else return false;
    }
  }
  return !o.run_directory.empty() && o.steps && o.acoustic && o.mean_outlet!=o.radiation_outlet;
}

// Resolve directory aliases, retaining the deck and manifest names. The
// physical reader resolves companion files relative to their parent.
fs::path regular(const fs::path& file) {
  const auto path=fs::absolute(file);
  return fs::canonical(path.parent_path())/path.filename();
}

bool paths(ApplicationRunOptions& o) {
  const auto source=hundun::detail::case_source(o.case_root);
  if(source.kind!=hundun::detail::CaseSource::deck || !fs::is_regular_file(source.input))
    return false;
  o.case_root=regular(source.input);
  fs::path restart;
  if(!o.restart_directory.empty()) {
    auto file=o.restart_directory;
    if(fs::is_directory(file))file/="coast.restart";
    if(!fs::is_regular_file(file))return false;
    o.restart_directory=regular(file);
    restart=o.restart_directory.parent_path();
  }
  o.run_directory=fs::weakly_canonical(fs::absolute(o.run_directory));
  if(fs::symlink_status(o.run_directory).type()!=fs::file_type::not_found)return false;
  // equivalent also catches case-insensitive Windows spellings and junctions.
  for(auto dir=o.run_directory.parent_path();!dir.empty();dir=dir.parent_path()) {
    if(fs::exists(dir) && (!fs::is_directory(dir) || fs::equivalent(dir,o.case_root.parent_path()) ||
       (fs::exists(o.source_root) && fs::equivalent(dir,o.source_root)) ||
       (!restart.empty() && fs::equivalent(dir,restart))))return false;
    if(dir==dir.root_path())break;
  }
  return true;
}

bool all(bool value) {
  int local=value,global=0;
  return MPI_Allreduce(&local,&global,1,MPI_INT,MPI_MIN,MPI_COMM_WORLD)==MPI_SUCCESS && global;
}

// A single host owns the card and output directory. Compare resolved
// choices before any rank opens a block or enters case-specific collectives.
bool agree(const std::string& local) {
  int length=static_cast<int>(local.size());
  if(MPI_Bcast(&length,1,MPI_INT,0,MPI_COMM_WORLD)!=MPI_SUCCESS ||
     !all(local.size()==static_cast<std::size_t>(length)))return false;
  bool same=true;
  for(int i=0;i<length;) {
    char data[1024];
    const int n=static_cast<int>(local.copy(data,sizeof(data),i));
    if(MPI_Bcast(data,n,MPI_CHAR,0,MPI_COMM_WORLD)!=MPI_SUCCESS)return false;
    if(local.compare(i,n,data,n)!=0)same=false;
    i+=n;
  }
  return all(same);
}

const char* phase(hundun::ApplicationFailurePhase value) {
  using Phase=hundun::ApplicationFailurePhase;
  switch(value) {
    case Phase::initialize:return "initialize";
    case Phase::restart_load:return "restart_load";
    case Phase::advance:return "advance";
    case Phase::visit:return "visit";
    case Phase::restart:return "restart";
    default:return "setup";
  }
}

int launch(int argc,char** argv,int rank) {
  ApplicationRunOptions o;
  const bool help=argc==2 && (std::string_view(argv[1])=="--help" || std::string_view(argv[1])=="-h");
  bool trace=false,valid=help;
  std::string choices="help";
  try {
    if(!help && parse(argc,argv,o,trace) && paths(o)) {
      choices=std::to_string(o.steps)+" "+std::to_string(o.restart_interval)+
              (o.mean_outlet?" mean":" radiation")+(trace?" trace":"");
      for(const auto* file:{&o.case_root,&o.run_directory,&o.restart_directory}) {
        choices.push_back('\0');
        choices+=file->generic_u8string();
      }
      valid=choices.size()<=INT_MAX;
    }
  } catch(const std::exception& e) {
    std::fprintf(stderr,"hundun_gpu rank=%d input: %s\n",rank,e.what());
  }
  if(!all(valid) || !agree(choices)) {
    if(!rank) {
      std::fputs("hundun_gpu: invalid arguments, unsafe paths or inconsistent MPI options\n",stderr);
      usage(stderr);
    }
    return 2;
  }
  if(help) {
    if(!rank)usage(stdout);
    return 0;
  }
  // Claim a fresh destination exactly once. The shared physical deck path
  // accepts this directory and owns the complete archive publication.
  std::error_code error;
  if(!all(rank!=0 || fs::create_directories(o.run_directory,error))) {
    if(!rank)std::fputs("hundun_gpu: cannot create a new output directory\n",stderr);
    return 2;
  }
  ApplicationRunReport report{};
  hundun::detail::LocalPhaseTimer<9U> timer(report.local_phase_nanoseconds);
  const auto status=hundun::detail::run_coast(MPI_COMM_WORLD,o,report,trace,timer);
  timer.stop();
  const bool success=all(bool(status));
  if(!status)
    std::fprintf(stderr,"hundun_gpu rank=%d phase=%s code=%u detail=%u step=%llu\n",rank,
                 phase(report.failure_phase),unsigned(status.code),unsigned(status.detail),
                 static_cast<unsigned long long>(report.accepted_steps));
  if(!rank) {
    constexpr const char* phases[]={"setup","time_control","advance","bookkeeping",
      "visit","screen_monitor","restart","resources","evidence"};
    for(auto ns:report.local_phase_nanoseconds)report.local_run_nanoseconds+=ns;
    std::printf("TIMING_LOCAL rank=0 run_ns=%llu",static_cast<unsigned long long>(report.local_run_nanoseconds));
    for(std::size_t i=0;i<report.local_phase_nanoseconds.size();++i)
      std::printf(" %s_ns=%llu",phases[i],static_cast<unsigned long long>(report.local_phase_nanoseconds[i]));
    std::puts("");
    if(success)std::printf("COMPLETED steps=%llu solver_mode=coast time=%.17g device=cuda-resident\n",
                           static_cast<unsigned long long>(report.accepted_steps),report.final_time);
  }
  return success?0:1;
}
}  // namespace

int main(int argc,char** argv) {
  if(MPI_Init(&argc,&argv)!=MPI_SUCCESS)return 2;
  int rank=-1,code=2;
  try {
    if(MPI_Comm_rank(MPI_COMM_WORLD,&rank)==MPI_SUCCESS)code=launch(argc,argv,rank);
  } catch(const std::exception& e) {
    // An unexpected exception can strand peers inside a solver collective.
    std::fprintf(stderr,"hundun_gpu rank=%d: %s\n",rank,e.what());
    MPI_Abort(MPI_COMM_WORLD,2);
  }
  return MPI_Finalize()==MPI_SUCCESS ? code : 2;
}
