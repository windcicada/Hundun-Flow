// SPDX-License-Identifier: Apache-2.0
#include "app_driver_detail.hpp"

#include <charconv>
#include <cmath>
#include <cstdio>
#include <exception>
#include <string_view>

namespace {
using namespace hundun;

template<class T> bool scalar(std::string_view word,T& out) {
  const char* last=word.data()+word.size();
  auto parsed=std::from_chars(word.data(),last,out);
  return parsed.ec==std::errc{} && parsed.ptr==last;
}

int launch(int argc,char** argv) {
  int ranks{},rank{};
  if(MPI_Comm_size(MPI_COMM_WORLD,&ranks)!=MPI_SUCCESS ||
     MPI_Comm_rank(MPI_COMM_WORLD,&rank)!=MPI_SUCCESS) return 2;
  if(ranks!=1) {
    if(!rank) std::fprintf(stderr,"This executable uses a single rank and one CUDA device\n");
    return 2;
  }
  ApplicationRunOptions o{};
  bool trace{};
  auto usage=[](){
    std::fprintf(stderr,"hundun_amrex run CASE --device cuda-resident --steps N --output DIR "
      "[--max-dt S] [--end-time S] [--restart DIR] [--trace-stages] "
      "[--monitor-interval N] [--diagnostics-interval N] [--restart-interval N] "
      "[--output-interval N]\n");
    return 2;
  };
  if(argc<3 || std::string_view(argv[1])!="run") return usage();
  o.case_root=argv[2];
  for(int a=3;a<argc;++a) {
    const std::string_view key=argv[a];
    if(key=="--trace-stages") {trace=true;continue;}
    if(++a>=argc) return usage();
    const std::string_view value=argv[a];
    if(key=="--device" && value=="cuda-resident") o.resident_cuda=true;
    else if(key=="--output") o.run_directory=argv[a];
    else if(key=="--restart") o.restart_directory=argv[a];
    else if(key=="--steps") {if(!scalar(value,o.steps)) return usage();}
    else if(key=="--max-dt") {
      if(!scalar(value,o.time_limits.maximum_dt) || !(o.time_limits.maximum_dt>0.)) return usage();
    } else if(key=="--end-time") {
      if(!scalar(value,o.end_time) || !(o.end_time>0.) || !std::isfinite(o.end_time)) return usage();
    } else if(key=="--output-interval") {if(!scalar(value,o.output_interval)) return usage();}
    else if(key=="--restart-interval") {if(!scalar(value,o.restart_interval)) return usage();}
    else if(key=="--monitor-interval") {if(!scalar(value,o.monitor_interval)) return usage();}
    else if(key=="--diagnostics-interval") {if(!scalar(value,o.diagnostics_interval)) return usage();}
    else return usage();
  }
  if(!o.resident_cuda || !o.steps || o.case_root.empty() || o.run_directory.empty()) return usage();
  ApplicationRunReport report{};
  detail::LocalPhaseTimer<9U> timer(report.local_phase_nanoseconds);
  const auto status=detail::run_supersonic(MPI_COMM_WORLD,o,report,trace,timer);
  timer.stop();
  std::printf("GAS device=cuda-resident steps=%llu time_s=%.17g status=%u detail=%u\n",
              static_cast<unsigned long long>(report.accepted_steps),report.final_time,
              unsigned(status.code),unsigned(status.detail));
  if(!status && report.io_failure.valid)
    std::fprintf(stderr,"I/O error %d %s\n",report.io_failure.system_error,report.io_failure.path.data());
  return status?0:1;
}
}  // namespace

int main(int argc,char** argv) {
  if(MPI_Init(&argc,&argv)!=MPI_SUCCESS) return 2;
  int result=1;
  try { result=launch(argc,argv); }
  catch(const std::exception& e) {std::fprintf(stderr,"%s\n",e.what());}
  catch(...) {std::fprintf(stderr,"Error in GPU gas application\n");}
  return MPI_Finalize()==MPI_SUCCESS?result:2;
}
