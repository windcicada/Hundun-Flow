// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "app_driver_detail.hpp"
#include <cstdio>

#ifdef HUNDUN_COAST_RUNTIME
#include "app_archive_detail.hpp"

namespace hundun::detail {
Status run_coast(MPI_Comm comm,const ApplicationRunOptions& options,
                 ApplicationRunReport& report,bool trace,LocalPhaseTimer<9U>& timer) {
  CoastBlock a(comm);
  CaseConfig c;
  ReactingModel model{};
  bool valid=true;
  report.failure_phase=options.restart_directory.empty() ?
      ApplicationFailurePhase::initialize : ApplicationFailurePhase::restart_load;
  CoastArchive archive;
  CoastStepLog log;
  const auto& input=archive.input;
  const bool original=!std::filesystem::exists(options.case_root/"coast.in");
  const double start=MPI_Wtime();
  try {
    if (original) open_coast_archive(a,options,c,model,archive);
    else read_coast_case(a,options,c,model);
  }
  catch (const std::exception& e) {
    std::fprintf(stderr,"COAST rank=%d input=%s\n",a.rank,e.what());
    valid=false;
  }
  if (a.minimum(valid)==0.f) return {StatusCode::invalid_case,10511U};
  // These values determine the communication schedule across blocks.
  const int channels=(a.has("fsc2") ? 1 : 0) | (a.has("heat_fg") ? 2 : 0);
  const int controls[]={a.blocks_x,a.blocks_z,c.step,c.sweeps,channels};
  constexpr int count=sizeof(controls)/sizeof(controls[0]);
  int low[count],high[count];
  MPI_Allreduce(controls,low,count,MPI_INT,MPI_MIN,comm);
  MPI_Allreduce(controls,high,count,MPI_INT,MPI_MAX,comm);
  if (!std::equal(low,low+count,high) || a.minimum(c.time)!=a.maximum(c.time) ||
      a.minimum(a.dt)!=a.maximum(a.dt))
    return {StatusCode::invalid_case,10511U};
  if (!a.rank) {
    std::error_code error;
    valid=std::filesystem::create_directories(options.run_directory,error);
    if (!error && original && std::filesystem::is_directory(options.run_directory)) valid=true;
    std::printf("SCHEME advection=%s solver=%s pc=%s pressure=cg\n",
                kTvd.name,kBicgstab.name,kBicgstab.preconditioner);
    std::printf("PDF matrix=per_sweep rhs=8 factor=shared halo=batched moments=%d thermal=%d\n",
                a.has("fsc2") ? 16 : 8,a.has("heat_fg") ? 4 : 3);
    std::printf("RUN solver_mode=coast step=%d time=%.10g outer=%d restart=%d\n",
                c.step,c.time,c.sweeps,int(!options.restart_directory.empty()));
  }
  if (a.minimum(valid)==0.f) return {StatusCode::invalid_case,10512U};
  if (original) {
    if (!archive.screen.open(a,archive.log,c.step)) return {StatusCode::invalid_case,10512U};
    log.screen=&archive.screen;
    log.tvd_mach=input.high_mach_tvd_threshold;
    log.cap=input.time_step_cap_enabled ? input.time_step_max : 0.f;
    log.growth=input.time_step_growth_limit;
    if (trace) trace_coast_start(a,input);
    archive.start=MPI_Wtime();
    if (!a.rank) std::printf("ARCHIVE startup_s=%.6f\n",archive.start-start);
  }
  report.accepted_steps=c.step;
  report.final_time=c.time;
  for (std::uint64_t k=0;k<options.steps;++k) {
    report.failure_phase=ApplicationFailurePhase::advance;
    const Status status=advance_step(a,c,model,trace,timer,log);
    if (!status) return status;
    report.accepted_steps=c.step;
    report.final_time=c.time;
    bool done=k+1==options.steps;
    if (original) {
      const bool stop=c.time>input.tlast ||
          (input.texec>0 && MPI_Wtime()-archive.start>=3600.*input.texec);
      done=done || a.maximum(stop ? 1.f : 0.f)>0;
      timer.phase(4U);
      report.failure_phase=ApplicationFailurePhase::restart;
      if (!save_coast_archive(a,c,archive,log,done)) return {StatusCode::invalid_case,10517U};
    }
    if (options.restart_interval && ((k+1)%options.restart_interval==0 || done)) {
      timer.phase(6U);
      report.failure_phase=ApplicationFailurePhase::restart;
      if (!checkpoint(a,options.run_directory,c)) return {StatusCode::invalid_case,10517U};
    }
    if (done) break;
  }
  return {};
}
}  // namespace hundun::detail
#else
namespace hundun::detail {
Status run_coast(MPI_Comm comm,const ApplicationRunOptions&,ApplicationRunReport&,bool,LocalPhaseTimer<9U>&) {
  int rank=0;
  MPI_Comm_rank(comm,&rank);
  if (!rank) std::fprintf(stderr,"solver_mode=coast requires DVODE and GNU Fortran runtime\n");
  return {StatusCode::invalid_plan,10511U};
}
}  // namespace hundun::detail
#endif
