// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "app_driver_detail.hpp"
#include <cstdio>

#ifdef HUNDUN_COAST_RUNTIME
#include "app_step_detail.hpp"

namespace hundun::detail {
Status run_coast(MPI_Comm comm,const ApplicationRunOptions& options,
                 ApplicationRunReport& report,bool trace,LocalPhaseTimer<9U>& timer) {
  CoastBlock a(comm);
  CaseConfig c;
  ReactingModel model{};
  bool valid=true;
  report.failure_phase=options.restart_directory.empty() ?
      ApplicationFailurePhase::initialize : ApplicationFailurePhase::restart_load;
  try { read_coast_case(a,options,c,model); }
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
    std::printf("SCHEME advection=%s solver=%s pc=%s pressure=cg\n",
                kTvd.name,kBicgstab.name,kBicgstab.preconditioner);
    std::printf("PDF matrix=per_sweep rhs=8 factor=shared halo=batched moments=%d thermal=%d\n",
                a.has("fsc2") ? 16 : 8,a.has("heat_fg") ? 4 : 3);
    std::printf("RUN solver_mode=coast step=%d time=%.10g outer=%d restart=%d\n",
                c.step,c.time,c.sweeps,int(!options.restart_directory.empty()));
  }
  if (a.minimum(valid)==0.f) return {StatusCode::invalid_case,10512U};
  report.accepted_steps=c.step;
  report.final_time=c.time;
  for (std::uint64_t k=0;k<options.steps;++k) {
    report.failure_phase=ApplicationFailurePhase::advance;
    const Status status=advance_step(a,c,model,trace,timer);
    if (!status) return status;
    report.accepted_steps=c.step;
    report.final_time=c.time;
    if (options.restart_interval && ((k+1)%options.restart_interval==0 || k+1==options.steps)) {
      timer.phase(6U);
      report.failure_phase=ApplicationFailurePhase::restart;
      if (!checkpoint(a,options.run_directory,c)) return {StatusCode::invalid_case,10517U};
    }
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
