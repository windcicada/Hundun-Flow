// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "app_driver_detail.hpp"
#include <cstdio>

#ifdef HUNDUN_COAST_RUNTIME
#include "app_archive_detail.hpp"
#include "app_coast_spray_detail.hpp"
#include "data_remap_detail.hpp"
#include "io_gas_detail.hpp"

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
  const auto directory=std::filesystem::is_directory(options.case_root)
      ? options.case_root : options.case_root.parent_path();
  const bool coupled=original && std::filesystem::is_regular_file(directory/"spray.d");
  SprayRun spray;
  PdfGas gas;
  const auto material=options.case_root/"gas.in";
  const bool variable=std::filesystem::is_regular_file(material);
  if ((options.spray_prefix || options.spray_volume_control) && a.minimum(coupled && !variable)==0.f) {
    if (!a.rank) std::fprintf(stderr,"spray options require an original coupled spray archive\n");
    return {StatusCode::invalid_case,10511U};
  }
  std::string file,sha,phase,closure,backend="auto",thermal="auto",limiter="shared";
  const double start=MPI_Wtime();
  try {
    if (variable) {
      std::ifstream spec(material);
      if (original || !(spec>>file>>sha>>phase>>closure))
        throw std::runtime_error("gas.in requires coast.in and file sha256 phase closure");
      // Four columns are new. Old explicit rate-only inputs always
      // used the host NASA7 polynomials, including on native restart.
      std::string token;
      if (spec>>token) {
        backend=token;
        if (backend!="auto") thermal="source_nasa7";
        if (spec>>token) {
          thermal=token;
          if (spec>>token) limiter=token;
        }
      }
      if (spec>>token || spec.bad() ||
          std::filesystem::path(file).filename()!=file || sha.size()!=64 ||
          (backend!="auto" && backend!="generated" && backend!="direct" && backend!="kinetix") ||
          (thermal!="auto" && thermal!="source_nasa7" && thermal!="kinetix") ||
          (limiter!="shared" && limiter!="molar"))
        throw std::runtime_error("gas.in requires coast.in and file sha256 phase closure [auto|generated|direct|kinetix [auto|source_nasa7|kinetix [shared|molar]]]");
      auto first=options;
      first.restart_directory.clear();
      read_coast_case(a,first,c,model);
    } else if (coupled) {
      open_spray_archive(a,options,c,archive,spray);
      log.spray=&spray;
    } else if (original) open_coast_archive(a,options,c,model,archive);
    else read_coast_case(a,options,c,model);
  }
  catch (const std::exception& e) {
    std::fprintf(stderr,"COAST rank=%d input=%s\n",a.rank,e.what());
    valid=false;
  }
  if (a.minimum(valid)==0.f) return {StatusCode::invalid_case,10511U};
  if (a.minimum(variable)!=a.maximum(variable)) return {StatusCode::invalid_case,10511U};
  if (variable) {
    case_input::Hash64 hash;
    for (const auto* token:{&file,&sha,&phase,&closure,&backend,&thermal,&limiter}) hash.text(*token);
    const unsigned long long id=hash.finish();
    unsigned long long lo{},hi{};
    MPI_Allreduce(&id,&lo,1,MPI_UNSIGNED_LONG_LONG,MPI_MIN,comm);
    MPI_Allreduce(&id,&hi,1,MPI_UNSIGNED_LONG_LONG,MPI_MAX,comm);
    if (lo!=hi) return {StatusCode::invalid_case,10511U};
    try {
      gas.phase.open(comm,options.case_root,file,sha,phase,closure,backend,thermal,a.pdf.fields);
      remap_gas(a,model,gas.phase,!options.restart_directory.empty());
    } catch (const std::exception& e) {
      std::fprintf(stderr,"COAST rank=%d material=%s\n",a.rank,e.what());
      valid=false;
    }
    if (a.minimum(valid)==0.f) return {StatusCode::invalid_case,10511U};
    try {
      sync_gas(a,gas.phase);
      gas.molar_limiter=limiter=="molar";
      auto identity=gas.phase.fingerprint();
      if (gas.molar_limiter) {
        case_input::Hash64 key;
        key.integer(identity);
        key.text("pdf-noise-molar");
        key.real(GasPhase::molar_tolerance);
        identity=key.finish();
      }
      gas_history(a,c,options.restart_directory,identity);
      gas.bind(a);
      model.gas=&gas;
    } catch (const std::exception& e) {
      std::fprintf(stderr,"COAST rank=%d history=%s\n",a.rank,e.what());
      valid=false;
    }
    if (a.minimum(valid)==0.f) return {StatusCode::invalid_case,10511U};
    if (!a.rank) std::printf("PDF_NOISE limiter=%s molar_resolution_kmol_kg=%.12g\n",
        limiter.c_str(),gas.molar_limiter ? GasPhase::molar_tolerance : 0.);
    if (!a.rank) std::printf("GAS_PHASE phase=%s sha256=%s closure=%s requested_rates=%s requested_thermo=%s startup_s=%.6f\n",
        phase.c_str(),sha.c_str(),closure.c_str(),backend.c_str(),thermal.c_str(),MPI_Wtime()-start);
  }
  // These values determine the communication schedule across blocks.
  const int channels=(a.has("fsc2") ? 1 : 0) | (a.has("heat_fg") ? 2 : 0);
  const int controls[]={a.blocks_x,a.blocks_z,c.step,c.sweeps,channels,a.pdf.fields,a.pdf.species,
                        int(a.scheme_d),int(a.compressible)};
  constexpr int count=sizeof(controls)/sizeof(controls[0]);
  int low[count],high[count];
  MPI_Allreduce(controls,low,count,MPI_INT,MPI_MIN,comm);
  MPI_Allreduce(controls,high,count,MPI_INT,MPI_MAX,comm);
  if (!std::equal(low,low+count,high) || a.minimum(c.time)!=a.maximum(c.time) ||
      a.minimum(a.dt)!=a.maximum(a.dt))
    return {StatusCode::invalid_case,10511U};
  auto order=a.pdf.order;
  if (MPI_Bcast(order.data(),a.pdf.components,MPI_INT,0,comm)!=MPI_SUCCESS ||
      !a.minimum(order==a.pdf.order ? 1.f : 0.f)) return {StatusCode::invalid_case,10511U};
  if (!a.rank) {
    std::error_code error;
    valid=std::filesystem::create_directories(options.run_directory,error);
    if (!error && original && std::filesystem::is_directory(options.run_directory)) valid=true;
    std::printf("SCHEME advection=%s solver=%s pc=%s pressure=%s\n",
                kTvd.name,kBicgstab.name,kBicgstab.preconditioner,a.use_ij?"hypre_ij_boomeramg":"cg");
    std::printf("PDF matrix=per_sweep rhs=%d factor=shared halo=batched moments=%d thermal=%d\n",
                a.pdf.components,a.pdf.components*(1+int(a.has("fsc2"))),a.has("heat_fg") ? 4 : 3);
    std::printf("PLAN fields=%d auxiliary=1 species=%d passes=%d equations=%d order=",
                a.pdf.fields,a.pdf.species,a.pdf.passes,a.pdf.equations);
    for (const auto& name:a.pdf.names) std::printf("%s,",name.c_str());
    std::puts("h");
    std::printf("RUN solver_mode=coast step=%d time=%.10g outer=%d restart=%d\n",
                c.step,c.time,c.sweeps,int(!options.restart_directory.empty()));
    if (options.spray_volume_control) std::puts("SPRAY_VOLUME method=odd_rotation experimental=1");
    if (options.spray_prefix) std::puts("SPRAY_RECOVERY daughters=prefix");
  }
  if (a.minimum(valid)==0.f) return {StatusCode::invalid_case,10512U};
  if (coupled) {
    archive.start=MPI_Wtime();
    spray.inventory(a,c.step);
  } else if (original) {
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
  const auto advance=[&](StepStamp& stamp) -> Status {
    report.failure_phase=ApplicationFailurePhase::advance;
    const Status status=advance_step(a,c,model,trace,timer,log);
    if (status) stamp={static_cast<std::uint64_t>(c.step),c.time,true};
    return status;
  };
  const auto poll=[&](WriteRequest& request) -> Status {
    if (original) {
      const bool stop=c.time>input.tlast ||
          (input.texec>0 && MPI_Wtime()-archive.start>=3600.*input.texec);
      request.stop=a.maximum(stop ? 1.f : 0.f)>0;
    }
    return {};
  };
  const auto publish=[&](const WriteSchedule& writes) -> Status {
    if (variable) {
      // The same inventory as a committed checkpoint, without a second
      // full write. Include both time levels and the post-draw stream.
      if (trace) {
        const std::uint64_t pair[]={c.identity,coast_state_id(a)};
        const int ranks=a.blocks_x*a.blocks_z;
        std::vector<std::uint64_t> state(a.rank ? 0 : 2*ranks);
        if (MPI_Gather(pair,2,MPI_UINT64_T,state.data(),2,MPI_UINT64_T,0,comm)!=MPI_SUCCESS)
          return {StatusCode::invalid_case,10517U};
        if (!a.rank) for (int r=0;r<ranks;++r)
          std::printf("GAS_HISTORY step=%d rank=%d case=%llu state=%llu\n",c.step,r,
              static_cast<unsigned long long>(state[2*r]),static_cast<unsigned long long>(state[2*r+1]));
      }
    }
    if (coupled) {
      timer.phase(4U);
      report.failure_phase=ApplicationFailurePhase::restart;
      spray.inventory(a,c.step);
      if (!spray.publish(a,archive.layout,c,options.run_directory))
        return {StatusCode::invalid_case,10517U};
      return {};
    }
    if (original) {
      timer.phase(4U);
      report.failure_phase=ApplicationFailurePhase::restart;
      if (!save_coast_archive(a,c,archive,log,writes.done())) return {StatusCode::invalid_case,10517U};
    }
    if (variable && writes.visit) {
      timer.phase(4U);
      report.failure_phase=ApplicationFailurePhase::visit;
      if (!gas_visit(a,c,options.run_directory,model.reference_pressure))
        return {StatusCode::invalid_case,10517U};
    }
    if (writes.restart) {
      timer.phase(6U);
      report.failure_phase=ApplicationFailurePhase::restart;
      if (!checkpoint(a,options.run_directory,c)) return {StatusCode::invalid_case,10517U};
    }
    return {};
  };
  return run_window(options,report,IntervalOrigin::start,advance,poll,publish);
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
