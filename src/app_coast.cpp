// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "app_driver_detail.hpp"
#include <cstdio>
#include <cstdlib>

#ifdef HUNDUN_COAST_RUNTIME
#include "app_archive_detail.hpp"
#include "pdf_shared_detail.hpp"
#include "app_coast_spray_detail.hpp"
#include "data_remap_detail.hpp"
#include "io_gas_detail.hpp"
#include "flow_storage_detail.hpp"
#include "device_run_detail.hpp"
#include "app_resident_detail.hpp"

namespace hundun::detail {
Status run_coast(MPI_Comm comm,const ApplicationRunOptions& requested,
                 ApplicationRunReport& report,bool trace,LocalPhaseTimer<9U>& timer) {
  auto options=requested;
  CoastBlock a(comm);
  CaseConfig c;
  ReactingModel model{};
  bool valid=true;
  report.failure_phase=options.restart_directory.empty() ?
      ApplicationFailurePhase::initialize : ApplicationFailurePhase::restart_load;
  CoastArchive archive;
  CoastStepLog log;
  const auto& input=archive.input;
  const double start=MPI_Wtime();
  CaseSource source;
  bool variable=false;
  try {
    source=case_source(options.case_root);
    if (source.kind==CaseSource::product) throw std::runtime_error("expected a COAST deck or partition input");
    options.case_root=source.input;
    if (source.kind==CaseSource::deck) archive.input=read_coast_input(source.input);
    else variable=std::filesystem::is_regular_file(source.input/"gas.in");
  } catch (const std::exception& e) {
    std::fprintf(stderr,"COAST rank=%d source=%s\n",a.rank,e.what());
    valid=false;
  }
  if (!a.minimum(valid ? 1.f : 0.f)) return {StatusCode::invalid_case,10511U};
  const bool original=source.kind==CaseSource::deck, coupled=original && input.spray();
  archive.ports.enabled=trace && original && options.acoustic && !input.shared &&
      !options.resident_cuda && !options.use_cuda;
  const float route=original ? (coupled ? 1.f : input.shared ? 5.f : 2.f) : (variable ? 3.f : 4.f);
  if (a.minimum(route)!=a.maximum(route)) return {StatusCode::invalid_case,10511U};
#ifdef HUNDUN_CUDA_RUNNER
  if (!options.resident_cuda || options.use_cuda || !options.acoustic ||
      options.mean_outlet==options.radiation_outlet) return {StatusCode::invalid_plan,10511U};
#else
  SprayRun spray;
  SharedMix shared;
  PdfGas gas;
  const auto material=options.case_root/"gas.in";
  if ((options.spray_prefix || options.spray_volume_control) && a.minimum(coupled && !variable)==0.f) {
    if (!a.rank) std::fprintf(stderr,"spray options require an original coupled spray archive\n");
    return {StatusCode::invalid_case,10511U};
  }
  std::string file,sha,phase,closure,backend="auto",thermal="auto",limiter="shared";
#endif
  // The resident outlet uses the linear radiation law. Check before
  // isentropic and linear radiation share the internal signed-flow flag.
  if ((options.isentropic_outlet && (options.use_cuda || options.resident_cuda)) ||
      (options.resident_cuda && options.reuse_amg))
    return {StatusCode::invalid_plan,10511U};
  int device_ranks=0;
  if ((options.use_cuda || options.resident_cuda) && (MPI_Comm_size(comm,&device_ranks)!=MPI_SUCCESS ||
                           (device_ranks!=1 && !options.resident_cuda) ||
                           !original || coupled || variable || input.shared)) {
    if(!a.rank)std::fprintf(stderr,"CUDA requires original JL4 gas and resident mode for multiple ranks\n");
    return {StatusCode::invalid_case,10511U};
  }
  a.cpu_reaction=!options.use_cuda && !options.resident_cuda;
  a.activation=input.activation;
  if (!a.cpu_reaction && (a.activation.min_explicit || a.activation.max_explicit)) {
    if (!a.rank) std::fprintf(stderr,"reaction temperature controls require CPU execution\n");
    return {StatusCode::invalid_case,10511U};
  }
  a.acoustic=options.acoustic;
  a.mean_outlet=options.mean_outlet;
  a.isentropic_outlet=options.isentropic_outlet;
  a.radiation_outlet=options.radiation_outlet || a.isentropic_outlet;
  a.reuse_amg=options.reuse_amg;
  if (options.conservative_pdf && (!original || coupled || input.shared ||
      !options.acoustic || !options.radiation_outlet || options.isentropic_outlet ||
      options.mean_outlet || options.use_cuda || options.resident_cuda)) {
    if (!a.rank) std::fprintf(stderr,"--conservative-pdf needs a JL4 gas deck with CPU radiation outlet\n");
    return {StatusCode::invalid_case,10511U};
  }
  a.conservative_pdf=options.conservative_pdf;
  if(a.mean_outlet && (!a.acoustic || coupled)) {
    if(!a.rank) std::fprintf(stderr,"--mean-outlet requires the acoustic JL4 gas path\n");
    return {StatusCode::invalid_case,10511U};
  }
  if (a.acoustic && (!original || variable || input.shared)) {
    if (!a.rank) std::fprintf(stderr,"--acoustic requires an original JL4 or kerosene archive\n");
    return {StatusCode::invalid_case,10511U};
  }
  try {
#ifdef HUNDUN_CUDA_RUNNER
    open_coast_archive(a,options,c,model,archive);
#else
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
      c.spray=&spray;
    } else if (input.shared) open_shared(a,options,c,model,archive,shared,gas);
    else if (original) open_coast_archive(a,options,c,model,archive);
    else read_coast_case(a,options,c,model);
#endif
  }
  catch (const std::exception& e) {
    std::fprintf(stderr,"COAST rank=%d input=%s\n",a.rank,e.what());
    valid=false;
  }
  if (a.minimum(valid)==0.f) return {StatusCode::invalid_case,10511U};
#ifndef HUNDUN_CUDA_RUNNER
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
#endif
  if (a.cpu_reaction) {
    auto& rule=a.activation;
    try {
      if (original && input.read_restart && options.restart_directory.empty())
        rule.physical(input.restart,c.step,c.time);
      valid=rule.valid();
    } catch (const std::exception& e) {
      std::fprintf(stderr,"COAST rank=%d temperature=%s\n",a.rank,e.what());
      valid=false;
    }
    if (!a.minimum(valid ? 1.f : 0.f)) return {StatusCode::invalid_case,10511U};
    const double settings[]={rule.range.minimum_k,rule.range.maximum_k,
        double(rule.min_explicit),double(rule.max_explicit),double(rule.legacy),double(rule.origin)};
    constexpr int width=sizeof(settings)/sizeof(settings[0]);
    double root[width];
    std::copy_n(settings,width,root);
    if (MPI_Bcast(root,width,MPI_DOUBLE,0,comm)!=MPI_SUCCESS ||
        !a.minimum(std::equal(root,root+width,settings) ? 1.f : 0.f))
      return {StatusCode::invalid_case,10511U};
    model.reactor.activation=rule;
    if (!a.rank)
      std::printf("REACTION temperature_min_k=%.17g temperature_max_k=%.17g "
                  "upper_inclusive=%d min_source=%s max_source=%s history=%s\n",
                  rule.range.minimum_k,rule.range.maximum_k,int(rule.range.upper_inclusive),
                  rule.legacy?"legacy":rule.min_explicit?"input":"default",
                  rule.legacy?"legacy":rule.max_explicit?"input":"default",rule.source());
  } else {
    // The device implementation retains its original interval.
    model.reactor.activation.range.minimum_k=600.;
    model.reactor.activation.legacy=true;
  }
  // The spray deck and compact partition input do not specify growth
  // controls. Preserve their actual step policy, not a display default.
  if (original) {
    c.tvd_mach=input.high_mach_tvd_threshold;
    if (!coupled) {
      c.cap=input.time_step_cap_enabled ? input.time_step_max : 0.f;
      c.growth=input.time_step_growth_limit;
    }
  }
  const bool trace_import=trace && a.acoustic && !coupled && !a.archive_absolute &&
                          input.read_restart && options.restart_directory.empty();
  // These values determine the communication schedule across blocks.
  if (a.acoustic) {
    a.back_pressure=input.pressure;
    a.acoustic_gas=model.thermal;
#ifndef HUNDUN_CUDA_RUNNER
    if (coupled) a.acoustic_gas=spray.gas->recovery<4>(true);
    if (coupled && !a.rank)
      std::printf("SPRAY gas_table_K=[%.10g,%.10g] enthalpy_repair=off\n",
                  a.acoustic_gas.minimum_temperature,a.acoustic_gas.maximum_temperature);
#endif
    model.acoustic=true;
    if (trace_import) trace_import_pressure(a);
    if (!start_storage(a,!options.restart_directory.empty(),options.resident_cuda))
      return {StatusCode::invalid_case,10511U};
  }
  const int channels=(a.has("fsc2") ? 1 : 0) | (a.has("heat_fg") ? 2 : 0);
  const int controls[]={a.blocks_x,a.blocks_z,c.step,c.sweeps,channels,a.pdf.fields,a.pdf.species,
                        int(a.scheme_d),int(a.archive_absolute),int(a.pressure_law()),int(a.use_ij)};
  constexpr int count=sizeof(controls)/sizeof(controls[0]);
  int low[count],high[count];
  MPI_Allreduce(controls,low,count,MPI_INT,MPI_MIN,comm);
  MPI_Allreduce(controls,high,count,MPI_INT,MPI_MAX,comm);
  if (!std::equal(low,low+count,high) || a.minimum(c.time)!=a.maximum(c.time) ||
      a.minimum(a.dt)!=a.maximum(a.dt) || a.minimum(c.cap)!=a.maximum(c.cap) ||
      a.minimum(c.growth)!=a.maximum(c.growth) || a.minimum(c.tvd_mach)!=a.maximum(c.tvd_mach))
    return {StatusCode::invalid_case,10511U};
  // Both acoustic routes rebuild the actual pressure rows on every
  // correction. Only the first IJ preconditioner of this sweep is reused.
  if (a.reuse_amg && (!a.acoustic || !a.use_ij)) {
    if (!a.rank) std::fprintf(stderr,"--reuse-amg requires acoustic pressure with HYPRE IJ\n");
    return {StatusCode::invalid_case,10511U};
  }
  auto order=a.pdf.order;
  if (MPI_Bcast(order.data(),a.pdf.components,MPI_INT,0,comm)!=MPI_SUCCESS ||
      !a.minimum(order==a.pdf.order ? 1.f : 0.f)) return {StatusCode::invalid_case,10511U};
#ifdef HUNDUN_CUDA
  GasRun resident;
  if (options.resident_cuda) {
    if (input.turbread) {
      std::fprintf(stderr,"cuda-resident cannot import external statistics\n");
      return {StatusCode::invalid_case,10511U};
    }
    if (!resident.open(a,c,model)) return {StatusCode::invalid_plan,10511U};
    archive.log.resident=true;
  }
#else
  if (options.resident_cuda) return {StatusCode::invalid_plan,10511U};
#endif
#ifndef HUNDUN_CUDA_RUNNER
  DeviceRun accelerator;
  if(options.use_cuda) {
    if(!a.use_ij || !a.local_transport() || a.pdf.components!=device::width) {
      std::fprintf(stderr,"CUDA requires local JL4 transport without coupled ghosts and HYPRE IJ\n");
      return {StatusCode::invalid_case,10511U};
    }
    if(!accelerator.initialize({a.nx,a.ny,a.nz},a.i("imbflag"),a.f("ajc")))
      return {StatusCode::invalid_plan,10511U};
    a.device=&accelerator;
  }
#endif
  if (!a.rank) {
    std::error_code error;
    valid=std::filesystem::create_directories(options.run_directory,error);
    if (!error && original && std::filesystem::is_directory(options.run_directory)) valid=true;
    std::printf("CONTROL deck=%s material=%s cap_s=%.9g growth=%.9g tvd_mach=%.9g velocity_clip=off\n",
                original ? (input.json ? "json" : "d") : "partitions",
                c.spray ? "spray" : model.gas ? "gas" : "jl4", c.cap,c.growth,c.tvd_mach);
    std::printf("SCHEME advection=%s solver=%s pc=%s pressure=%s\n",
                kTvd.name,kBicgstab.name,kBicgstab.preconditioner,
                options.resident_cuda?"cuda_gmres_diag":a.use_ij?"hypre_ij_boomeramg":"cg");
    std::printf("PRESSURE law=%s archive=%s p=%s eos=%s work=%s compress_row=%d "
                "outlet=%s flux=%s air=%s tvd=%s noninlet_velocity=%s\n",
                a.pressure_name(),a.archive_absolute ? "absolute" : "mechanical",
                a.acoustic ? "gauge" : a.compress_row() ? "absolute" : "mechanical",
                a.fixed_pressure() ? "reference" : "absolute",
                a.acoustic ? ((c.spray || a.conservative_pdf) ? "total_energy" : "material") : a.compress_row() ? "pdf" : "none",int(a.compress_row()),
                a.isentropic_outlet ? "isentropic" : a.radiation_outlet ? "radiation" : a.mean_outlet ? "mean_pressure" : a.acoustic ? "impedance" : a.liquid ? "balanced" :
                a.compress_row() ? "pressure" : "zero_gradient",
                a.smooth_flux() ? "smooth" : "cartesian",
                a.routes ? "routed" : a.prescribe_air() ? "prescribed" : "interpolated",
                a.force_tvd() ? "always" : "partition_mach",
                a.acoustic || a.liquid ? "current" : "centered");
    if(a.acoustic && a.use_ij && !options.resident_cuda)
      std::printf("IJ_POLICY preconditioner=%s\n",a.reuse_amg ? "one_per_sweep" : "one_per_correction");
    if (a.conservative_pdf)
      std::printf("PDF_CARRIER mean=bounded_transport work=total_energy flux=projected\n");
    if(a.aligned_gas()) {
      std::printf("PDF_OVERLAP tvd=current_sweep depth=2 outlet_moments=post_work\n");
      std::printf("JL4_THERMO minimum_K=%.10g nitrogen_cp_tangent_below_K=%.10g enthalpy_repair=off pdf_enthalpy=%s\n",
                  model.thermal.minimum_temperature,model.thermal.cold.edge,
                  model.scheme_d && !a.shared ? "conservative" : "off");
    }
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
  if (original) {
#ifndef HUNDUN_CUDA_RUNNER
    if (coupled) spray.inventory(a,c.step);
#endif
    archive.initial=c.step;
    archive.log.root=options.run_directory;
    archive.log.log_dir=input.log_dir;
    archive.log.info_dir=input.info_dir;
    archive.log.screen_file=input.screen_file;
    archive.log.performance_monitor=input.performance_monitor;
    archive.log.seed=input.seed;
    archive.log.debug_info=input.debug_mode && input.rank_info;
    if (!archive.samples.open(a,input,c,!options.restart_directory.empty()))
      return {StatusCode::invalid_case,10512U};
#ifdef HUNDUN_CUDA
    if (options.resident_cuda && (input.turbstat || input.probe) &&
        !resident.bind_samples(a,input,archive.samples)) return {StatusCode::invalid_plan,10512U};
#endif
    if (!archive.screen.open(a,archive.log,c.step)) return {StatusCode::invalid_case,10512U};
    if (!archive.ports.write(a,c,options.run_directory,true)) return {StatusCode::io_failure,10512U};
    log.screen=&archive.screen;
    if (trace_import) trace_import_velocity(a);
    if (trace && !coupled) trace_coast_start(a,input);
    archive.start=MPI_Wtime();
    if (!a.rank) std::printf("ARCHIVE startup_s=%.6f\n",archive.start-start);
  }
  report.accepted_steps=c.step;
  report.final_time=c.time;
  const auto advance=[&](StepStamp& stamp) -> Status {
    report.failure_phase=ApplicationFailurePhase::advance;
    const Status status=
#ifdef HUNDUN_CUDA
      options.resident_cuda ? resident.advance(a,c,log,timer,trace) :
#endif
#ifdef HUNDUN_CUDA_RUNNER
      Status{StatusCode::invalid_plan,10511U};
#else
      advance_step(a,c,model,trace,timer,log);
    if (status && a.device) a.device->report(c.step);
#endif
    if (status) stamp={static_cast<std::uint64_t>(c.step),c.time,true};
    return status;
  };
  const auto poll=[&](WriteRequest& request) -> Status {
    if (original) {
      const char* marker=options.resident_cuda && !a.rank ? std::getenv("HF_LOCAL_STOP") : nullptr;
      std::error_code stop_error;
      const bool stop=(marker && *marker && std::filesystem::exists(marker,stop_error)) ||
          c.time>input.tlast ||
          (input.texec>0 && MPI_Wtime()-archive.start>=3600.*input.texec);
      request.stop=a.maximum(stop ? 1.f : 0.f)>0;
    }
    return {};
  };
  const auto publish=[&](const WriteSchedule& writes) -> Status {
    if (!archive.ports.write(a,c,options.run_directory,false)) return {StatusCode::io_failure,10517U};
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
    if (original && (input.turbstat || input.probe)) {
      timer.phase(5U);
      const double start_cpu=CoastCpu::now();
      const std::vector<ProbeReading>* readings=nullptr;
#ifdef HUNDUN_CUDA
      if (options.resident_cuda) {
        if (!resident.take_samples(a,input,c)) return {StatusCode::invalid_case,10517U};
        readings=&resident.readings;
      }
#endif
      if (!archive.samples.sample(a,input,c,options.run_directory,readings))
        return {StatusCode::invalid_case,10517U};
      if (!a.rank) archive.screen.cpu.statistics.record(start_cpu);
    }
#ifndef HUNDUN_CUDA_RUNNER
    if (coupled) {
      timer.phase(5U);
      spray.inventory(a,c.step);
      timer.phase(6U);
      report.failure_phase=ApplicationFailurePhase::restart;
      // A traced native continuation can verify every persisted record
      // without writing a second full generation for the same last step.
      const bool audit=trace && writes.done() && !options.restart_directory.empty();
      if ((writes.restart || audit) && !options.spray_prefix && !options.spray_volume_control &&
          !spray.save(a,archive.layout,c,options.run_directory,!writes.restart))
        return {StatusCode::invalid_case,10517U};
      // The acoustic state cannot be resumed from a fixed-pressure export.
      if (writes.done() && !a.acoustic && !spray.publish(a,archive.layout,c,options.run_directory))
        return {StatusCode::invalid_case,10517U};
      const bool saved=(!options.spray_prefix && !options.spray_volume_control && writes.restart) ||
                       (writes.done() && !a.acoustic);
      if (!save_coast_archive(a,c,archive,log,writes.done(),saved)) return {StatusCode::invalid_case,10517U};
      return {};
    }
#endif
    if (original) {
      timer.phase(4U);
      report.failure_phase=ApplicationFailurePhase::restart;
      const bool native_only=a.shared || (a.acoustic && !a.archive_absolute);
#ifdef HUNDUN_CUDA
      if (options.resident_cuda) {
        const bool visit=input.plot_due(c.step,writes.done());
        const bool physical=a.archive_absolute && (input.write_restart || input.write_pdf) &&
                            input.save_due(c.step,writes.done());
        if ((writes.restart || visit || physical) && !resident.output(a,visit))
          return {StatusCode::invalid_case,10517U};
      }
#endif
      if (native_only && writes.restart && !checkpoint(a,options.run_directory,c))
        return {StatusCode::invalid_case,10517U};
      if (!save_coast_archive(a,c,archive,log,writes.done(),native_only && writes.restart))
        return {StatusCode::invalid_case,10517U};
      if (native_only) return {};
    }
#ifndef HUNDUN_CUDA_RUNNER
    if (variable && writes.visit) {
      timer.phase(4U);
      report.failure_phase=ApplicationFailurePhase::visit;
      if (!gas_visit(a,c,options.run_directory,model.reference_pressure))
        return {StatusCode::invalid_case,10517U};
    }
#endif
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
