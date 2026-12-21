// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "app_driver_detail.hpp"
#include <cstdio>

#ifdef HUNDUN_COAST_RUNTIME
#include "io_coast_detail.hpp"
#include "pdf_mix_registry_detail.hpp"
#include "pdf_reaction_detail.hpp"
#include "flow_predict_detail.hpp"
#include "pdf_noise_detail.hpp"
#include "flow_step_detail.hpp"
#include <iomanip>
#include <type_traits>

namespace hundun::detail {
namespace {

extern "C" std::remove_pointer_t<JlVode::Entry> dvode_;

// libgfortran.so.5 rank-one descriptor for RANDOM_SEED. Only the root
// consumes that stream. The checkpoint stores its post-draw state.
struct Seed {
  int* data;
  std::int64_t offset=-1;
  std::uint64_t length=4;
  std::int32_t version=0;
  std::int8_t rank=1, type=1;
  std::int16_t attribute=0;
  std::int64_t span=4, stride=1, first=1, last=8;
};
extern "C" void _gfortran_random_seed_i4(int*,Seed*,Seed*);
extern "C" void _gfortran_random_r4(float*);

bool sample(CoastBlock& a) {
  auto* x=a.f("xrand");
  if (!a.rank) {
    Seed seed{a.i("random")};
    _gfortran_random_seed_i4(nullptr,&seed,nullptr);
    for (int i=0;i<4;i+=2) for (int j=0;j<3;++j) {
      float z;
      _gfortran_random_r4(&z);
      x[i+4*j]=z>=.5f ? 1.f : -1.f;
      x[i+4*j+1]=-x[i+4*j];
    }
    _gfortran_random_seed_i4(nullptr,nullptr,&seed);
  }
  return MPI_Barrier(a.comm)==MPI_SUCCESS &&
         MPI_Bcast(x,12,MPI_FLOAT,0,a.comm)==MPI_SUCCESS;
}

using Path=std::filesystem::path;
struct Control {
  int step{}, sweeps{};
  float time{};
};

void read_case(CoastBlock& a, const ApplicationRunOptions& options,
               Control& c, ReactingModel& model) {
  const auto& root=options.case_root;
  std::ifstream config(root/"coast.in");
  std::string kind;
  float rate{},temp{},pressure{};
  int size{},seeds{};
  MPI_Comm_size(a.comm,&size);
  _gfortran_random_seed_i4(&seeds,nullptr,nullptr);
  if (!(config>>kind>>a.blocks_x>>a.blocks_z>>c.step>>c.time>>c.sweeps>>rate>>temp>>pressure)
      || kind!="coast-jl4-iem" || a.blocks_x<=0 || a.blocks_z<=0
      || a.blocks_x*std::int64_t(a.blocks_z)!=size || seeds!=8 || c.sweeps<1
      || !(rate>0 && temp>0 && pressure>0) || options.initial_state ||
      !options.restart_source_case.empty() || options.end_time!=0 ||
      options.restart_history_policy!=RestartHistoryPolicy::require_compatible ||
      options.restart_storage_compatibility!=RestartStorageCompatibility::strict)
    throw std::runtime_error("unsupported COAST case or run controls");
  const bool resume=!options.restart_directory.empty();
  auto source=resume ? options.restart_directory : root;
  if (resume) {
    Path manifest=source/"coast.restart";
    if (std::filesystem::is_regular_file(source)) {
      manifest=source;
      source=manifest.parent_path();
    }
    std::ifstream restart(manifest);
    int x{},z{},sweeps{};
    std::string id;
    if (!(restart>>id>>x>>z>>c.step>>c.time>>sweeps) || id!=kind ||
        x!=a.blocks_x || z!=a.blocks_z || sweeps!=c.sweeps)
      throw std::runtime_error("incompatible COAST checkpoint");
  }
  if (c.step<0 || options.steps>std::uint64_t(INT32_MAX-c.step) || !(c.time>=0))
    throw std::runtime_error("time range");
  a.load(root/("grid"+a.suffix()),false);
  a.load(source/("state"+std::to_string(c.step)+a.suffix()),true);
  a.prepare(root);
  if (*a.i("istep")!=c.step) throw std::runtime_error("checkpoint step mismatch");
  *a.i("niter")=c.sweeps;
  *a.arrays["inlet_rate"].allocate<float>(1)=rate;
  *a.arrays["inlet_temp"].allocate<float>(1)=temp;
  *a.arrays["inlet_pressure"].allocate<float>(1)=pressure;
  auto& m=model.reactor.mechanism;
  std::ifstream rates(root/"rates.txt");
  for (int i=0;i<7;++i) {
    auto& row=m.species[i];
    rates>>m.weight[i]>>row.weight>>row.split;
    for (auto& x:row.low) rates>>x;
    for (auto& x:row.high) rates>>x;
    if (m.weight[i]!=a.d("wm")[i]) throw std::runtime_error("species order");
    model.reactor.formation[i]=a.d("enth_fg")[i];
  }
  for (auto& r:m.reaction) rates>>r.a>>r.b>>r.ta;
  model.thermal.minimum_temperature=273.15f;
  std::ifstream table(root/"tables");
  table>>model.thermal.gas_constant;
  for (auto& row:model.thermal.table) {
    double w,s;
    table>>row.split>>w;
    for (auto& x:row.high) table>>x;
    table>>s;
    for (auto& x:row.low) table>>x;
    table>>s;
  }
  model.reference_pressure=pressure;
  model.solver={dvode_,1e-8,{},5000};
  // DVODE initializes its tolerances on entry. Its backing array in a
  // cold mesh image has no defined value.
  model.solver.absolute.fill(1.e-14);
  const auto iem=comb::Iem{*a.f("pdf_mix_cd_value")};
  model.mixing=iem.transport(comb::PdfMath::vector);
  model.epsilon=*a.f("uround");
  if (!rates || !table || !model.mixing.supported()) throw std::runtime_error("JL4/IEM data");
}

bool checkpoint(CoastBlock& a,const Path& dir,const Control& c) {
  const auto path=dir/("state"+std::to_string(c.step)+a.suffix());
  bool ok=true;
  try { a.write(path); } catch (...) { ok=false; }
  if (a.minimum(ok)==0.f) return false;
  if (!a.rank) {
    const Path record=dir/("coast."+std::to_string(c.step));
    std::ofstream commit(dir/"coast.writing");
    commit<<"coast-jl4-iem "<<a.blocks_x<<' '<<a.blocks_z<<' '<<c.step<<' '
          <<std::setprecision(9)<<c.time<<' '<<c.sweeps<<'\n';
    commit.close();
    std::error_code error;
    if (commit) std::filesystem::rename(dir/"coast.writing",record,error);
    if (commit && !error) std::filesystem::copy_file(record,dir/"coast.pending",error);
    if (commit && !error) std::filesystem::rename(dir/"coast.pending",dir/"coast.restart",error);
    ok=commit && !error;
  }
  return a.minimum(ok)!=0.f;
}

}  // namespace

Status run_coast(MPI_Comm comm,const ApplicationRunOptions& options,
                 ApplicationRunReport& report,bool trace,LocalPhaseTimer<9U>& timer) {
  CoastBlock a(comm);
  Control c;
  ReactingModel model{};
  bool valid=true;
  report.failure_phase=options.restart_directory.empty() ?
      ApplicationFailurePhase::initialize : ApplicationFailurePhase::restart_load;
  try { read_case(a,options,c,model); }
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
    ReactingWork work{};
    std::vector<FlowSweep> flow;
    timer.phase(2U);
    const double begin=MPI_Wtime();
    std::copy_n(a.f("gj"),a.n,a.f("start_gj"));
    if (!prepare_flow(a,a.d("wm"),model.thermal)) return {StatusCode::invalid_plan,10513U};
    if (!sample(a) || !stochastic_source(a)) return {StatusCode::invalid_plan,10514U};
    const double pdf=MPI_Wtime();
    model.reactor.dt=a.dt;
    if (!a.rank && trace) {
      std::printf("PREP dt=%.12g norm=%.10g %.10g %.10g %.10g sign=",a.dt,
                  a.f("rnorm")[0],a.f("rnorm")[3],a.f("rnorm")[4],a.f("rnorm")[6]);
      for (int i=0;i<12;++i) std::printf("%c",a.f("xrand")[i]>0 ? '+' : '-');
      std::puts("");
    }
    if (!advance_reacting(a,model,work)) {
      if (!a.rank || work.status)
        std::fprintf(stderr,"COAST rank=%d pdf=%lld/%lld active=%lld vode=%d defect=%.9g\n",
                    a.rank,work.solves,work.iterations,work.active,work.status,work.defect);
      return {StatusCode::invalid_plan,10515U};
    }
    const double motion=MPI_Wtime();
    if (!advance_flow(a,c.sweeps,flow)) return {StatusCode::invalid_plan,10516U};
    // The legacy screen also checks the primitive solution at step end.
    // Sample the original cell values here, without clipping or rescaling.
    float extrema[]={0,0,0,0,0};
    const auto* derivative=a.f("drhodp");
    const auto *rho=a.f("rho"), *t=a.f("temp"), *p=a.f("p"), *f=a.f("f");
    const auto* flag=a.i("imbflag");
    a.each([&](int j,int,int,int) {
      if (flag[j]!=1) return;
      const float u=f[j],v=f[j+a.n],w=f[j+2*a.n];
      const float speed2=u*u+v*v+w*w;
      if (!(rho[j]>0 && p[j]>0 && t[j]>0 && std::isfinite(rho[j]+p[j]+t[j]+speed2)))
        extrema[0]=1.f;
      extrema[1]=std::max(extrema[1],t[j]);
      extrema[2]=std::max(extrema[2],p[j]);
      extrema[3]=std::max(extrema[3],speed2);
      extrema[4]=std::max(extrema[4],std::sqrt(speed2)*std::sqrt(derivative[j]));
    });
    MPI_Allreduce(MPI_IN_PLACE,extrema,5,MPI_FLOAT,MPI_MAX,comm);
    if (extrema[0]!=0.f) return {StatusCode::invalid_plan,10518U};
    c.time+=a.dt;
    *a.i("istep")=++c.step;
    *a.f("dtim")=a.dt;
    MPI_Barrier(comm);
    const double end=MPI_Wtime();
    timer.phase(3U);
    double seconds[]={pdf-begin,motion-pdf,end-motion,end-begin};
    MPI_Allreduce(MPI_IN_PLACE,seconds,4,MPI_DOUBLE,MPI_MAX,comm);
    long long counts[]={work.active,work.steps,work.evaluations,work.jacobians,work.limited};
    MPI_Allreduce(MPI_IN_PLACE,counts,5,MPI_LONG_LONG_INT,MPI_SUM,comm);
    if (trace) {
      for (std::size_t i=0;i<flow.size();++i) {
        const float peak=a.maximum(flow[i].peak_mach);
        const int switched=int(a.sum(flow[i].velocity_tvd ? 1.f : 0.f));
        if (!a.rank)
          std::printf("SWEEP step=%d outer=%zu entry_mach=%.9g tvd_ranks=%d\n",
                      c.step,i+1,peak,switched);
      }
    }
    if (!a.rank) {
      unsigned it=0;
      for (std::size_t i=0;i<flow.size();++i) {
        int slot=0;
        for (auto& r:flow[i].equation) {
          it+=r.iterations;
          if (trace) std::printf("FLOW step=%d sweep=%zu slot=%d it=%u initial=%.9g err=%.9g\n",
                                  c.step,i+1,slot,r.iterations,r.initial,r.error);
          ++slot;
        }
      }
      std::printf("EXTREMA step=%d T_K=%.9g p_Pa=%.9g speed_m_s=%.9g mach=%.9g\n",
                  c.step,extrema[1],extrema[2],std::sqrt(extrema[3]),extrema[4]);
      std::printf("COAST step=%d t=%.10g dt=%.10g pdf=%lld/%lld defect=%.9g "
                  "active=%lld vode=%lld rhs=%lld jac=%lld limited=%lld flow=%zu/%u "
                  "prepare_s=%.6f reacting_s=%.6f flow_s=%.6f total_s=%.6f\n",
                  c.step,c.time,a.dt,work.solves,work.iterations,work.defect,
                  counts[0],counts[1],counts[2],counts[3],counts[4],
                  5*flow.size(),it,seconds[0],seconds[1],seconds[2],seconds[3]);
      std::fflush(stdout);
    }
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
