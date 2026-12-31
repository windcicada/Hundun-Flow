// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#ifdef HUNDUN_COAST_RUNTIME
#include "app_step_detail.hpp"
#include "flow_storage_detail.hpp"
#include "app_coast_spray_detail.hpp"
#include "pdf_kerosene_detail.hpp"
#include "app_advance_detail.hpp"
#include "flow_predict_detail.hpp"
#include "pdf_noise_detail.hpp"
#include <cstdio>
#include <limits>

namespace hundun::detail {

namespace {
// The partitioned algorithm works in place and terminates on failure.
// All three deck readers and the imported blocks supply these same views.
struct PartitionTrial {
  CoastBlock& a;
  CaseConfig& c;
  ReactingModel& model;
  CoastStepLog& log;
  bool trace;
  CoastCpu* cpu;
  ReactingWork work{};
  Status status{};
  double tick{},pdf{},motion{};

  bool fail(std::uint32_t code) {
    status={StatusCode::invalid_plan,code};
    return false;
  }

  bool begin_fields() {
    if (a.isentropic_outlet && !sample_outlet_sound(a)) return fail(10516U);
    if (a.radiation_outlet && trace && !report_exit(a,false)) return fail(10516U);
    if (c.spray) {
      const auto& s=*c.spray;
      const bool ready=s.stream && s.state.history.step==c.step && *a.i("istep")==c.step;
      if (!a.minimum(ready ? 1.f : 0.f)) return fail(10519U);
      // Startup recovery supplied the first viscosity. Subsequent steps
      // use the last committed temperature and composition before CFL.
      if (a.has("kappa") && !viscosity_kerosene(a,*s.gas)) return fail(10513U);
    }
    std::copy_n(a.f("gj"),a.n,a.f("start_gj"));
    const float previous_dt=a.dt;
    if (!prepare_flow(a,a.d("wm"),model.thermal,model.gas)) return fail(10513U);
    a.dt=a.shared ? a.shared->control.dt : c.time_step(a.dt,previous_dt);
    if (cpu) cpu->boundary.record(tick);
    if (log.screen) log.screen->capture_inlet(a);
    return true;
  }

  bool prepare_sources() {
    const float resolution=model.gas && model.gas->molar_limiter ?
        float(GasPhase::molar_tolerance) : 0.f;
    if (c.spray) {
      auto& s=*c.spray;
      const double start=cpu ? CoastCpu::now() : 0.;
      if (!advance_spray(a,s.grid,s.layout,s.injection,s.state,*s.gas,s.pressure,s.exchange,*s.stream,
                         trace && a.acoustic && !s.injection.prefix))
        return fail(10519U);
      if (a.radiation_outlet) a.vapor_rate=s.exchange.delivered[0];
      if (cpu) cpu->spray.record(start);
      s.noise(a);
    }
    else if (!(a.shared ? a.shared->noise(a) : sample_pdf(a))) return fail(10514U);
    if (!stochastic_source(a,resolution)) return fail(10514U);
    pdf=MPI_Wtime();
    model.reactor.dt=a.dt;
    if (trace && !a.rank) {
      std::printf("PREP dt=%.12g norm=%.10g %.10g %.10g %.10g sign=",a.dt,
                  a.f("rnorm")[0],a.f("rnorm")[3],a.f("rnorm")[4],a.f("rnorm")[6]);
      for (int i=0;i<3*a.pdf.fields;++i) std::printf("%c",a.f("xrand")[i]>0 ? '+' : '-');
      std::puts("");
    }
    return true;
  }

  bool solve_material() {
    if (cpu) tick=CoastCpu::now();
    auto* rows=cpu ? &log.rows : nullptr;
    const bool audit=trace && !a.device && a.acoustic && (a.conservative_pdf || c.spray);
    const bool valid=c.spray
        ? advance_kerosene(a,*c.spray->gas,c.spray->state,work,rows,cpu,audit)
        : advance_reacting(a,model,work,rows,cpu,audit);
    if (!valid) {
      if (!a.rank || work.status)
        std::fprintf(stderr,"COAST rank=%d pdf=%lld/%lld active=%lld vode=%d defect=%.9g\n",
                    a.rank,work.solves,work.iterations,work.active,work.status,work.defect);
      return fail(10515U);
    }
    if(audit) {
      using T=PdfPower;
      std::array<double,T::count> heat{};
      if(MPI_Reduce(work.heat.value.data(),heat.data(),T::count,MPI_DOUBLE,MPI_SUM,0,a.comm)!=MPI_SUCCESS)
        return fail(10515U);
      if(!a.rank) {
        std::printf("INLET_POWER normal_diffusion_W=%.17g interpolation_W=%.17g\n",
                    heat[T::normal],heat[T::interpolation]);
        std::printf("AUXILIARY_H start_J=%.17g transported_J=%.17g inlet_W=%.17g outlet_W=%.17g "
                    "immersed_W=%.17g spray_W=%.17g density_W=%.17g equation_W=%.17g absolute_W=%.17g\n",
                    heat[T::start],heat[T::transported],heat[T::inlet],heat[T::outlet],
                    heat[T::immersed],heat[T::spray],heat[T::density],heat[T::equation],heat[T::absolute]);
      }
    }
    motion=MPI_Wtime();
    if (cpu) {
      cpu->pdf.record(tick);
      tick=CoastCpu::now();
    }
    return true;
  }

  Status solve_flow() {
    if (!advance_flow(a,c.sweeps,log.flow,cpu,c.tvd_mach,trace && (c.spray || a.acoustic)))
      return {StatusCode::invalid_plan,10516U};
    if (a.radiation_outlet && trace && !report_exit(a,true)) return {StatusCode::invalid_plan,10516U};
    if (cpu) cpu->flow.record(tick);
    if (c.spray && !c.spray->finish(a)) return {StatusCode::invalid_plan,10519U};
    return {};
  }
};
}  // namespace

Status advance_step(CoastBlock& a,CaseConfig& c,ReactingModel& model,
                    bool trace,LocalPhaseTimer<9U>& timer, CoastStepLog& log) {
  const MPI_Comm comm=a.comm;
  auto& flow=log.flow;
  auto* cpu=log.screen && !a.rank ? &log.screen->cpu : nullptr;
  PartitionTrial trial{a,c,model,log,trace,cpu};
  log.dt_before=a.dt;
  log.rows.clear();
  if (cpu) log.rows.reserve(a.pdf.equations);
  trial.tick=cpu ? CoastCpu::now() : 0.;
  timer.phase(2U);
  const double begin=MPI_Wtime();
  const auto result=advance_equations(trial,trace && !a.rank);
  if (!result) return result;
  const auto& work=trial.work;
  const double pdf=trial.pdf,motion=trial.motion;
  // The legacy screen also checks the primitive solution at step end.
  // Sample the original cell values here, without clipping or rescaling.
  // Mechanical pressure can be negative throughout a low-Mach block.
  float extrema[]={0,0,std::numeric_limits<float>::lowest(),0,0};
  const auto* derivative=a.f("drhodp");
  const auto *rho=a.f("rho"), *t=a.f("temp"), *p=a.f("p"), *f=a.f("f");
  const auto* flag=a.i("imbflag");
  a.each([&](int j,int,int,int) {
    if (flag[j]!=1) return;
    const float u=f[j],v=f[j+a.n],w=f[j+2*a.n];
    const float speed2=u*u+v*v+w*w;
    if (!(rho[j]>0 && (!a.compress_row() || p[j]>0) && t[j]>0 && std::isfinite(rho[j]+p[j]+t[j]+speed2)))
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
  if (model.gas) *a.f("gas_time")=c.time;
  MPI_Barrier(comm);
  const double end=MPI_Wtime();
  if (model.gas) model.gas->diagnostics(a,c.step);
  timer.phase(3U);
  double seconds[]={pdf-begin,motion-pdf,end-motion,end-begin};
  MPI_Allreduce(MPI_IN_PLACE,seconds,4,MPI_DOUBLE,MPI_MAX,comm);
  long long counts[]={work.active,work.steps,work.evaluations,work.jacobians,work.limited,
                      work.temperature_skips};
  MPI_Allreduce(MPI_IN_PLACE,counts,6,MPI_LONG_LONG_INT,MPI_SUM,comm);
  if (trace) {
    for (std::size_t i=0;i<flow.size();++i) {
      const float peak=a.maximum(flow[i].peak_mach);
      const int switched=int(a.sum(flow[i].velocity_tvd ? 1.f : 0.f));
      if (c.spray) {
        using B=FlowBudget;
        std::array<double,B::count> total{};
        MPI_Reduce(flow[i].budget.sum.data(),total.data(),B::count,MPI_DOUBLE,MPI_SUM,0,comm);
        if (!a.rank && total[B::volume]>0 && total[B::faces]>0) {
          const auto rms=[&](int k,int n){return std::sqrt(total[k]/total[n]);};
          std::printf("PROJECTION step=%d outer=%zu predictor_rms_m_s=%.12g correction_rms_m_s=%.12g "
                      "increment_rms_m_s=%.12g mean_dp_Pa=%.12g faces=%.0f predicted_rms_kg_s=%.12g "
                      "change_rms_kg_s=%.12g corrected_rms_kg_s=%.12g inlet_kg_s=%.12g "
                      "outlet_kg_s=%.12g interface_net_kg_s=%.12g\n",c.step,i+1,
                      rms(B::predictor,B::volume),rms(B::correction,B::volume),rms(B::increment,B::volume),
                      total[B::pressure]/total[B::volume],total[B::faces],rms(B::incoming,B::faces),
                      rms(B::change,B::faces),rms(B::delivered,B::faces),
                      total[B::inlet],total[B::outlet],total[B::interface_net]);
        }
      }
      if (!a.rank) {
        if (a.compress_row()) {
          std::printf("SWEEP step=%d outer=%zu entry_mach=%.9g tvd_ranks=%d\n",
                      c.step,i+1,peak,switched);
        } else if (a.acoustic) {
          std::printf("SWEEP step=%d outer=%zu eos=acoustic entry_mach=%.9g tvd_ranks=%d\n",
                      c.step,i+1,peak,switched);
        } else {
          std::printf("SWEEP step=%d outer=%zu eos=fixed tvd_ranks=%d\n",c.step,i+1,switched);
        }
      }
    }
  }
  if (!a.rank) {
    unsigned it=0;
    for (std::size_t i=0;i<flow.size();++i) {
      int slot=0;
      for (auto& r:flow[i].equation) {
        if (slot==3 && !a.i("icycl")[4]) { ++slot; continue; }
        it+=r.iterations;
        if (trace) std::printf("FLOW step=%d sweep=%zu slot=%d it=%u initial=%.9g err=%.9g\n",
                                c.step,i+1,slot,r.iterations,r.initial,r.error);
        ++slot;
      }
    }
    if (a.compress_row()) {
      std::printf("EXTREMA step=%d T_K=%.9g p_Pa=%.9g speed_m_s=%.9g mach=%.9g\n",
                  c.step,extrema[1],extrema[2],std::sqrt(extrema[3]),extrema[4]);
    } else if (a.acoustic) {
      std::printf("EXTREMA step=%d T_K=%.9g gauge_p_Pa=%.9g absolute_p_Pa=%.9g "
                  "speed_m_s=%.9g mach=%.9g\n",c.step,extrema[1],extrema[2],
                  a.back_pressure+extrema[2],std::sqrt(extrema[3]),extrema[4]);
    } else {
      std::printf("EXTREMA step=%d T_K=%.9g mechanical_p_Pa=%.9g speed_m_s=%.9g\n",
                  c.step,extrema[1],extrema[2],std::sqrt(extrema[3]));
    }
    if (a.cpu_reaction)
      std::printf("REACTION step=%d temperature_skipped=%lld integrated=%lld\n",c.step,counts[5],counts[0]);
    std::printf("COAST step=%d t=%.10g dt=%.10g pdf=%lld/%lld defect=%.9g "
                "active=%lld %s=%lld rhs=%lld jac=%lld limited=%lld flow=%zu/%u "
                "prepare_s=%.6f reacting_s=%.6f flow_s=%.6f total_s=%.6f\n",
                c.step,c.time,a.dt,work.solves,work.iterations,work.defect,
                counts[0],model.gas && !a.shared ? "cvode" : "vode",counts[1],model.gas?-1LL:counts[2],model.gas?-1LL:counts[3],counts[4],
                (4+int(a.i("icycl")[4]>0))*flow.size(),it,seconds[0],seconds[1],seconds[2],seconds[3]);
    std::fflush(stdout);
  }
  return {};
}

}  // namespace hundun::detail
#endif
