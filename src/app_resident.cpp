// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12


#if defined(HUNDUN_COAST_RUNTIME) && defined(HUNDUN_CUDA)
#include "app_resident_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <exception>

namespace hundun::detail {
namespace {

bool unsupported(const char* phase) {
  std::fprintf(stderr,"cuda-resident: could not initialize %s for this JL4 gas case\n",phase);
  return false;
}

PdfResult row(const device::Answer& value) {
  return {value.iterations,value.initial,value.error,value.valid==1};
}

void mixing_report(CoastBlock& a,int step,const device::StepLog& log) {
  using O=device::Observation;
  const auto& r=log.chemistry;
  const auto& obs=log.totals;
  const auto* m=obs.mix;
  const double v=m[O::volume];
  char text[640]{};
  std::snprintf(text,sizeof(text),
      "TCR SCHEME D step=%9d known/free/changed/gradient/risk/history= %d %d %d %d %d %d "
      "sweeps=%d flips=%d energy= %.10e %.10e\n"
      "TCR VOLUME MEAN kappa=%.12g var_Y_CH4_before=%.12g after=%.12g predicted=%.12g\n",
      step,r.known,r.free,r.changed,obs.gradient,obs.risk,r.history,r.sweeps,r.flips,
      r.initial,r.final,m[O::kappa]/v,m[O::before]/v,m[O::after]/v,m[O::predicted]/v);
  a.tcr_report=text;
  if(a.first_tcr_report || step%100==0) {
    std::snprintf(text,sizeof(text),
        " COAST REACTOR THERMO REFRESH step=%9d  max_dT_K= %.9g  max_relative_drho= %.9g\n",
        step,r.delta_t,r.relative_rho);
    a.tcr_report+=text;
  }
  a.first_tcr_report=false;
}

void exit_state(const device::ExitSample& sample,const char* phase) {
  using E=device::ExitSample;
  const auto* q=sample.value;
  std::printf("EXIT_STATE phase=%s faces=%.0f net_kg_s=%.13g reversed=%.0f "
              "inward_kg_s=%.13g inward_m2=%.12g inward_K_kg_s=%.12g outward_owner=%.0f "
              "inward_h_W=%.12g inward_o2_kg_s=%.12g inward_fuel_kg_s=%.12g "
              "outward_owner_inward_kg_s=%.12g h_mean_gap_faces=%.0f h_var_gap_faces=%.0f\n",
              phase,q[E::faces],q[E::net],q[E::inward],q[E::mass],q[E::area],q[E::temperature],
              q[E::outward],q[E::enthalpy],q[E::oxygen],q[E::fuel],q[E::opposing],
              q[E::mean_gap],q[E::variance_gap]);
}

void exit_report(const device::StepLog& data) {
  exit_state(data.exits[0],"transport");
  bool first=true;
  for(const auto& sweep:data.motion.sweep) {
    const auto& x=sweep.outlet;
    if(first)std::printf("RADIATION inlet_kg_s=%.14g vapor_kg_s=0 raw_kg_s=%.14g shift_m_s=%.14g "
                         "forward_scale=%.14g raw_reverse_kg_s=%.14g masked=%d\n",
                         x.feed,x.raw,x.shift,x.scale,x.negative,x.masked);
    first=false;
    std::printf("IMPEDANCE mass_kg_s=%.14g reverse_kg_s=%.14g L1=%.12g area_m2=%.12g "
                "reverse_area_m2=%.12g\n",x.net,x.reverse,x.rebuilt,x.area,x.reverse_area);
    std::printf("EXIT_LAW base_kg_s=%.14g wave_kg_s=%.14g L1_kg_s=%.12g gain_kg_s_Pa=%.14g "
                "face_Ma=%.12g owner_Ma=%.12g faces=%d reversed=%d invalid_owners=%d invalid_faces=%d\n",
                x.base,x.wave,x.error,x.gain,x.mach,x.owner_mach,x.faces,x.reverse_faces,
                x.invalid_owners,x.invalid_faces);
  }
  exit_state(data.exits[1],"commit");
}

void traffic(const device::Resident& run,int step,int slab=0) {
  auto& l=device::ledger(run);
  using U=device::Use;
  auto& setup=l.use[int(U::setup)];
  auto& advance=l.use[int(U::advance)];
  auto& report=l.use[int(U::report)];
  auto& output=l.use[int(U::output)];
  std::printf("CUDA_RESIDENT cumulative step=%d peak_B=%llu initial_H2D_B=%llu "
              "advance_H2D_B=%llu advance_D2H_B=%llu D2D_B=%llu reports_B=%llu "
              "output_B=%llu waits=%u commits=%u discards=%u slab=%d\n",step,
              (unsigned long long)l.peak,(unsigned long long)setup.upload,
              (unsigned long long)advance.upload,(unsigned long long)advance.download,
              (unsigned long long)advance.local,(unsigned long long)report.download,
              (unsigned long long)output.download,report.waits,l.commits,l.discards,slab);
}
}  // namespace

bool GasBlock::bind(CoastBlock& a,const CaseConfig& c,const ReactingModel& m) try {
  if(!a.use_ij || a.reuse_amg || a.archive_absolute==a.scheme_d ||
     a.mean_outlet==a.radiation_outlet || !a.acoustic ||
     random_seed_length()!=8 || *a.i("istep")!=c.step || c.sweeps<1)
    return unsupported("pressure, history or random stream");
  const device::Shape mesh{a.nx,a.ny,a.nz};
  const device::Layout layout{a.pdf.state_width(),a.pdf.flow,a.pdf.species,a.pdf.fields,a.scheme_d};
  std::vector<unsigned long long> image;
  if(!device::pack_image(a,layout,image))return unsupported("native history");
  device::Info info{};
  run.reset(device::create(mesh,a.i("imbflag"),a.f("ajc"),layout,c.step,image.data(),
                           image.size()*sizeof(image[0]),info));
  if(!run)return unsupported("device or block");
  device::Arena arena{*run};
  if(!device::bind_transport(arena,a,c,m,gas))return unsupported("transport");
  if(!device::bind_material(arena,a,c,m,gas))return unsupported("reactor");
  if(!device::bind_motion(arena,a,c,m,gas))return unsupported("projection");
  gas.generator=device::Generator::gfortran_xoshiro;
  const int count=mesh.inside();
  if(!a.rank && a.radiation_outlet)gas.exit_samples=arena.make<device::ExitSample>(2);
  gas.monitor=arena.make<device::Observation>(device::monitor_blocks(count,gas.patch.count));
  gas.reactors.sample=arena.make<device::material::MixSample>(count);
  gas.flow.storage.budget=arena.make<device::material::Budget>(count);
  if(!a.rank && !device::enable_timing(*run,c.sweeps))return unsupported("stream timing");
  std::printf("CUDA_RESIDENT device=%s compute=%d.%d runtime=%d driver=%d cells=%d fluid=%d "
              "gas=jl4 mixing=%s integrator=bdf22 pressure=gmres50_diagonal "
              "outlet=%s seed=gfortran_xoshiro fields=4 slab=%d\n",
              info.name,info.major,info.minor,info.runtime,info.driver,count,info.fluid,
              a.scheme_d ? "tcr" : "iem",a.radiation_outlet ? "radiation" : "mean",a.rank);
  return true;
} catch(const std::exception& e) {
  std::fprintf(stderr,"cuda-resident setup: %s\n",e.what());
  return false;
}

bool GasRun::open(CoastBlock& a,const CaseConfig& c,const ReactingModel& m) {
  int ranks=0;
  if(MPI_Comm_size(a.comm,&ranks)!=MPI_SUCCESS || a.blocks_x<1 || a.blocks_z<1 ||
     a.routes || 1LL*a.blocks_x*a.blocks_z!=ranks)return unsupported("regular x/z layout");
  grouped=ranks>1;
  if(grouped)return bind_grid(a,c,m);
  return a.local_transport() && bind(a,c,m);
}

Status GasRun::advance(CoastBlock& a,CaseConfig& c,CoastStepLog& log,
                       LocalPhaseTimer<9U>& timer,bool trace) try {
  if(!log.screen || (!grouped && (!run || device::committed(*run)!=c.step || a.dt!=gas.input.dt)))
    return {StatusCode::invalid_plan,10513U};
  timer.phase(2U);
  const double start=MPI_Wtime();
  log.dt_before=a.dt;
  if(!(grouped ? advance_grid(a,c.step) : device::advance_gas(*run,gas,data))) {
    std::fprintf(stderr,"cuda-resident: step=%d phase=%d batches=%d chemistry=%d "
                 "cell=%d pressure=%d thermal=%d monitor=%d\n",c.step+1,int(data.phase),
                 data.batches,data.chemistry.error,data.chemistry.cell,data.motion.fault,
                 data.motion.thermal,data.totals.bad);
    return {StatusCode::invalid_plan,10518U};
  }
  a.dt=data.control.dt;
  ++c.step;
  c.time+=a.dt;
  *a.i("istep")=c.step;
  *a.f("dtim")=a.dt;
  const double seconds=MPI_Wtime()-start;
  timer.phase(3U);
  std::copy_n(data.control.cour,3,a.f("cou"));
  std::copy_n(data.control.diff,3,a.f("diffnum"));
  std::copy_n(data.control.scale,46,a.f("rnorm"));
  log.rows.clear();
  unsigned pdf=0,flow=0;
  for(const auto& b:data.pdf)for(const auto& r:b.lane) {
    log.rows.push_back(row(r));
    pdf+=r.iterations;
  }
  log.flow.assign(data.motion.sweep.size(),FlowSweep{});
  for(std::size_t i=0;i<log.flow.size();++i) {
    const auto& line=data.motion.sweep[i];
    auto& out=log.flow[i];
    out.velocity_tvd=true;
    for(int j=0;j<4;++j) {
      const auto& source=line.transport[j==3?4:j];
      out.equation[j]=row(source);
      flow+=source.iterations;
    }
    for(int j=0;j<line.solves;++j) {
      auto& p=out.equation[4];
      const auto& source=line.solve[j];
      p.iterations+=source.iterations;
      p.initial=source.initial;
      p.error=source.error;
      p.valid=source.valid;
      flow+=source.iterations;
    }
    if(trace && !a.rank) {
      const auto& b=line.balance[line.checks-1];
      std::printf("CUDA_BALANCE step=%d outer=%zu corrections=%d rhs_kg_s=%.12g "
                  "L1_kg_s=%.12g Hdot_kg_s=%.12g exit_kg_s=%.12g\n",
                  c.step,i+1,line.solves,b.residual,b.absolute,b.storage,b.outflow);
    }
  }
  log.screen->capture_device(grouped ? local : data.totals,data.times,seconds);
  if(a.rank)return {};
  if(trace && a.radiation_outlet)exit_report(data);
  if(a.scheme_d)mixing_report(a,c.step-1,data);
  if(a.scheme_d)std::fputs(a.tcr_report.c_str(),stdout);
  if(trace)std::printf("CUDA_STORAGE step=%d work_J=%.12g energy_error_peak_J_kg=%.12g "
                       "residual_kg_s=%.12g L1_kg_s=%.12g\n",c.step,data.totals.work,
                       data.totals.energy_error,data.totals.sums[device::Observation::signed_rate],
                       data.totals.sums[device::Observation::absolute_rate]);
  using S=device::Stage;
  const auto& r=data.chemistry;
  const auto& t=data.times;
  std::printf("COAST step=%d t=%.10g dt=%.10g pdf=%zu/%u defect=%.9g "
              "active=%d bdf=%llu rhs=%llu jac=%llu limited=%d flow=%zu/%u "
              "prepare_s=%.6f reacting_s=%.6f flow_s=%.6f total_s=%.6f\n",
              c.step,c.time,a.dt,log.rows.size(),pdf,data.totals.defect,
              r.active,r.steps,r.evaluations,r.jacobians,r.limited,5*log.flow.size(),flow,
              t[S::boundary],t[S::transport]+t[S::mix]+t[S::react]+t[S::thermal],
              t[S::momentum]+t.projection(),seconds);
  if(trace) {
    traffic(*run,c.step);
    for(auto& p:peers)traffic(*p.run,c.step,p.mesh->rank);
  }
  return {};
} catch(const std::exception& e) {
  std::fprintf(stderr,"cuda-resident step: %s\n",e.what());
  return {StatusCode::invalid_plan,10518U};
}

bool GasRun::output(CoastBlock& a,bool visit) try {
  if(a.has("sample_cells") && !output_samples(a))return false;
  if(grouped) {
    if(!output_grid(a,visit))return false;
    if(a.rank)return true;
  } else if(!run || !device::publish_image(a,*run,gas,visit))return false;
  traffic(*run,device::committed(*run));
  for(auto& p:peers)traffic(*p.run,device::committed(*p.run),p.mesh->rank);
  return true;
} catch(const std::exception& e) {
  std::fprintf(stderr,"cuda-resident output: %s\n",e.what());
  return false;
}

}  // namespace hundun::detail
#endif
