// SPDX-License-Identifier: Apache-2.0
#include "flow_block_pressure_detail.hpp"
#include "flow_block_guard_detail.hpp"
#include "flow_block_interval_detail.hpp"
#include "flow_block_ark_detail.hpp"
#include "flow_block_budget_detail.hpp"
#include "pdf_blocks_detail.hpp"
#include "discrete_acoustic_detail.hpp"
#include "io_output_detail.hpp"

#include <algorithm>
#include <cstdio>

namespace hundun::detail {
namespace {
constexpr Status reject{StatusCode::rejected_step,886U};

// GKC implicit tableau applied to the whole spatial operator. The last
// row is b, so the last conservative trial *is* the weighted state here.
// This identity does not hold if a slow explicit flux is split off.
void base_state(unsigned level,double dt,const GasConserved& u,const double* first,
                const double* second,GasConserved& out) noexcept {
  const auto base=[&](double x,std::size_t k) {
    return ark::known(level,x,dt,first[k],0.,second[k],0.);
  };
  out.density=base(u.density,0);
  const auto m=u.momentum_density;
  out.momentum_density={base(m.x,1),base(m.y,2),base(m.z,3)};
  out.energy_density=base(u.energy_density,4);
  for(std::size_t k=0;k<u.species_density.size;++k)
    out.species_density.data[k]=base(u.species_density.data[k],5+k);
}

void accumulate(GasDiffusionReport& total,const GasDiffusionReport& part) noexcept {
  if(part.wave_rate+part.diffusion_rate>total.wave_rate+total.diffusion_rate) {
    total.wave_rate=part.wave_rate;
    total.diffusion_rate=part.diffusion_rate;
    total.stage=part.stage;
    total.cell=part.cell;
  }
}
}  // namespace

Status BlockProjection::stages(GasRun& a,const GasConserved* from,double dt) {
  const bool split=a.input.pressure_window().imex;
  if(!a.input.blocks->hybrid && !split) return integrate(a,from,dt);
  replaying=false;
  const auto initial=a.blocks->projected;
  std::fill(reduced.begin(),reduced.end(),0);
  failed=false;
  const auto cfl=a.step.peak_cfl;
  auto status=integrate(a,from,dt);
  // A failed segment must return to the original global step base.
  if(interval || status || status.code!=StatusCode::rejected_step) return status;
  int retry=failed;
  if(MPI_Allreduce(MPI_IN_PLACE,&retry,1,MPI_INT,MPI_MAX,a.comm)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,886U};
  if(!retry) return status;
  // One synchronized replay, lowering every face incident on a bad
  // candidate. Rebuild even the first RK rate with the same mask.
  // Source integration and the step-level retry remain with the caller.
  auto& s=*a.blocks;
  metric::halos(a.comm,s.mesh.grid,s.mesh.join,1,work,
    [&](int i,double* x){x[0]=reduced[i];},
    [&](int i,const double* x){reduced[i]=x[0]!=0.;});
  replaying=true;
  if(passive) passive->reset();
  if(a.trace && !a.rank) std::fprintf(stdout,"GAS pressure_replay=%s\n",split?"cell":"hlle");
  status=restore_blocks(a,from);
  if(!status) return status;
  if(!reconstruct_blocks(a)) return reject;
  a.step.peak_cfl=cfl;
  a.step.linear={};
  s.projected=split?initial:BlockRates{};
  return integrate(a,from,dt);
}

Status BlockProjection::integrate(GasRun& a,const GasConserved* from,double dt) {
  auto& s=*a.blocks;
  auto& step=a.step;
  const std::size_t w=step.boundary_change.size();
  const bool split=a.input.pressure_window().imex;
  // All ranks use the same zone list, even those with no open faces.
  // Only fixed pressure and zero normal derivative samples can precede
  // the exchange of the new gas traces.
  const auto& zones=a.input.blocks->zones;
  const bool fixed_samples=split && std::all_of(zones.begin(),zones.end(),[](const auto& z) {
    return z.port.kind==GasPortKind::mass_flux_inlet ||
           (z.port.kind==GasPortKind::pressure_outlet && z.response==OutletResponse::native);
  });
  // Choose collectively from the case, never from local face or cell counts.
  const auto& c=a.input;
  const bool centre_refresh=fixed_samples && c.blocks->nested && c.blocks->linear &&
      !c.blocks->hybrid && !replaying && !c.block_pdf.fields && !c.drops && !c.grid.source &&
      !c.thermal_moment && !c.reaction.pasr() && c.grid.transport && !c.grid.transport->les();
  if(a.trace && !a.rank)
    std::fprintf(stdout,"GAS pressure_begin t_s=%.17g dt_s=%.17g attempt=%u replay=%d%s\n",
                 a.input.control.time_s,dt,unsigned(step.halvings),int(replaying),
                 interval?" table=segmented":"");
  GasDiffusionReport total{};
  decltype(s.work.convection.counts) counts{};
  double eos{},change{},conserved{},continuity{};
  std::uint64_t faces[4]{};
  std::uint64_t wall_tails{};
  s.exits={};
  accepted.clear();
  if(s.pdf) s.pdf->clear_flux();
  std::fill(ports.begin(),ports.end(),PortFlow{});
  bool fresh=true;
  bool overdraft=false;
  for(unsigned level=0;level<(interval?4u:3u);++level) {
    const double h=interval?(level?dt/6.:0.):dt*ark::diagonal(level);
    const double weight=interval?(level?1./3.:0.):ark::weight(level);
    const double node=interval?(level?(2.*level-1.)/6.:0.):ark::abscissa(level);
    const auto* old_base=interval && level>1?endpoint.cells.data():from;
    level_id=level;
    if(interval && level) {
      // Rebuild B from the real preceding endpoint. At the last stage
      // both retained slow rates are still needed before reusing slot 1.
      Status finite;
      for(std::size_t i=0;i<s.wet.size();++i) {
        if(!block_ark::segment::known(level,h,old_base[i],slow[(level-1)%2].data()+w*i,
             level==3?slow[1].data()+w*i:nullptr,known.cells[i])) finite=reject;
      }
      finite=output_collective_status(a.comm,finite);
      if(!finite) return finite;
    } else if(split && level) {
      auto& stored=level==1?first:second;
      std::copy(s.rates.begin(),s.rates.end(),stored.begin());
      Status finite;
      for(std::size_t i=0;i<s.wet.size();++i) {
        const auto j=w*i;
        if(!block_ark::known(level,dt,from[i],first.data()+j,slow[0].data()+j,
                             second.data()+j,slow[1].data()+j,known.cells[i])) finite=reject;
      }
      finite=output_collective_status(a.comm,finite);
      if(!finite) return finite;
    } else if(level) {
      if(level==1) std::copy(s.rates.begin(),s.rates.end(),first.begin());
      for(std::size_t i=0;i<s.wet.size();++i)
        base_state(level,dt,from[i],first.data()+i*w,s.rates.data()+i*w,known.cells[i]);
    }
    // Stage zero and the initial guess of stage one use the same gas.
    // Only an actual correction may predict the next iterate. Stage
    // transitions always reconstruct the previous physical candidate.
    const auto updates=step.pressure_updates,iterations=step.pressure_iterations;
    const bool seed=level && a.input.pressure_window().staged_waves() &&
                    step.peak_cfl>a.input.control.cfl;
    bool init=true,corrected=false,rebuild=false;
    bool convection_pending=false;
    bool have_full=false;
    unsigned rebuilds{},implicit_passes{};
    PressureRefresh refresh;
    BlockForcing forcing;
    const auto& controls=c.blocks->tolerances;
    const double tolerance=split?controls.nonlinear:pressure_sweep_tolerance;
    const bool configured=split && !controls.defaults();
    bool certify=false;
    double previous[3]{};
    bool tried_full=false;
    const bool nested=a.input.blocks->nested;
    // The bounded characteristic predictor cannot use the pressure lift.
    // Refresh species-dependent diffusion once on its corrected donors.
    // The common-Schmidt path retains its usual lagged inner iteration.
    const bool refresh_transport=seed && configured && !controls.inexact &&
        c.blocks->receiver && c.blocks->linear && !c.blocks->hybrid && nested &&
        !replaying && !step.halvings && c.grid.transport && c.grid.transport->mixture_diffusion() &&
        std::any_of(zones.begin(),zones.end(),[](const auto& z) {
          return z.port.kind==GasPortKind::characteristic;
        });
    bool receiver_corrected=false;
    auto evaluate=[&]() -> PressureTrial {
      const auto pass=step.pressure_updates-updates;
      // Preserve the historical sweep sequence for the default settings.
      // A configured EOS tolerance can be above the diffusion refresh gate.
      // Consume the pending full check before choosing either predictor.
      // A preceding explicit excess would have overdrawn a partial density.
      // On a predicted stage refresh diffusion at the first corrected donors
      // instead of trying their second lagged flux. Keep the thermal and
      // velocity lifts: no discarded trial has already applied them here.
      const bool early=configured && centre_refresh && seed && overdraft && corrected &&
          !have_full && !rebuild && !certify && s.projected.guard==0. &&
          step.pressure_error>pressure_refresh_threshold;
      // With the receiver row, refresh the true diffusion and advection
      // on the first corrected donors of each predicted stage. Replaying
      // a reduced stencil still uses its original correction sequence.
      const bool receiver=c.blocks->receiver && seed && pass==2 && corrected &&
          !replaying && !have_full && !rebuild && !certify;
      if(early || receiver) forcing={};
      if(certify || early || receiver) refresh.available=0;
      const bool inner=nested && level && refresh.predict(step,pass);
      const bool rebuilding=rebuild;
      // Between full checks, refresh diffusion at the lifted cell donors.
      // No high-order trace is consumed in this implicit prediction. Keep
      // the first full residual, every rebuild and the final two passes.
      bool implicit_pass=centre_refresh && level && have_full && !inner && !rebuilding && !certify &&
          corrected && s.projected.guard==0. && pass+1<pressure_sweep_limit &&
          step.pressure_error>pressure_refresh_threshold;
      // Change only a scheduled centre refresh. Two consecutive applied
      // corrections can justify paying for the full flux here instead.
      // This estimate never certifies a state or skips a residual.
      if(configured && centre_refresh && level && !tried_full) {
        const bool applied=corrected && !rebuilding && !early && s.projected.guard==0.;
        const double now[]{step.pressure_error,step.predictor_error,step.conserved_error};
        bool request=implicit_pass;
        for(int k=0;k<3;++k) {
          const double x=now[k],y=previous[k];
          request=request && x>=0. && x<y && x*(x/y)<tolerance;
          previous[k]=applied?x:0.;
        }
        if(request) {
          implicit_pass=false;
          tried_full=true;
        }
      }
      const bool complete=!inner && !implicit_pass;
      if(implicit_pass) ++implicit_passes;
      // The previous receiver pass was complete and needed a correction.
      // Still an inner pass: no excess, never certify, keep the rebuild path.
      const bool update_diffusion=pass==3 && receiver_corrected && inner && have_full && corrected &&
          !certify && !rebuilding && !rebuilds &&
          s.projected.guard==imex::unclassified;
      if(update_diffusion) {
        refresh.available=0;
        if(a.trace && !a.rank)
          std::fprintf(stdout,"GAS predictor_diffusion stage=%u pass=3\n",level);
      }
      bool lift_donors=false;
      const double started=a.trace?MPI_Wtime():0.;
      if(rebuild) {
        // s.stage may be incomplete. The donor traces and corrected
        // velocity still refer to the last valid nonlinear iterate.
        // Ghost fractions still live in work.trace. Reconstruct from
        // those same donors without repeating the pressure lift.
        if(inner) return reject;
        if(convection_pending) prepare_block_convection(a);
        if(!s.slopes.prepare(a.comm,s,*a.input.grid.transport)) return reject;
        convection_pending=false;
        rebuild=false;
      } else if(!fresh) {
        // Only a globally admissible trial can reach this branch. The
        // previous default recovery is still intact on local wet cells.
        const bool thermal=split && corrected && s.projected.guard==0.;
        const auto restored=restore_iterate(a,thermal);
        if(!restored) return restored;
        // Only the implicit IMEX iterate uses centre donors exclusively.
        // A full pass also evaluates the high-order advective correction.
        convection_pending=split && inner;
        lift_donors=thermal && fixed_samples;
        if(!lift_donors) {
          if(convection_pending) {
            exchange_block_states(a);
            if(update_diffusion && !s.slopes.prepare(a.comm,s,*c.grid.transport)) return reject;
          } else if(!reconstruct_blocks(a,!inner)) return reject;
        }
      }
      if(init) {
        for(int j:s.wet) {
          p[j]=s.face[j].pressure_pa;
          velocity[j]={s.face[j].velocity,s.face[j].velocity};
        }
        if(seed) {
          const auto status=predict(a,h);
          if(!status) return status;
        }
        init=false;
      }
      const double assembled=a.trace?MPI_Wtime():0.;
      auto* excess=split && complete?slow[level%2].data():nullptr;
      double delayed{};
      if(!assemble(a,h,corrected,inner && !update_diffusion,excess,lift_donors?&delayed:nullptr)) return reject;
      const double evaluated=a.trace?MPI_Wtime():0.;
      if(a.trace) {
        s.cost.prepare+=assembled-started+delayed;
        (inner?s.cost.inner:s.cost.full)+=evaluated-assembled-delayed;
      }
      corrected=false;
      fresh=level==0;
      const auto status=trial(a,known.cells.data(),h,dt,level,inner?&rebuild:nullptr,excess);
      if(a.trace && !a.rank)
        defect.report(a.size,step,level,pass,inner,implicit_pass,rebuilding,
                      bool(status),rebuild,s.projected.guard,tolerance);
      if(a.trace) s.cost.trial+=MPI_Wtime()-evaluated;
      if(pass==2)
        receiver_corrected=refresh_transport && receiver && complete && status && !rebuild && !rebuilding &&
              !rebuilds && step.pressure_error>tolerance;
      if(rebuild) {
        ++rebuilds;
        refresh.available=0;
      }
      certify=configured && level && status && !rebuild && step.pressure_error<=tolerance;
      // A discarded trial or a protected flux cannot supply a comparable
      // smooth residual. All conditions here have already been reduced.
      if(rebuild || s.projected.guard!=0.) forcing={};
      forcing.full=complete;
      if(complete) have_full=true;
      if(implicit_pass && (step.pressure_error<=pressure_refresh_threshold || s.projected.guard!=0.))
        refresh.available=0; // the next pass must certify with fresh traces
      return {status,complete,rebuild};
    };
    const auto result=level?pressure_sweeps(step,reject,evaluate,[&]{
      corrected=a.input.pressure_window().staged_waves();
      const auto begin=a.trace?MPI_Wtime():0.;
      const auto result=correct(a,false,split?&forcing:nullptr);
      if(a.trace) s.cost.linear+=MPI_Wtime()-begin;
      return result;
    },0,tolerance):evaluate().status;
    if(a.trace && !a.rank && nested)
      std::fprintf(stdout,"GAS pressure_coupling stage=%u full=%u inner=%u accepted=%d rebuilds=%u implicit=%u\n",
                   level,level?step.pressure_updates-updates-refresh.inner-implicit_passes:1,
                   refresh.inner,int(bool(result)),rebuilds,implicit_passes);
    if(a.trace && !a.rank)
      std::fprintf(stdout,"GAS pressure_stage gkc=%u accepted=%d at_s=%.17g h_s=%.17g "
                   "predicted=%d updates=%u iterations=%u eos=%.17g velocity=%.17g state=%.17g continuity_kg_s=%.17g\n",
                   level,int(bool(result)),a.input.control.time_s+dt*node,h,
                   int(seed),step.pressure_updates-updates,step.pressure_iterations-iterations,
                   step.pressure_error,step.predictor_error,step.conserved_error,step.continuity_kg_s);
    if(!result) return result;
    if(a.trace && split && level && columns)
      std::fprintf(stdout,"GAS inlet_linearization stage=%u rank=%d pairs=%zu\n",
                   level,a.rank,columns);
    if(interval || (split && level==1)) {
      const double start=a.trace?MPI_Wtime():0.;
      const auto status=interval?block_ark::bound_excess(*this,a,old_base,dt,overdraft,level):
                                 block_ark::bound_excess(*this,a,from,dt,overdraft);
      if(a.trace) s.cost.full+=MPI_Wtime()-start;
      if(!status) return status;
      if(interval && !interval->close(level?static_cast<IntervalGuard::Point>(2*level):
                                           IntervalGuard::u0)) return reject;
    }
    // Keep gross in/out and material transfer separate on a sign change.
    faces[0]+=wave_faces;
    faces[1]+=blended_faces;
    faces[2]+=low_faces;
    faces[3]+=shared_waves;
    wall_tails+=tails;
    for(std::size_t i=0;i<exits.size();++i) s.exits[i]+=exits[i];
    if(weight>0.) {
      if(s.pdf) s.pdf->integrate(weight);
      accepted.integrate(step.port_exchange,weight);
      for(std::size_t i=0;i<ports.size();++i) ports[i].integrate(step.ports[i],weight);
      if(auto* tr=a.input.grid.transport) tr->integrate(dt*weight,total);
    }
    accumulate(total,step.diffusion);
    for(std::size_t k=0;k<counts.size();++k) counts[k]+=s.work.convection.counts[k];
    eos=std::max(eos,step.pressure_error);
    change=std::max(change,step.predictor_error);
    conserved=std::max(conserved,step.conserved_error);
    continuity=std::max(continuity,step.continuity_kg_s);
    if(interval && level) {
      const auto status=combine(a,old_base,dt);
      if(!status) return status;
      if(level<3) {
        const auto recovered=restore_blocks(a,endpoint.cells.data());
        if(!recovered) return recovered;
        const auto checked=check_segment(a,dt,level);
        if(!checked) return checked;
        // imex_faces rebuilds the complete convective and LES traces.
        auto* tr=c.grid.transport;
        if(tr && !tr->les() && !s.slopes.prepare(a.comm,s,*tr)) return reject;
        fresh=true;
      }
    }
  }
  if(a.input.blocks->hybrid) {
    step.wall_tails=wall_tails;
    step.downgraded_faces+=faces[2];
    if(a.trace) {
      if(MPI_Allreduce(MPI_IN_PLACE,faces,4,MPI_UINT64_T,MPI_SUM,a.comm)!=MPI_SUCCESS)
        return {StatusCode::mpi_failure,886U};
      if(!a.rank) std::fprintf(stdout,
        "GAS pressure_hybrid wave=%llu blended=%llu hlle=%llu shared_wave=%llu\n",
        static_cast<unsigned long long>(faces[0]),static_cast<unsigned long long>(faces[1]),
        static_cast<unsigned long long>(faces[2]),static_cast<unsigned long long>(faces[3]));
    }
  }
  if(split && !interval) {
    const auto status=combine(a,from,dt);
    if(!status) return status;
  }
  step.ports.swap(ports);
  std::swap(step.port_exchange,accepted);
  step.diffusion=total;
  s.work.convection.counts=counts;
  step.pressure_error=eos;
  step.predictor_error=change;
  step.conserved_error=conserved;
  step.continuity_kg_s=continuity;
  return {};
}

// Unlike the complete DIRK method, an additive step is not stiffly
// accurate. Reassemble from the unchanged post-chemistry base, and
// screen the very same weighted state that the physical ledgers imply.
Status BlockProjection::combine(GasRun& a,const GasConserved* from,double dt) {
  auto& s=*a.blocks;
  const auto w=a.step.boundary_change.size();
  double peak[2]{};
  GasRecovery recovered;
  recovered.primitive.fractions={y.data(),y.size()};
  for(std::size_t i=0;i<s.wet.size();++i) {
    const int j=s.wet[i];
    const auto& q=s.face[j];
    auto& out=known.cells[i];
    const bool formed=interval?
        block_ark::segment::end(dt/6.,from[i],s.rates.data()+w*i,out):
        block_ark::accept(dt,from[i],first.data()+w*i,second.data()+w*i,s.rates.data()+w*i,out);
    if(!formed || !a.input.gas.recover(out,recovered,q.temperature_k)) {
      ++a.step.failed_cells;
      reduced[j]=1;
      failed=true;
      peak[0]=1.;
      continue;
    }
    if(a.trace)
      peak[1]=std::max(peak[1],block_ark::difference(s.stage.cells[i],out,q.sound_speed,q.pressure_pa));
  }
  if(MPI_Allreduce(MPI_IN_PLACE,peak,2,MPI_DOUBLE,MPI_MAX,a.comm)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,886U};
  const bool advance=interval && level_id<3;
  if(a.trace && !a.rank) {
    if(advance)
      std::fprintf(stdout,"GAS imex_endpoint level=%u admissible=%d stage_difference=%.17g\n",
                   level_id,!peak[0],peak[1]);
    else std::fprintf(stdout,"GAS imex_weighted admissible=%d stage_difference=%.17g\n",
                      !peak[0],peak[1]);
  }
  if(peak[0] || !std::isfinite(peak[1])) return reject;
  std::swap(known,advance?endpoint:s.stage);
  return {};
}

}  // namespace hundun::detail
