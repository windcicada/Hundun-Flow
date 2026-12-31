// SPDX-License-Identifier: Apache-2.0
#include "flow_block_pressure_detail.hpp"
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
  if(!a.input.blocks->hybrid) return integrate(a,from,dt);
  std::fill(reduced.begin(),reduced.end(),0);
  failed=false;
  const auto cfl=a.step.peak_cfl;
  auto status=integrate(a,from,dt);
  if(status || status.code!=StatusCode::rejected_step) return status;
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
  if(a.trace && !a.rank) std::fprintf(stdout,"GAS pressure_replay=hlle\n");
  status=restore_blocks(a,from);
  if(!status) return status;
  if(!reconstruct_blocks(a)) return reject;
  a.step.peak_cfl=cfl;
  a.step.linear={};
  s.projected={};
  return integrate(a,from,dt);
}

Status BlockProjection::integrate(GasRun& a,const GasConserved* from,double dt) {
  auto& s=*a.blocks;
  auto& step=a.step;
  const std::size_t w=step.boundary_change.size();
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
  for(unsigned level=0;level<3;++level) {
    const double h=dt*ark::diagonal(level);
    const double weight=ark::weight(level);
    if(level) {
      if(level==1) std::copy(s.rates.begin(),s.rates.end(),first.begin());
      for(std::size_t i=0;i<s.wet.size();++i)
        base_state(level,dt,from[i],first.data()+i*w,s.rates.data()+i*w,known.cells[i]);
    }
    // Stage zero and the initial guess of stage one use the same gas.
    // All later sweeps reconstruct the latest *physical* candidate.
    const auto updates=step.pressure_updates,iterations=step.pressure_iterations;
    const bool seed=level && a.input.pressure_window().staged_waves() &&
                    step.peak_cfl>a.input.control.cfl;
    bool init=true,corrected=false,rebuild=false;
    unsigned rebuilds{};
    PressureRefresh refresh;
    const bool nested=a.input.blocks->nested;
    auto evaluate=[&]() -> PressureTrial {
      const bool inner=nested && level && refresh.predict(step,step.pressure_updates-updates);
      const double started=a.trace?MPI_Wtime():0.;
      if(rebuild) {
        // s.stage may be incomplete. The donor traces and corrected
        // velocity still refer to the last valid nonlinear iterate.
        // Refresh transport only; do not apply the pressure lift twice.
        if(inner || !s.slopes.prepare(a.comm,s,*a.input.grid.transport)) return reject;
        rebuild=false;
      } else if(!fresh) {
        // Only a globally admissible trial can reach this branch. The
        // previous default recovery is still intact on local wet cells.
        const auto restored=restore_iterate(a);
        if(!restored) return restored;
        if(!reconstruct_blocks(a,!inner)) return reject;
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
      if(!assemble(a,h,corrected,inner)) return reject;
      const double evaluated=a.trace?MPI_Wtime():0.;
      if(a.trace) {
        s.cost.prepare+=assembled-started;
        (inner?s.cost.inner:s.cost.full)+=evaluated-assembled;
      }
      corrected=false;
      fresh=level==0;
      const auto status=trial(a,known.cells.data(),h,dt,level,inner?&rebuild:nullptr);
      if(a.trace) s.cost.trial+=MPI_Wtime()-evaluated;
      if(rebuild) {
        ++rebuilds;
        refresh.available=0;
      }
      return {status,!inner,rebuild};
    };
    const auto result=level?pressure_sweeps(step,reject,evaluate,[&]{
      corrected=a.input.pressure_window().staged_waves();
      const auto begin=a.trace?MPI_Wtime():0.;
      const auto result=correct(a);
      if(a.trace) s.cost.linear+=MPI_Wtime()-begin;
      return result;
    }):evaluate().status;
    if(a.trace && !a.rank && nested)
      std::fprintf(stdout,"GAS pressure_coupling stage=%u full=%u inner=%u accepted=%d rebuilds=%u\n",
                   level,level?step.pressure_updates-updates-refresh.inner:1,refresh.inner,int(bool(result)),rebuilds);
    if(a.trace && !a.rank)
      std::fprintf(stdout,"GAS pressure_stage gkc=%u accepted=%d at_s=%.17g h_s=%.17g "
                   "predicted=%d updates=%u iterations=%u eos=%.17g velocity=%.17g state=%.17g continuity_kg_s=%.17g\n",
                   level,int(bool(result)),a.input.control.time_s+dt*ark::abscissa(level),h,
                   int(seed),step.pressure_updates-updates,step.pressure_iterations-iterations,
                   step.pressure_error,step.predictor_error,step.conserved_error,step.continuity_kg_s);
    if(!result) return result;
    // Keep gross in/out and material transfer separate on a sign change.
    faces[0]+=wave_faces;
    faces[1]+=blended_faces;
    faces[2]+=low_faces;
    faces[3]+=shared_waves;
    wall_tails+=tails;
    for(std::size_t i=0;i<exits.size();++i) s.exits[i]+=exits[i];
    if(s.pdf) s.pdf->integrate(weight);
    accepted.integrate(step.port_exchange,weight);
    for(std::size_t i=0;i<ports.size();++i) ports[i].integrate(step.ports[i],weight);
    if(auto* tr=a.input.grid.transport) tr->integrate(dt*weight,total);
    accumulate(total,step.diffusion);
    for(std::size_t k=0;k<counts.size();++k) counts[k]+=s.work.convection.counts[k];
    eos=std::max(eos,step.pressure_error);
    change=std::max(change,step.predictor_error);
    conserved=std::max(conserved,step.conserved_error);
    continuity=std::max(continuity,step.continuity_kg_s);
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

}  // namespace hundun::detail
