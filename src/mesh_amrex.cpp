// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_detail.hpp"
#include "io_output_detail.hpp"

#include <AMReX.H>
#include <AMReX_ParallelDescriptor.H>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>

namespace hundun::detail {
namespace {
ax::Geometry geometry(const GasCase& c) {
  const auto n=c.mesh.exact_cells;
  const auto lo=c.mesh.lower, hi=c.mesh.upper;
  ax::Array<int,3> periodic{};
  for(unsigned d=0;d<3;++d) periodic[d]=c.grid.boundary[d]==GasBoundary::periodic;
  return {ax::Box({0,0,0},{n.x-1,n.y-1,n.z-1}),
          ax::RealBox(lo.x,lo.y,lo.z,hi.x,hi.y,hi.z),0,periodic};
}
ax::AmrInfo options(const GasCase& c) {
  ax::AmrInfo info;
  info.max_level=(c.amr.refine || c.amr.interval)?1:0;
  const auto n=c.mesh.exact_cells;
  info.ref_ratio={ax::IntVect(n.x>1?2:1,n.y>1?2:1,n.z>1?2:1)};
  info.max_grid_size={ax::IntVect(c.amr.block)};
  info.blocking_factor={ax::IntVect(1)};
  info.refine_grid_layout=false;
  return info;
}
}  // namespace

void GasLevel::define(const ax::BoxArray& ba,const ax::DistributionMapping& dm,
                      const ax::Geometry& g,int width,int halo) {
  state.define(ba,dm,width,halo);
  for(auto& target:work) target.define(ba,dm,width,halo);
  bad.define(ba,dm,1,1);
  for(int d=0;d<3;++d) {
    flux[d].define(ax::convert(ba,ax::IntVect::TheDimensionVector(d)),dm,width,0);
    owner[d]=flux[d].OwnerMask(g.periodicity());
  }
}
GasHierarchy::GasHierarchy(GasRun& r)
    : ax::AmrCore(geometry(r.input),options(r.input)),run(r),input(r.input),
      width(int(gas_width(input.gas.thermo().independent_species_count()))),
      halo(int(gas_halo(input.control.scheme))),scratch(3*(width-5)) {}

Status GasHierarchy::start() {
  ax::BoxArray ba(Geom(0).Domain());
  ba.maxSize(input.amr.block);
  ax::DistributionMapping dm(ba);
  SetFinestLevel(0);
  SetBoxArray(0,ba);
  SetDistributionMap(0,dm);
  MakeNewLevelFromScratch(0,0.,ba,dm);
  if(input.amr.refine) {
    const auto lo=input.amr.lower,hi=input.amr.upper;
    ax::BoxArray fine(ax::Box({lo.x,lo.y,lo.z},{hi.x-1,hi.y-1,hi.z-1}));
    fine.maxSize(ax::IntVect(input.amr.block)/refRatio(0));
    fine.refine(refRatio(0));
    ax::DistributionMapping distribution(fine);
    SetFinestLevel(1);
    SetBoxArray(1,fine);
    SetDistributionMap(1,distribution);
    MakeNewLevelFromScratch(1,0.,fine,distribution);
    interfaces();
    average(0);
  }
  run.ledger.initial=inventory();
  run.ledger.boundary.resize(width);
  if(input.grid.reaction) run.ledger.production.resize(width-5);
  run.ledger.roundoff.resize(width+1+run.ledger.production.size());
  if(!run.rank && finestLevel())
    std::printf("GAS fine_blocks=%ld fine_cells=%ld synchronized=1\n",
                long(boxArray(1).size()),long(boxArray(1).numPts()));
  if(!run.rank)
    std::printf("GAS mesh=amrex dimensions=3 blocks=%ld ranks=%d fields=%d halo=%d\n",
                long(ba.size()),run.size,width,halo);
  return input.amr.interval?adapt(0,0.):Status{};
}

void GasHierarchy::allocate(GasLevel& level,int lev,const ax::BoxArray& ba,
                            const ax::DistributionMapping& dm) {
  level.define(ba,dm,Geom(lev),width,halo);
  if(input.grid.reaction) level.reacted.define(ba,dm,width,halo);
}

void GasHierarchy::MakeNewLevelFromScratch(int lev,double,const ax::BoxArray& ba,
                                           const ax::DistributionMapping& dm) {
  auto& level=levels[lev];
  allocate(level,lev,ba,dm);
  for(ax::MFIter m(level.state);m.isValid();++m) {
    const auto view=block_view(m.validbox(),m.fabbox(),Geom(lev));
    const auto a=level.state.array(m);
    for(ax::BoxIterator it(m.validbox());it.ok();++it) {
      const auto& i=it();
      const auto& q=input.initial(view.centre(tuple(i)));
      a(i,0)=q.density;
      a(i,1)=q.momentum_density.x;
      a(i,2)=q.momentum_density.y;
      a(i,3)=q.momentum_density.z;
      a(i,4)=q.energy_density;
      for(int k=5;k<width;++k) a(i,k)=q.species_density.data[k-5];
    }
  }
}
void GasHierarchy::ClearLevel(int lev) {
  previous=std::move(levels[lev].state);
  levels[lev]=GasLevel{};
}

void GasHierarchy::reduction(double started) {
  const double elapsed=MPI_Wtime()-started;
  max_reduce_seconds=std::max(max_reduce_seconds,elapsed);
  collective_seconds+=elapsed;
}

double GasHierarchy::rate(int lev,unsigned s) {
  const auto& a=levels[lev].stage(s);
  const auto h=spacing(Geom(lev));
  const auto dims=tuple(Geom(lev).Domain().size());
  const std::size_t ns=width-5;
  double maximum{};
  for(ax::MFIter m(a);m.isValid();++m) {
    const auto data=a.const_array(m);
    for(ax::BoxIterator it(m.validbox());it.ok();++it) {
      GasRecovery q{};
      if(ns) q.primitive.fractions={scratch.data()+ns,ns};
      const auto state=cell(data,it(),{scratch.data(),ns});
      if(!input.gas.recover(state,q)) maximum=std::numeric_limits<double>::infinity();
      else maximum=std::max(maximum,gas_rate(dims,h,q.primitive.velocity,q.sound_speed));
    }
  }
  const auto before=MPI_Wtime();
  ax::ParallelDescriptor::ReduceRealMax(maximum);
  reduction(before);
  return maximum;
}

Status GasHierarchy::advance(double cap,std::uint64_t index) {
  const auto start=MPI_Wtime();
  const auto& control=input.control;
  auto& step=run.step;
  step={};
  step.boundary_change.resize(width);
  const bool reacting=input.grid.reaction;
  if(reacting) step.production.resize(width-5);
  const double first=ceiling(0);
  double dt=std::min(cap,control.cfl/first);
  for(;;) {
    if(!(dt>0.) || !std::isfinite(dt)) return {StatusCode::rejected_step,854U};
    ++attempts;
    std::fill(step.boundary_change.begin(),step.boundary_change.end(),0.);
    step.peak_cfl=dt*first;
    if(correction) correction->setVal(0.);
    bool ok=true;
    step.wall_tails=0;
    if(reacting) {
      step.reaction={};
      std::fill(step.production.begin(),step.production.end(),0.);
      ok=chemistry(.5*dt,true);
      if(!ok) ++step.rejected_first;
    }
    for(unsigned s=0;s<3 && ok;++s) {
      const auto clock=gas_stage(s,control.time_s,dt);
      if(s || reacting) step.peak_cfl=std::max(step.peak_cfl,dt*ceiling(s));
      if(step.peak_cfl>1.) {ok=false;break;}
      for(int lev=0;lev<=finestLevel();++lev) fill(lev,s,clock.time_s);
      for(int lev=0;lev<=finestLevel() && ok;++lev) {
        auto& level=levels[lev];
        level.bad.setVal(0);
        for(unsigned pass=0;;++pass) {
          if(pass) {
            ++replays;
            level.bad.FillBoundary(Geom(lev).periodicity());
          }
          if(!faces(lev,s,pass!=0,clock)) {ok=false;break;}
          bool blocked=false;
          if(update(lev,s,clock,blocked)) break;
          if(!gas_retry(pass,control.scheme,blocked)) {ok=false;break;}
        }
      }
      if(ok) for(int lev=0;lev<=finestLevel();++lev) {
        integrate(lev,clock);
        if(correction) accumulate(lev,clock);
      }
    }
    if(ok && correction) ok=synchronize();
    if(ok && reacting) {
      ok=chemistry(.5*dt,false);
      if(!ok) ++step.rejected_second;
    }
    for(int lev=0;lev<=finestLevel();++lev) levels[lev].after_reaction=false;
    if(ok) {
      for(int lev=0;lev<=finestLevel();++lev)
        std::swap(levels[lev].state,levels[lev].work[0]);
      if(run.trace && correction) {
        ax::ParallelDescriptor::ReduceRealSum(before_sync.data(),width);
        ax::ParallelDescriptor::ReduceRealSum(after_sync.data(),width);
        if(!run.rank) std::printf("AMR transport t=%.17g mass_before=%.12g mass_after=%.12g "
                                 "energy_before=%.12g energy_after=%.12g\n",control.time_s+dt,
                                 before_sync[0],after_sync[0],before_sync[4],after_sync[4]);
      }
      step.dt=dt;
      const double all=boxArray(0).numPts();
      const double fine=finestLevel()?boxArray(1).numPts():0.;
      cell_steps+=all+fine;
      leaf_steps+=all+fine-(finestLevel()?fine*all/Geom(1).Domain().numPts():0.);
      if(input.amr.interval && index%input.amr.interval==0) {
        const auto status=adapt(index,control.time_s+dt);
        if(!status) return status;
      }
      advance_seconds+=MPI_Wtime()-start;
      return {};
    }
    if(step.halvings>=control.max_halvings) return {StatusCode::rejected_step,854U};
    ++step.halvings;
    dt*=.5;
  }
}

Status initialize_amrex(GasRun& run,const ApplicationRunOptions& opts,ApplicationRunReport& report) {
  const auto& c=run.input;
  if(c.control.scheme!=GasScheme::muscl || c.control.acoustic || c.grid.transport ||
     c.grid.surface_budget || c.channel.mapped || !c.areas.empty() || !c.velocity_file.empty() ||
     !c.mesh.axes_file.empty()) {
    if(!run.rank) std::fprintf(stderr,"Unsupported AMReX geometry, model or continuation\n");
    return {StatusCode::invalid_case,886U};
  }
  report.failure_phase=ApplicationFailurePhase::initialize;
  auto status=output_create_directory(run.comm,run.rank,opts.run_directory,&report.io_failure);
  if(!status) return status;
  auto* runtime=ax::Initialize(run.comm);
  run.hierarchy.reset(new GasHierarchy(run),
     [runtime](GasHierarchy* grid){delete grid;ax::Finalize(runtime);});
  if(!opts.restart_directory.empty()) {
    report.failure_phase=ApplicationFailurePhase::restart_load;
    return run.hierarchy->restore(opts.restart_directory,report);
  }
  return run.hierarchy->start();
}
Status advance_amrex(GasRun& run,double dt,std::uint64_t index) {
  return run.hierarchy->advance(dt,index);
}

}  // namespace hundun::detail
