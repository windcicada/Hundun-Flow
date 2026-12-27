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

void GasHierarchy::start() {
  ax::BoxArray ba(Geom(0).Domain());
  ba.maxSize(input.amr.block);
  ax::DistributionMapping dm(ba);
  SetFinestLevel(0);
  SetBoxArray(0,ba);
  SetDistributionMap(0,dm);
  MakeNewLevelFromScratch(0,0.,ba,dm);
  run.ledger.initial=inventory();
  run.ledger.boundary.resize(width);
  run.ledger.roundoff.resize(width+1);
  if(!run.rank)
    std::printf("GAS mesh=amrex dimensions=3 blocks=%ld ranks=%d fields=%d halo=%d\n",
                long(ba.size()),run.size,width,halo);
}

void GasHierarchy::MakeNewLevelFromScratch(int lev,double,const ax::BoxArray& ba,
                                           const ax::DistributionMapping& dm) {
  auto& level=levels[lev];
  level.define(ba,dm,Geom(lev),width,halo);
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
void GasHierarchy::ClearLevel(int lev) { levels[lev]=GasLevel{}; }
void GasHierarchy::MakeNewLevelFromCoarse(int,double,const ax::BoxArray&,
                                          const ax::DistributionMapping&) {
  ax::Abort("Single-level input cannot create a fine level");
}
void GasHierarchy::RemakeLevel(int,double,const ax::BoxArray&,const ax::DistributionMapping&) {
  ax::Abort("Single-level input cannot regrid");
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
  ax::ParallelDescriptor::ReduceRealMax(maximum);
  return maximum;
}

void GasHierarchy::fill(int lev,unsigned s,double) {
  const auto t=MPI_Wtime();
  levels[lev].stage(s).FillBoundary(Geom(lev).periodicity());
  communication+=MPI_Wtime()-t;
}

Status GasHierarchy::advance(double cap) {
  const auto start=MPI_Wtime();
  const auto& control=input.control;
  auto& step=run.step;
  step={};
  step.boundary_change.resize(width);
  const double first=rate(0,0);
  double dt=std::min(cap,control.cfl/first);
  for(;;) {
    if(!(dt>0.) || !std::isfinite(dt)) return {StatusCode::rejected_step,854U};
    ++attempts;
    std::fill(step.boundary_change.begin(),step.boundary_change.end(),0.);
    step.peak_cfl=dt*first;
    bool ok=true;
    for(unsigned s=0;s<3 && ok;++s) {
      const auto clock=gas_stage(s,control.time_s,dt);
      if(s) step.peak_cfl=std::max(step.peak_cfl,dt*rate(0,s));
      if(step.peak_cfl>1.) {ok=false;break;}
      fill(0,s,clock.time_s);
      auto& level=levels[0];
      level.bad.setVal(0);
      for(unsigned pass=0;;++pass) {
        if(pass) {
          ++replays;
          level.bad.FillBoundary(Geom(0).periodicity());
        }
        if(!faces(0,s,pass!=0,clock)) {ok=false;break;}
        bool blocked=false;
        if(update(0,s,clock,blocked)) break;
        if(!gas_retry(pass,control.scheme,blocked)) {ok=false;break;}
      }
      if(ok) integrate(0,clock);
    }
    if(ok) {
      auto& level=levels[0];
      std::swap(level.state,level.work[0]);
      step.dt=dt;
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
     c.grid.reaction || c.grid.surface_budget || !c.areas.empty() || !c.velocity_file.empty() ||
     !c.mesh.axes_file.empty() || !opts.restart_directory.empty()) {
    if(!run.rank) std::fprintf(stderr,"Unsupported AMReX geometry, model or continuation\n");
    return {StatusCode::invalid_case,886U};
  }
  report.failure_phase=ApplicationFailurePhase::initialize;
  auto status=output_create_directory(run.comm,run.rank,opts.run_directory,&report.io_failure);
  if(!status) return status;
  auto* runtime=ax::Initialize(run.comm);
  run.hierarchy.reset(new GasHierarchy(run),
     [runtime](GasHierarchy* grid){delete grid;ax::Finalize(runtime);});
  run.hierarchy->start();
  return {};
}
Status advance_amrex(GasRun& run,double dt) { return run.hierarchy->advance(dt); }

}  // namespace hundun::detail
