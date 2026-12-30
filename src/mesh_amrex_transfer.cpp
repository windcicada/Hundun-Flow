// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_detail.hpp"

#include <AMReX_FillPatchUtil.H>
#include <AMReX_Interpolater.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_PhysBCFunct.H>

#include <algorithm>
#include <cmath>

namespace hundun::detail {

void GasHierarchy::interfaces() {
  // This mask covers valid cells only. A FabArray overload would inherit
  // state ghosts, making the packed device copy start at a ghost corner.
  leaf=ax::makeFineMask(boxArray(0),DistributionMap(0),boxArray(1),refRatio(0),1,0);
  // Stage-matched fluxes already include the entire interface exchange.
  if(stage_fluxes()) {correction.reset();return;}
  correction=std::make_unique<ax::FluxRegister>(boxArray(1),DistributionMap(1),refRatio(0),1,columns);
}

double GasHierarchy::ceiling(unsigned s,double time) {
  double peak{};
#ifndef AMREX_USE_GPU
  if(input.grid.transport) {
    for(int l=0;l<=finestLevel();++l) {
      fill(l,s,time);
      const double r=transport_rate(l,s);
      if(input.amr.profile && !profile.count) {
        profile.level[l].peak=r;
        profile.level[l].wave=limits[l].acoustic;
        profile.level[l].diffusion=limits[l].diffusivity;
      }
      peak=std::max(peak,r);
    }
    return peak;
  }
#else
  (void)time;
#endif
  for(int l=0;l<=finestLevel();++l) {
    const double r=rate(l,s);
    if(input.amr.profile && !profile.count)
      profile.level[l].peak=profile.level[l].wave=r;
    peak=std::max(peak,r);
  }
  return peak;
}

void GasHierarchy::fill(int lev,unsigned s,double t) {
  const auto start=MPI_Wtime();
  auto& data=levels[lev].stage(s);
  if(!lev) data.FillBoundary(Geom(lev).periodicity());
#ifndef AMREX_USE_GPU
  else if(levels[lev].support.isDefined()) prolong(s);
#endif
  else {
    // Both inputs are stages at the same instant. Physical traces are
    // computed only by the gas boundary kernel. No exterior cells are read.
    ax::PhysBCFunctNoOp physical;
    ax::Vector<ax::BCRec> bc(columns);
    for(auto& b:bc) for(int d=0;d<3;++d) {
      const auto type=Geom(lev).isPeriodic(d)?ax::BCType::int_dir:ax::BCType::foextrap;
      b.setLo(d,type);
      b.setHi(d,type);
    }
    ax::FillPatchTwoLevels(data,t,{&levels[0].stage(s)},{t},{&data},{t},0,0,columns,
                           Geom(0),Geom(1),physical,0,physical,0,refRatio(0),
                           &ax::pc_interp,bc,0);
  }
  communication+=MPI_Wtime()-start;
}

bool GasHierarchy::average(unsigned s,[[maybe_unused]] bool final_samples) {
#ifndef AMREX_USE_GPU
  if(input.amr.orifice.last) {restrict_cut(s);return true;}
#endif
  ax::average_down(levels[1].stage(s),levels[0].stage(s),0,columns,refRatio(0));
#ifndef AMREX_USE_GPU
  if(input.amr.thermal_moment) return restrict_thermal(s,final_samples);
#endif
  return true;
}

void GasHierarchy::accumulate(int lev,GasStage clock) {
  const auto start=MPI_Wtime();
  const auto& geometry=Geom(lev);
  const auto view=block_view(geometry.Domain(),geometry.Domain(),geometry);
  for(int d=0;d<3;++d) {
    if(geometry.Domain().length(d)==1) continue;
    const auto& f=levels[lev].flux[d];
    const double factor=clock.integral_s()*view.area(d);
    if(!lev) correction->CrseInit(f,d,0,0,columns,-factor,ax::FluxRegister::ADD);
    else correction->FineAdd(f,d,0,0,columns,factor);
  }
  sync_seconds+=MPI_Wtime()-start;
}

#ifndef AMREX_USE_GPU
void GasHierarchy::match_fluxes() {
  const auto start=MPI_Wtime();
  for(int d=0;d<3;++d) if(Geom(0).Domain().length(d)>1)
    ax::average_down_faces(levels[1].flux[d],levels[0].flux[d],refRatio(0),Geom(0));
  sync_seconds+=MPI_Wtime()-start;
}

// A coarse predictor can spend a trace reactant on adjacent faces before
// an end-of-step register takes it back. Use the same area flux on both
// levels at every stage. The two-stream model also needs the matching
// divergence in its nonconservative volume source.
bool GasHierarchy::coupled_stage(unsigned s,GasStage clock) {
  for(unsigned pass=0;;++pass) {
    if(pass) ++replays;
    for(int lev=0;lev<2;++lev) {
      // A failed coarse leaf can depend on a fine-owned face. Retry
      // both levels with the same first-order flux, then reduce dt.
      levels[lev].bad.setVal(pass?1:0);
      if(!faces(lev,s,pass!=0,clock)) return false;
    }
    match_fluxes();
    bool blocked=false;
    if(update(0,s,clock,blocked) && update(1,s,clock,blocked)) break;
    if(pass) return false;
  }
  const auto start=MPI_Wtime();
  if(!average(s+1)) return false;
  sync_seconds+=MPI_Wtime()-start;
  // The next stage checks its own CFL, including restricted parents.
  return s!=2 || std::isfinite(rate(0,3));
}
#endif

bool GasHierarchy::synchronize() {
  const auto start=MPI_Wtime();
  if(run.trace) {
    before_sync=inventory(3);
    const auto old=inventory();
    for(int k=0;k<width;++k) before_sync[k]-=old[k]+run.step.boundary_change[k];
  }
  correction->ClearInternalBorders(Geom(0));
#ifndef AMREX_USE_GPU
  if(input.amr.orifice.last) {
    // Reflux returns a correction per full cell volume. Apply it only
    // to the fluid part before replacing covered parents.
    auto& coarse=levels[0];
    auto& delta=coarse.partial;
    delta.setVal(0.);
    correction->Reflux(delta,1.,0,0,columns,Geom(0));
    for(ax::MFIter m(delta);m.isValid();++m) {
      const auto dst=coarse.stage(3).array(m);
      const auto dq=delta.const_array(m);
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        const double a=coarse.plate.section(it()).fraction();
        if(a) for(int k=0;k<width;++k) dst(it(),k)+=dq(it(),k)/a;
      }
    }
  } else
#endif
    correction->Reflux(levels[0].stage(3),1.,0,0,columns,Geom(0));
  if(!average(3)) return false;
  if(run.trace) {
    after_sync=inventory(3);
    const auto old=inventory();
    for(int k=0;k<width;++k) after_sync[k]-=old[k]+run.step.boundary_change[k];
  }
  const bool valid=std::isfinite(rate(0,3));
  sync_seconds+=MPI_Wtime()-start;
  return valid;
}

}  // namespace hundun::detail
