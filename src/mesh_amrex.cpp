// SPDX-License-Identifier: Apache-2.0
#include "bc_inlet_rows_detail.hpp"
#include "mesh_amrex_detail.hpp"
#include "io_output_detail.hpp"
#ifndef AMREX_USE_GPU
#include "flow_pressure_stage_detail.hpp"
#endif

#include <AMReX.H>
#include <AMReX_ParallelDescriptor.H>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>

namespace hundun::detail {
namespace {
// A binary base-grid marker is inherited by every child. Only the
// resolved, stationary wall has a hierarchy flux budget.
bool supported_surface(const GasCase& c) {
  if(!c.grid.surface_budget) return true;
#ifdef AMREX_USE_GPU
  return false;
#else
  const bool marked=!c.fluid_marker.empty();
  if(marked && (c.solids.size()!=1 || !c.grid.transport ||
                 c.amr.thermal_moment || c.amr.pdf.fields ||
                 (c.amr.spray.vapor>=0 && (!c.amr.spray.film || !c.amr.subcells.mixed.empty())))) return false;
  if((!marked && (c.patches.empty() || !c.solids.empty())) || c.control.scheme!=GasScheme::muscl ||
     c.amr.orifice.last || c.amr.kapila || !c.areas.empty()) return false;
  for(bool profile:c.grid.wall_profiles) if(profile) return false;
  for(const auto& p:c.patches) {
    const auto& host=c.grid.ports[p.side];
    if(host.kind==GasPortKind::no_slip) {
      if(p.port.kind!=GasPortKind::mass_flux_inlet || host.wall_temperature ||
         c.amr.thermal_moment || c.amr.pdf.fields ||
         (c.amr.spray.vapor>=0 && !c.amr.spray.film)) return false;
    } else if((p.port.kind!=GasPortKind::characteristic && p.port.kind!=GasPortKind::mass_flux_inlet) ||
              host.kind!=p.port.kind) return false;
    for(const auto& q:c.patches) {
      if(&q==&p) break;
      if(q.side==p.side && (!q.rows.empty() || !p.rows.empty())) {
        if(!disjoint_inlet_rows(q.rows,p.rows)) return false;
        continue;
      }
      if(q.side==p.side && q.lower.x<p.upper.x && q.upper.x>p.lower.x &&
         q.lower.y<p.upper.y && q.upper.y>p.lower.y &&
         q.lower.z<p.upper.z && q.upper.z>p.lower.z) return false;
    }
  }
  return true;
#endif
}
int layers(const GasCase& c) {
  const auto n=c.mesh.exact_cells;
  // The transverse W -> point -> average conversion reads two cells
  // twice in each transverse direction, in addition to the normal trace.
  if(c.control.scheme==GasScheme::teno && (n.x>1)+(n.y>1)+(n.z>1)>1) return 4;
  return int(gas_halo(c.control.scheme));
}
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
  info.max_level=c.amr.refined()?1:0;
  const auto n=c.mesh.exact_cells;
  info.ref_ratio={ax::IntVect(c.amr.ratio(n.x),c.amr.ratio(n.y),c.amr.ratio(n.z))};
  info.max_grid_size={ax::IntVect(c.amr.block)};
  info.blocking_factor={ax::IntVect(1)};
  info.refine_grid_layout=false;
  return info;
}
}  // namespace

void GasLevel::define(const ax::BoxArray& ba,const ax::DistributionMapping& dm,
                      const ax::Geometry& g,int width,int halo,int extra_flux) {
  state.define(ba,dm,width,halo);
#ifdef AMREX_USE_GPU
  primitive.define(ba,dm,7+(width-5),halo);
  workspace.define(ba,dm,std::max(1,3*(width-5)),halo);
#endif
  for(auto& target:work) target.define(ba,dm,width,halo);
  bad.define(ba,dm,1,1);
  for(int d=0;d<3;++d) {
    flux[d].define(ax::convert(ba,ax::IntVect::TheDimensionVector(d)),dm,width+extra_flux,0);
    owner[d]=flux[d].OwnerMask(g.periodicity());
  }
}
GasHierarchy::GasHierarchy(GasRun& r)
    : ax::AmrCore(geometry(r.input),options(r.input)),run(r),input(r.input),
      width(int(gas_width(input.gas.thermo().independent_species_count()))),
      halo(layers(input)),columns(width+input.amr.pdf.extra(width)+(input.amr.kapila?4:0)+int(input.amr.thermal_moment)),
      scratch(3*(width-5)) {
#ifdef AMREX_USE_GPU
  bind_device();
#else
  face_pressure=!input.fluid_marker.empty();
  for(const auto& p:input.patches) if(input.grid.ports[p.side].kind==GasPortKind::no_slip) {
    perforated[p.side]=true;
    face_pressure=true;
  }
  if(run.trace) for(const auto& p:input.patches)
    if(p.swirl) {torque.resize(input.patches.size());break;}
  if(input.amr.pdf.fields) {
    pdf.allocate(input.amr.pdf,width);
    if(input.amr.hybrid) opposite.resize(pdf.increment.size());
  }
#endif
}

Status GasHierarchy::start() {
  ax::BoxArray ba(Geom(0).Domain());
  ba.maxSize(input.amr.block);
  ax::DistributionMapping dm(ba);
  SetFinestLevel(0);
  SetBoxArray(0,ba);
  SetDistributionMap(0,dm);
  MakeNewLevelFromScratch(0,0.,ba,dm);
  ax::BoxArray fine;
  if(input.amr.region_seed) {
    const auto status=initial_regions(fine);
    if(!status) return status;
  } else if(!input.amr.subcells.mixed.empty()) {
    const auto status=geometry_layout(fine);
    if(!status) return status;
  } else if(!input.amr.fine.empty()) {
    ax::Vector<ax::Box> boxes;
    for(const auto& box:input.amr.fine) {
      const auto lo=box.lower,hi=box.upper;
      boxes.emplace_back(ax::IntVect(lo.x,lo.y,lo.z),ax::IntVect(hi.x-1,hi.y-1,hi.z-1));
    }
    fine=ax::BoxArray(boxes.data(),int(boxes.size()));
    if(boxes.size()>1) fine.removeOverlap();
    fine.maxSize(ax::IntVect(input.amr.block)/refRatio(0));
    fine.refine(refRatio(0));
  }
  if(fine.size()) {
    ax::DistributionMapping distribution(fine);
    SetFinestLevel(1);
    SetBoxArray(1,fine);
    SetDistributionMap(1,distribution);
    MakeNewLevelFromScratch(1,0.,fine,distribution);
    interfaces();
    if(!average(0)) return {StatusCode::numerical_failure,895U};
  }
#ifndef AMREX_USE_GPU
  if(input.amr.pdf.fields && !pdf_valid()) return {StatusCode::invalid_case,893U};
#endif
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
  if(input.amr.interval) {
    const auto status=adapt(0,0.,true);
    if(!status) return status;
  }
#ifndef AMREX_USE_GPU
  if(input.amr.spray.vapor>=0 && !spray_start()) return {StatusCode::invalid_case,894U};
#endif
  return {};
}

void GasHierarchy::allocate(GasLevel& level,int lev,const ax::BoxArray& ba,
                            const ax::DistributionMapping& dm) {
  // A lone moment column can also hold the first auxiliary face flux.
  const int extra=input.amr.thermal_moment?
    thermal_flux_slots+remap_begin()-columns+(input.grid.transport?width-5:0):
      int(face_pressure); // inviscid wall pressure on the same accepted face
  level.define(ba,dm,Geom(lev),columns,halo,extra);
  if(input.grid.reaction) level.reacted.define(ba,dm,columns,halo);
#ifndef AMREX_USE_GPU
  if(input.reaction.pasr() && input.transport.les()) level.mixing.define(ba,dm,2,0);
  if(input.amr.pressure) {
    level.projection.define(ba,dm,columns+extra);
    if(lev) level.projection.parents.define(ax::coarsen(ba,refRatio(0)),dm,LevelProjection::acceleration,1);
  }
  if(input.amr.orifice.last) {
    level.plate.define(input.amr,lev,Geom(lev));
    level.force.define(ba,dm,3,0);
    if(!input.amr.fine.empty()) level.partial.define(ba,dm,width,0);
  } else if(!input.areas.empty()) {
    level.force.define(ba,dm,1,0);
  }
  if(input.amr.kapila) level.expansion.define(ba,dm,2,0);
  if(input.amr.thermal_moment) level.thermal.define(ba,dm,thermal_slots,0);
  if(input.amr.pdf.dynamic) {
    level.test.define(ba,dm,10,1);
    level.products.define(ba,dm,2,1);
    level.coefficient.define(ba,dm,1,0);
  }
  if(lev && (input.amr.pressure || input.grid.transport || input.control.scheme==GasScheme::teno)) {
    const auto& geom=Geom(lev);
    level.support.define(ba,dm,1,halo);
    // Valid cell or same-level image = 1, missing fine neighbor = 0,
    // physical exterior = -1 (handled by the characteristic/wall trace).
    level.support.BuildMask(geom.Domain(),geom.periodicity(),1,0,-1,1);
    level.parents.define(ax::coarsen(ba,refRatio(0)),dm,columns,(halo+1)/2+1);
  }
#endif
}

void GasHierarchy::MakeNewLevelFromScratch(int lev,double,const ax::BoxArray& ba,
                                           const ax::DistributionMapping& dm) {
  auto& level=levels[lev];
  allocate(level,lev,ba,dm);
#ifdef AMREX_USE_GPU
  ax::MultiFab target(ba,dm,width,halo,ax::MFInfo().SetArena(ax::The_Pinned_Arena()));
#else
  auto& target=level.state;
#endif
  for(ax::MFIter m(target);m.isValid();++m) {
    const auto view=block_view(m.validbox(),m.fabbox(),Geom(lev));
    const auto a=target.array(m);
    for(ax::BoxIterator it(m.validbox());it.ok();++it) {
      const auto& i=it();
      auto centre=view.centre(tuple(i));
#ifndef AMREX_USE_GPU
      if(input.amr.orifice.last) centre=level.plate.centre(i,view);
#endif
      const auto& region=input.region(centre);
      const auto& q=region.state;
      a(i,0)=q.density;
      a(i,1)=q.momentum_density.x;
      a(i,2)=q.momentum_density.y;
      a(i,3)=q.momentum_density.z;
      a(i,4)=q.energy_density;
      for(int k=5;k<width;++k) a(i,k)=q.species_density.data[k-5];
#ifndef AMREX_USE_GPU
      if(input.amr.thermal_moment) a(i,width)=0.;
      if(input.amr.kapila) for(unsigned j=0;j<2;++j) {
        a(i,width+j)=region.stream==j?q.density:0.;
        a(i,width+2+j)=region.stream==j?1.:0.;
      }
      if(input.amr.pdf.fields) pdf_state(a,i);
#endif
    }
  }
#ifdef AMREX_USE_GPU
  ax::htod_memcpy(level.state,target);
  for(ax::MFIter m(target);m.isValid();++m)
    host_to_device+=std::uint64_t(m.fabbox().numPts())*width*sizeof(double);
#endif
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

#ifndef AMREX_USE_GPU
double GasHierarchy::rate(int lev,unsigned s) {
  const auto& a=levels[lev].stage(s);
  const auto h=spacing(Geom(lev));
  const GasDuct duct{input.areas.empty()?nullptr:input.areas.data(),h.x};
  const auto dims=tuple(Geom(lev).Domain().size());
  limits[lev].advection_diffusion=0.;
  const std::size_t ns=width-5;
  double maximum{};
  for(ax::MFIter m(a);m.isValid();++m) {
    const auto data=a.const_array(m);
    for(ax::BoxIterator it(m.validbox());it.ok();++it) {
      if(!input.fluid_marker.empty() && solid(lev,it())) continue;
      if(input.amr.kapila) {
        StreamState phase{};
        GasFace q{};
        if(!stream_state(data,it(),{scratch.data(),ns},q,phase))
          maximum=std::numeric_limits<double>::infinity();
        else maximum=std::max(maximum,gas_rate(dims,h,q.velocity,q.sound_speed));
        continue;
      }
      auto size=h;
      if(input.amr.orifice.last) {
        const auto slice=levels[lev].plate.section(it());
        if(!slice.fraction()) continue;
        size.y*=slice.y;
        size.z*=slice.z;
      }
      GasRecovery q{};
      if(ns) q.primitive.fractions={scratch.data()+ns,ns};
      const auto state=cell(data,it(),{scratch.data(),ns},input.amr.thermal_moment);
      if(!input.gas.recover(state,q)) maximum=std::numeric_limits<double>::infinity();
      else {
        const double wave=gas_rate(dims,size,q.primitive.velocity,q.sound_speed);
        if(input.pressure_window().staged_waves())
          limits[lev].advection_diffusion=std::max(limits[lev].advection_diffusion,
                                                gas_rate(dims,size,q.primitive.velocity,0.));
        maximum=std::max(maximum,duct.area?duct.rate(it()[0],wave):wave);
      }
    }
  }
  const auto before=MPI_Wtime();
  ax::ParallelDescriptor::ReduceRealMax(maximum);
  reduction(before);
  return maximum;
}

#endif

Status GasHierarchy::advance(double cap,std::uint64_t index) {
  const auto start=MPI_Wtime();
  const auto& control=input.control;
  auto& step=run.step;
  auto ports=std::move(step.ports);
  auto port_rates=std::move(step.port_exchange);
  step={};
  step.ports=std::move(ports);
  step.ports.resize(input.grid.port_count);
  step.port_exchange=std::move(port_rates);
  step.port_exchange.resize(input.grid.port_count,width-5);
  step.boundary_change.resize(width);
  const bool reacting=input.grid.reaction;
  if(reacting) step.production.resize(width-5);
  if(input.amr.profile) {
    profile={};
    profile.exchange=communication;
    profile.flux=flux_seconds;
    profile.sync=sync_seconds;
    profile.reduce=collective_seconds;
    profile.regrid=regrid_seconds;
  }
  double first=ceiling(0,control.time_s);
  if(input.amr.profile) {
    profile.count=finestLevel()+1;
    profile.cap=cap;
    profile.candidate=control.cfl/first;
  }
  double dt=std::min(cap,control.cfl/first);
  const double period=input.amr.period_s;
#ifndef AMREX_USE_GPU
  const bool coupled_ports=input.amr.pressure && input.pressure_window().staged_waves();
  if(!coupled_ports && !static_planes(0)) return {StatusCode::numerical_failure,857U};
  if(input.amr.pressure && control.resolve_frequency_hz>0.) {
    const auto window=input.pressure_window();
    double transport{};
    if(window.staged_waves()) {
      transport=limits[0].advection_diffusion;
      if(finestLevel()) transport=std::max(transport,limits[1].advection_diffusion);
      if(!opening_bound(first,transport,PressurePass::estimate)) return {StatusCode::rejected_step,896U};
    }
    const double wave=window.wave_step(control.cfl,first);
    const double candidate=window.step(wave,transport,control.cfl);
    dt=std::min(cap,candidate);
    profile.pressure_bound=dt==cap?"cap":dt==window.interval()?"frequency":
                   dt==wave?(window.staged_waves()?"stage_wave":"wave_diffusion"):"transport";
    if(input.amr.profile) profile.candidate=candidate;
    if(run.trace && !run.rank && window.hybrid)
      std::printf("AMR pressure_limit step=%llu full_s_inv=%.17g full_wave_s=%.17g "
                  "period_limit_s=%.17g initial_s=%.17g by=%s\n",
                  static_cast<unsigned long long>(index),first,wave,window.interval(),dt,profile.pressure_bound);
    else if(run.trace && !run.rank)
      std::printf("AMR pressure_limit step=%llu full_s_inv=%.17g transport_s_inv=%.17g "
                  "stage_wave_s=%.17g period_limit_s=%.17g initial_s=%.17g by=%s\n",
                  static_cast<unsigned long long>(index),first,transport,wave,window.interval(),
                  dt,profile.pressure_bound);
  }
  if(period>0.) {
    if(!tags.valid(period,control.time_s)) return {StatusCode::invalid_case,893U};
    const auto proposed=dt;
    dt=tags.limit(period,control.time_s,proposed);
    profile.regrid_limit=dt<proposed;
    if(run.trace && !run.rank)
      std::printf("AMR regrid_limit step=%llu target_s=%.17g proposed_s=%.17g trial_s=%.17g elapsed=%u\n",
                  static_cast<unsigned long long>(index),tags.next(period),proposed,dt,tags.elapsed);
  }
  if(input.amr.pdf.fields && !pdf_draw(index)) return {StatusCode::invalid_case,893U};
  int section=-1;
  if(run.trace && input.areas.empty() && !input.amr.orifice.last && input.amr.spray.vapor<0) {
    const auto& g=Geom(0);
    for(int d=0;d<3;++d)
      if(g.isPeriodic(d) && g.Domain().length(d)>1 &&
         g.Domain().length((d+1)%3)==1 && g.Domain().length((d+2)%3)==1) section=d;
  }
#endif
  for(;;) {
    if(!(dt>0.) || !std::isfinite(dt)) return {StatusCode::rejected_step,854U};
    const auto attempt_start=input.amr.profile?MPI_Wtime():0.;
    ++attempts;
    std::fill(step.boundary_change.begin(),step.boundary_change.end(),0.);
    std::fill(step.ports.begin(),step.ports.end(),PortFlow{});
    step.port_exchange.clear();
    step.surfaces.fill(0.);
    step.peak_cfl=dt*first;
    if(correction) correction->setVal(0.);
    bool ok=true;
    step.wall_tails=0;
    step.wall_impulse_x=0.;
#ifndef AMREX_USE_GPU
    for(auto& zone:input.transport.internal.zones) zone.heat_w=0.;
    double crossed{};
    std::fill(torque.begin(),torque.end(),0.);
    plate_change={};
    transport[0]=transport[1]={};
    counts[0]=counts[1]={};
    if(reacting) {
      step.reaction={};
      std::fill(step.production.begin(),step.production.end(),0.);
      ok=chemistry(.5*dt,true,control.time_s);
      if(!ok) ++step.rejected_first;
    }
#endif
    const auto transport_start=input.amr.profile?MPI_Wtime():0.;
#ifndef AMREX_USE_GPU
    if(ok && input.amr.pressure) ok=pressure_transport(dt,section,crossed);
#endif
    for(unsigned s=0;s<3 && ok && !input.amr.pressure;++s) {
      const auto clock=gas_stage(s,control.time_s,dt);
      // A later stage (including the derivative filter) may have reused
      // fine.parents. Refill from the accepted base on a transport retry.
      if(s || reacting || (step.halvings && input.grid.transport))
        step.peak_cfl=std::max(step.peak_cfl,dt*ceiling(s,clock.time_s));
      if(step.peak_cfl>1.) {ok=false;break;}
      if(!input.grid.transport)  // transport fills the same halos in its CFL evaluation
        for(int lev=0;lev<=finestLevel();++lev) fill(lev,s,clock.time_s);
#ifndef AMREX_USE_GPU
      if(stage_fluxes() && finestLevel()) ok=coupled_stage(s,clock);
      else
#endif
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
        if(run.trace) {
          for(int d=0;d<3;++d) {
            if(Geom(lev).Domain().length(d)==1) continue;
            const auto& flux=levels[lev].flux[d];
            if(!run.rank) std::printf("GAS flux_max t=%.17g stage=%u level=%d axis=%d",
                                      clock.time_s,s,lev,d);
            for(int k=0;k<width;++k) {
              const auto norm=flux.norm0(k);
              if(!run.rank) std::printf(" %.17g",norm);
            }
            if(!run.rank) std::printf("\n");
          }
        }
        integrate(lev,clock);
        if(correction) accumulate(lev,clock);
      }
#ifndef AMREX_USE_GPU
      if(ok && section>=0) crossed+=clock.integral_s()*periodic_rate(section);
#endif
    }
    if(ok && correction) ok=synchronize();
    if(input.amr.profile) profile.transport+=MPI_Wtime()-transport_start;
#ifndef AMREX_USE_GPU
    if(ok && run.trace && finestLevel() && !correction) {
      after_sync=inventory(3);
      const auto old=inventory();
      for(int k=0;k<width;++k) after_sync[k]-=old[k]+step.boundary_change[k];
    }
    // Recover the unresolved reserve only on realizable samples. A
    // deterministic deposit updates all four fields by the same amount.
    const bool coupled=input.amr.spray.vapor>=0 && input.amr.thermal_moment;
    if(ok && coupled) ok=pdf_realize();
    if(ok && input.amr.spray.vapor>=0) ok=spray_trial(dt,index);
    if(ok && input.amr.pdf.fields) {
      const auto before=input.amr.profile?MPI_Wtime():0.;
      if(!coupled) ok=pdf_realize();
      if(ok) ok=pdf_finish(dt);
      if(input.amr.profile) profile.mixing+=MPI_Wtime()-before;
    }
    if(ok && reacting) {
      ok=chemistry(.5*dt,false,control.time_s+dt);
      if(ok && input.amr.pressure && input.pressure_window().staged_waves())
        ok=pressure_endpoint(dt,control.time_s+dt);
      if(!ok) ++step.rejected_second;
    }
    if(ok && !(coupled_ports && reacting) && !static_planes(3)) {
      ++step.rejected_open_end;
      ok=false;
    }
    for(int lev=0;lev<=finestLevel();++lev) levels[lev].after_reaction=false;
#endif
    if(ok) {
      for(int lev=0;lev<=finestLevel();++lev)
        std::swap(levels[lev].state,levels[lev].work[0]);
      if(run.trace && finestLevel()) {
        if(correction) ax::ParallelDescriptor::ReduceRealSum(before_sync.data(),width);
        ax::ParallelDescriptor::ReduceRealSum(after_sync.data(),width);
        if(!run.rank && !correction)
          std::printf("AMR transport t=%.17g sync=stage mass_after=%.12g energy_after=%.12g\n",
                      control.time_s+dt,after_sync[0],after_sync[4]);
        else if(!run.rank)
          std::printf("AMR transport t=%.17g mass_before=%.12g mass_after=%.12g "
                      "energy_before=%.12g energy_after=%.12g\n",control.time_s+dt,
                      before_sync[0],after_sync[0],before_sync[4],after_sync[4]);
      }
      const double all=boxArray(0).numPts();
      const double fine=finestLevel()?boxArray(1).numPts():0.;
      const double occupied=finestLevel()?fine*all/Geom(1).Domain().numPts():0.;
      [[maybe_unused]] const auto previous_layout=revision;
      auto schedule=tags;
      const auto gap=input.amr.interval;
      const bool check=period>0.?schedule.accept(period,gap,control.time_s+dt):
                              (gap && index%gap==0);
      const auto status=adapt(index,control.time_s+dt,check);
      if(!status) {
        // The previous layout is still installed, including its accepted gas.
        for(int lev=0;lev<=finestLevel();++lev)
          std::swap(levels[lev].state,levels[lev].work[0]);
        return status;
      }
      tags=schedule;
#ifndef AMREX_USE_GPU
      if(!torque.empty()) report_swirl(index);
      if(reacting) assign_reactors(previous_layout!=revision);
      if(input.amr.spray.vapor>=0) std::swap(spray,flight);
      if(input.amr.pdf.coast) input.amr.pdf.stream=pdf.next;
      if(section>=0) {
        ax::ParallelDescriptor::ReduceRealSum(crossed);
        if(!run.rank)
          std::printf("AMR periodic step=%llu t=%.17g axis=%d mass_kg=%.17g\n",
                      static_cast<unsigned long long>(index),control.time_s+dt,section,crossed);
      }
#endif
      step.dt=dt;
      cell_steps+=all+fine;
      leaf_steps+=all+fine-occupied;
      const double elapsed=MPI_Wtime()-start;
      advance_seconds+=elapsed;
      if(input.amr.profile) {
        profile.elapsed=elapsed;
        profile.exchange=communication-profile.exchange;
        profile.flux=flux_seconds-profile.flux;
        profile.sync=sync_seconds-profile.sync;
        profile.reduce=collective_seconds-profile.reduce;
        profile.regrid=regrid_seconds-profile.regrid;
      }
      return {};
    }
    if(input.amr.profile) profile.retry+=MPI_Wtime()-attempt_start;
    if(step.halvings>=control.max_halvings) return {StatusCode::rejected_step,854U};
    ++step.halvings;
    dt*=.5;
  }
}

Status initialize_amrex(GasRun& run,const ApplicationRunOptions& opts,ApplicationRunReport& report) {
  const auto& c=run.input;
  if((c.control.scheme!=GasScheme::muscl && c.control.scheme!=GasScheme::teno) || c.control.acoustic ||
     !supported_surface(c) || c.channel.mapped || !c.velocity_file.empty() ||
     (!c.areas.empty() && (c.amr.refined() || c.grid.reaction ||
                           c.grid.transport || c.mesh.exact_cells.x<2)) ||
     !c.mesh.axes_file.empty()) {
    if(!run.rank) std::fprintf(stderr,"Unsupported AMReX geometry, model or continuation\n");
    return {StatusCode::invalid_case,886U};
  }
  report.failure_phase=ApplicationFailurePhase::initialize;
  auto status=output_create_directory(run.comm,run.rank,opts.run_directory,&report.io_failure);
  if(!status) return status;
#ifdef AMREX_USE_GPU
  if(run.size!=1 || !opts.resident_cuda || c.grid.reaction || c.grid.transport ||
     c.control.scheme!=GasScheme::muscl) return {StatusCode::invalid_case,892U};
  int argc{};
  char** argv{};
  auto* runtime=ax::Initialize(argc,argv,false,run.comm,[](){
    ax::ParmParse pp("amrex");
    pp.add("the_arena_init_size",8*1024*1024);
    pp.add("the_arena_is_managed",0);
  });
#else
  auto* runtime=ax::Initialize(run.comm);
#endif
  run.hierarchy.reset(new GasHierarchy(run),
     [runtime](GasHierarchy* grid){delete grid;ax::Finalize(runtime);});
#ifndef AMREX_USE_GPU
  if(!run.hierarchy->prepare_wall_zones()) return {StatusCode::invalid_case,880U};
  if(!run.hierarchy->prepare_thermal()) return {StatusCode::invalid_case,895U};
#endif
  if(!opts.restart_directory.empty()) {
    report.failure_phase=ApplicationFailurePhase::restart_load;
    status=run.hierarchy->restore(opts.restart_directory,report);
  } else status=run.hierarchy->start();
  if(status && !run.rank) {
#ifdef AMREX_USE_GPU
    const char* device="cuda-resident";
#else
    const char* device="cpu";
#endif
    const auto& plan=c.amr;
    if(!plan.subcells.mixed.empty())
      std::printf("GAS mixed_parents=%zu ratio=%d protect_walls=%d\n",
                  plan.subcells.mixed.size(),plan.subcells.ratio,int(plan.protect_walls));
    if(plan.interval) for(const auto& box:plan.fine) if(box.keep)
      std::printf("GAS fine_keep lower=%d,%d,%d upper=%d,%d,%d\n",
                  box.lower.x,box.lower.y,box.lower.z,box.upper.x,box.upper.y,box.upper.z);
    std::printf("GAS backend=amrex device=%s levels=%d regrid_interval=%u integrator=%s "
                "scheme=%s flux=%s wall=%s closure=%s thermal=%s species=%zu "
                "chemistry=%s transport=%s pdf=%s fields=%d spray=%s geometry=%s\n",
                device,run.hierarchy->finestLevel()+1,plan.interval,plan.pressure?"gkc":"ssprk3",
                c.control.scheme==GasScheme::teno?"teno":"muscl",
                plan.hybrid?"hybrid":plan.pressure?"projection":c.control.all_speed?"all_speed":"hllc",
                c.control.wall_flux==GasWallFlux::thermal?"thermal":
                c.control.wall_flux==GasWallFlux::riemann?"riemann":"mirror",
                c.names.back().c_str(),plan.kapila?"kapila":plan.thermal_moment?"thermal_moment":"single",
                c.names.size(),
                c.reaction.pasr()?"pasr_algebraic_v1":c.grid.reaction?"constant_volume":"off",c.grid.transport?"on":"off",
                !plan.pdf.fields?"off":plan.pdf.root?"reactant_root_v1":"iem",plan.pdf.fields,
                plan.spray.vapor>=0?"on":"off",plan.orifice.last?"orifice":
                !c.fluid_marker.empty()?"marker":c.areas.empty()?"cartesian":"duct");
  }
  return status;
}
Status advance_amrex(GasRun& run,double dt,std::uint64_t index) {
  return run.hierarchy->advance(dt,index);
}

}  // namespace hundun::detail
