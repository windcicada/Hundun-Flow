// SPDX-License-Identifier: Apache-2.0
#include "turb_model_detail.hpp"
#include "supersonic_step.hpp"
#include "mesh_block_detail.hpp"
#include "supersonic_stage_detail.hpp"
#include "flow_pressure_stage_detail.hpp"
#include "mpi_supersonic_detail.hpp"
#include "supersonic_sweep_detail.hpp"
#include "supersonic_face_detail.hpp"
#include "supersonic_transport_detail.hpp"
#include "supersonic_reaction_detail.hpp"
#include "supersonic_source_detail.hpp"
#include "thermo_remap_detail.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <utility>

namespace hundun {
namespace {

using Clock = std::chrono::steady_clock;
constexpr Status kGrid{StatusCode::invalid_plan, 853U};
constexpr Status kRetry{StatusCode::rejected_step, 854U};
double wave_rate(const GasGrid& grid,std::size_t i,Real3 v,double sound) noexcept {
  const auto h=grid.size(i);
  double rate=detail::gas_rate(grid.cells,h,v,sound);
  if(grid.columns.data) {
    const auto& col=grid.columns.data[i%grid.cells.x];
    auto speed=[&](double s) {
      return std::abs(v.y-s*v.x)+sound*std::sqrt(1.+s*s);
    };
    const double scale=2.*std::max(col.left,col.right)/(col.left+col.right);
    rate=scale*(std::abs(v.x)+sound)/h.x+
         std::max(speed(grid.slope(i,0)),speed(grid.slope(i,1)))/h.y+
         (grid.cells.z>1?(std::abs(v.z)+sound)/h.z:0.);
  }
  const auto* a=grid.area_m2.data;
  if(a) rate=rate*std::max(a[i],a[i+1])*h.x/detail::gas_volume(grid,i);
  return rate;
}

Status rate_limit(const GasGrid& grid, Span<const GasFace> cells,
                  std::size_t& limiting,double& max_rate,
                  GasDiffusionReport& peak,unsigned stage,GasStepLimit* initial=nullptr) noexcept {
  max_rate=0.;
  Status status;
  for (std::size_t i = 0; i < cells.size; ++i) {
    if(grid.solid(i)) continue;
    const auto& q = cells.data[i];
    const double rate=wave_rate(grid,i,q.velocity,q.sound_speed);
    double diffusion{};
    if(grid.transport) {
      status=grid.transport->rate(grid,q,diffusion,i);
      if(!status) break;
    }
    const double local=rate+diffusion;
    if(initial) {
      // Keep diffusion at this same state. Removing sound can move the maximum.
      const double advection=wave_rate(grid,i,q.velocity,0.);
      if(local>initial->wave+initial->diffusion) {
        initial->cell=i;
        initial->wave=rate;
        initial->advection=advection;
        initial->diffusion=diffusion;
      }
      if(advection+diffusion>initial->transport) {
        initial->transport=advection+diffusion;
        initial->transport_cell=i;
      }
    }
    if(local>peak.wave_rate+peak.diffusion_rate) {
      peak.wave_rate=rate;
      peak.diffusion_rate=diffusion;
      peak.cell=i;
      peak.stage=stage;
    }
    if (local > max_rate) {
      max_rate = local;
      limiting = i;
    }
  }
  if(grid.exchange && grid.transport) status=grid.exchange->agree(status);
  if(!status) return status;
  return grid.exchange?grid.exchange->maximum(max_rate):Status{};
}

}  // namespace

Status GasStepper::advance(const SupersonicGas& gas, const GasGrid& grid, GasControl control,
                           Span<GasConserved> state, double max_dt, GasStepReport& report,
                           GasStepLimit* limit) {
  const auto n = state.size;
  const auto ns = gas.thermo().independent_species_count();
  const auto width = detail::gas_width(ns);
  const auto dims = grid.cells;
  const auto h = grid.spacing;
  auto budget = std::move(report.boundary_change);
  auto production=std::move(report.production);
  auto profiles=std::move(report.profiles);
  auto ports=std::move(report.ports);
  auto port_rates=std::move(report.port_exchange);
  report = {};
  report.boundary_change = std::move(budget);
  report.production=std::move(production);
  report.profiles=std::move(profiles);
  report.ports=std::move(ports);
  report.port_exchange=std::move(port_rates);
  auto* reaction=grid.reaction;
  const bool les=grid.transport && grid.transport->les();
  auto* exchange=grid.exchange;
  auto agree=[&](Status result){ return exchange?exchange->agree(result):result; };
  const auto count=exchange?exchange->storage():n;
  const auto area=grid.area_m2;
  Status valid;
  if (!(control.resolve_frequency_hz>=0. && std::isfinite(control.resolve_frequency_hz)) ||
      (control.resolve_frequency_hz>0. && !control.acoustic) ||
      (grid.source && control.acoustic) || !(control.time_s>=0. && std::isfinite(control.time_s)) ||
      !gas.thermo().fingerprint() || !state.data || !n || (n<2 && !reaction) ||
      dims.x < 1 || dims.y < 1 || dims.z < 1 ||
      n % dims.x || n / dims.x % dims.y || n / dims.x / dims.y != std::size_t(dims.z) ||
      !(h.x > 0 && h.y > 0 && h.z > 0 && h.x*h.y*h.z > 0 && std::isfinite(h.x*h.y*h.z)) ||
      !(control.cfl > 0. && control.cfl <= 1.) || !(max_dt > 0.) || !std::isfinite(max_dt) ||
      count<n || count > (std::numeric_limits<std::size_t>::max() / width - 3) / (reaction?4:3))
    valid=kGrid;
  if(control.wall_flux!=GasWallFlux::mirror && control.wall_flux!=GasWallFlux::riemann &&
     control.wall_flux!=GasWallFlux::thermal) valid=kGrid;
  if(control.scheme==GasScheme::pressure_correction) valid=kGrid;
  if(reaction && (!ns || control.scheme==GasScheme::sharp)) valid=kGrid;
  if(control.all_speed && control.scheme!=GasScheme::hllc &&
     control.scheme!=GasScheme::muscl) valid=kGrid;
  const auto moment=grid.thermal_moment;
  const auto extra=moment.data?detail::remap::Image::width:0;
  if(moment.data || moment.size) {
    if(!moment.data || moment.size!=n || !ns || !control.acoustic || reaction ||
       count>remap_.max_size()/(2+extra)) valid=kGrid;
    const int sizes[]{dims.x,dims.y,dims.z};
    for(unsigned d=0;d<3;++d) if(sizes[d]>1 && grid.boundary[d]!=GasBoundary::periodic)
      valid=kGrid;
  }
  bool open_acoustic=false;
  if(control.acoustic) {
    if(!control.all_speed || control.scheme!=GasScheme::muscl || control.limiter_length ||
       area.data || grid.widths.data || grid.columns.data || grid.solids.size ||
       grid.transport) valid=kGrid;
    const int sizes[]{dims.x,dims.y,dims.z};
    int inlet=-1, outlet=-1;
    for(unsigned s=0;s<6;++s) {
      const auto& port=grid.ports[s];
      if(grid.patches[s].data || grid.wall_profiles[s] || port.drive.size) valid=kGrid;
      if(sizes[s/2]==1 || grid.boundary[s/2]==GasBoundary::periodic) continue;
      if(port.kind==GasPortKind::slip) continue;
      if(port.kind==GasPortKind::mass_flux_inlet && inlet<0) inlet=int(s);
      else if(port.kind==GasPortKind::pressure_outlet && outlet<0) outlet=int(s);
      else valid=kGrid;
    }
    // Intersecting planes would require a joint corner solve.
    if(inlet>=0 && outlet>=0 && inlet/2!=outlet/2) valid=kGrid;
    open_acoustic=inlet>=0 || outlet>=0;
  }
  if(control.limiter_length!=0. && (control.scheme!=GasScheme::muscl ||
     !(control.limiter_length>0.) || !std::isfinite(control.limiter_length))) valid=kGrid;
  if(grid.widths.size || grid.widths.data) {
    if(!grid.widths.data || grid.widths.size!=count || area.data ||
       control.scheme==GasScheme::sharp || control.scheme==GasScheme::teno) valid=kGrid;
    if(valid) for(std::size_t i=0;i<count;++i) {
      const auto w=grid.size(i);
      if(!(w.x>0. && w.y>0. && w.z>0. && w.x*w.y*w.z>0. && std::isfinite(w.x*w.y*w.z)))
        {valid=kGrid;break;}
    }
  }
  if(grid.columns.data || grid.columns.size || grid.eta.data || grid.eta.size) {
    if(!grid.columns.data || !grid.eta.data || !grid.widths.data ||
       grid.columns.size!=std::size_t(dims.x) || dims.x<2 || dims.y<2 ||
       grid.eta.size<std::size_t(dims.y)+1+(exchange && exchange->peer(3)) ||
       grid.boundary[1]==GasBoundary::periodic) valid=kGrid;
  }
  if(grid.solids.size || grid.labels.size || grid.solids.data || grid.labels.data) {
    if(!grid.solids.data || !grid.solids.size || !grid.labels.data || grid.labels.size!=count ||
       area.data || control.scheme==GasScheme::sharp) valid=kGrid;
    if(valid) {
      for(std::size_t i=0;i<count;++i)
        if(grid.labels.data[i]>grid.solids.size) {valid=kGrid;break;}
      for(std::size_t i=0;i<grid.solids.size;++i) {
        const auto& box=grid.solids.data[i];
        const auto s=box.inlet_side;
        if(s>6 || (s<6 && (!grid.surface_budget ||
           !detail::imposed_inlet(box.inlet,s/2,s%2?1:-1)))) valid=kGrid;
        for(unsigned face=0;face<6;++face) if(const auto* p=box.openings[face])
          if(s<6 || !grid.surface_budget || p->kind!=GasPortKind::mass_flux_inlet ||
             !p->patch_id || grid.port_count<6 || p->patch_id>grid.port_count-6) valid=kGrid;
        const auto& port=box.wall;
        if(!detail::gas_wall(port.kind) || port.wall_law!=GasWallLaw::resolved ||
           (port.kind==GasPortKind::no_slip && !grid.transport)) valid=kGrid;
      }
    }
  }
  if(!grid.transport)
    for(const auto& port:grid.ports)
      if(port.wall_law!=GasWallLaw::resolved) valid=kGrid;
  if(control.scheme==GasScheme::teno) {
    if(area.data || n<2 || width>std::numeric_limits<std::size_t>::max()/11) valid=kGrid;
    const int size[]{dims.x,dims.y,dims.z};
    for(unsigned d=0;d<3;++d) {
      const bool split=exchange && (exchange->peer(2*d) || exchange->peer(2*d+1));
      if(size[d]!=1 && size[d]<(split?3:6)) valid=kGrid;
    }
  }
  if(control.scheme==GasScheme::sharp &&
      ((!exchange && n<6) || (dims.x>1)+(dims.y>1)+(dims.z>1)!=1)) valid=kGrid;
  if(grid.transport && (control.scheme==GasScheme::sharp || area.data ||
      grid.transport->composition.size()!=ns+1 || grid.transport->mass_flux.size()!=ns+1 ||
      (ns && !grid.transport->mechanism && grid.transport->inverse_sc.size()!=ns+1))) valid=kGrid;
  if(grid.transport && grid.transport->molecular_schmidt) {
    const auto sc=*grid.transport->molecular_schmidt;
    if(!grid.transport->mechanism || !grid.transport->inverse_sc.empty() ||
       !(sc>0.) || !std::isfinite(sc) || !std::isfinite(1./sc)) valid=kGrid;
  }
  if(grid.transport) {
    const auto& model=grid.transport->turbulence;
    const auto* closure=detail::turbulence_model(model.kind);
    if(!closure || closure->wall!=WallTreatmentKind::resolved) valid=kGrid;
    if(les && (!(model.turbulent_prandtl>0. && model.turbulent_schmidt>0.) ||
       !std::isfinite(model.turbulent_prandtl+model.turbulent_schmidt))) valid=kGrid;
  }
  if(area.size || area.data) {
    if(!area.data || area.size!=n+1 || dims.y!=1 || dims.z!=1) valid=kGrid;
    if(valid) for(std::size_t i=0;i<=n;++i)
      if(!(area.data[i]>0. && std::isfinite(area.data[i]*h.x))) valid=kGrid;
  }
  if(valid) try {
    report.boundary_change.assign(width,0.);
    if(grid.port_count && grid.port_count<6) valid=kGrid;
    port_stage_.resize(grid.port_count);
    report.ports.resize(grid.port_count);
    report.port_exchange.resize(grid.port_count,ns);
    exchange_stage_.resize(grid.port_count,ns);
    faces_.resize(count);
    if(control.acoustic) predictor_.resize(n);
    if(extra) remap_.resize(count+(1+extra)*n);
    if(grid.transport) {
      grid.transport->gradient.resize(count);
      if(grid.columns.data) grid.transport->scalar_slopes.resize(count*2*(ns+2));
      if(grid.columns.data && les && grid.transport->mixture_diffusion())
        grid.transport->mass_slopes.resize(count*2*ns);
      valid=grid.transport->allocate_walls(grid,n);
    }
    if(les) grid.transport->eddy.resize(count);
    trial_.resize((reaction?3:2)*n);
    report.production.resize(reaction?ns:0);
    troubled_.resize(count);
    // Five ghosted arrays, then two local vectors for the independent
    // correction. Acoustic mode never uses the RK species-rate layout.
    rates_.resize(control.acoustic?5*count+2*n:n*width);
    const auto audit=std::size_t(control.acoustic && ns!=0);
    boundary_.resize(width+std::size_t(control.acoustic)+extra+audit);
    species_.resize(((reaction?3:2)*n+count+3)*ns);
    std::size_t rows=0;
    const int sizes[]{dims.x,dims.y,dims.z};
    for(unsigned side=0;side<6;++side) {
      const auto faces=n/sizes[side/2];
      if(control.acoustic && sizes[side/2]>1 && grid.boundary[side/2]!=GasBoundary::periodic &&
         grid.ports[side].kind==GasPortKind::pressure_outlet && !(exchange && exchange->peer(side)))
        outlet_.resize(faces);
      const auto span=grid.patches[side];
      if((span.size || span.data) && (!span.data || span.size!=faces)) valid=kGrid;
      const bool active=grid.wall_profiles[side] && !(exchange && exchange->peer(side));
      if(active && (!grid.surface_budget || !detail::gas_wall(grid.ports[side].kind) ||
                     grid.boundary[side/2]==GasBoundary::periodic)) valid=kGrid;
      wall_stage_[side].assign(active?faces:0,{});
      report.profiles[side].resize(active?faces:0);
    }
    for(unsigned d=0;d<3;++d)
      if(sizes[d]>1 && (grid.boundary[d]==GasBoundary::periodic ||
          (exchange && (exchange->peer(2*d) || exchange->peer(2*d+1)))))
        rows=std::max(rows,n/sizes[d]);
    outgoing_.resize(rows*(width+1+extra+audit));
    incoming_.resize(rows*(width+1+extra+audit));
    if(control.scheme==GasScheme::teno) {
      stencil_.resize(detail::teno_storage(ns));
      if((dims.x>1)+(dims.y>1)+(dims.z>1)>1) {
        quadrature_.resize(2*width*count);
        line_.resize(2*width*std::max({dims.x,dims.y,dims.z}));
      }
    }
    if(control.scheme==GasScheme::sharp) {
      initial_faces_.resize(count);
      initial_fractions_.resize(count*ns);
    }
  } catch(...) { valid={StatusCode::allocation_failure,853U}; }
  valid=agree(valid);
  if(!valid) return valid;
  auto slot = [&](std::size_t i) -> Span<double> {
    return {ns ? species_.data() + i*ns : nullptr, ns};
  };
  for (std::size_t i = 0; i < 2*n; ++i) trial_[i].species_density = slot(i);
  GasFlux flux;
  const auto scratch=2*n+count;
  if(reaction) for(std::size_t i=0;i<n;++i)
    trial_[2*n+i].species_density=slot(scratch+3+i);
  flux.species=slot(scratch+2);
  detail::GasSweep sweep{gas,grid,control,report,faces_.data(),troubled_.data(),
                         rates_.data(),boundary_.data(),slot(scratch),slot(scratch+1),
                         flux,outgoing_.data(),incoming_.data()};
  sweep.stencil_work={stencil_.data(),stencil_.size()};
  sweep.profiles=&wall_stage_;
  sweep.ports={port_stage_.data(),port_stage_.size()};
  sweep.port_exchange=&exchange_stage_;
  if(control.scheme==GasScheme::teno && (dims.x>1)+(dims.y>1)+(dims.z>1)>1) {
    sweep.quadrature=quadrature_.data();
    sweep.line_work=line_.data();
  }

  auto restore = [&](const GasConserved* u, unsigned stage, bool* repeated = nullptr) {
    const auto stamp = Clock::now();
    Status result;
    for (std::size_t i = 0; i < n; ++i) {
      GasRecovery q;
      q.primitive.fractions = slot(2*n + i);
      const auto cell=extra?detail::remap::resolved(u[i],moment.data[i]):u[i];
      const auto status = gas.recover(cell, q);
      if (status) faces_[i] = gas_face(cell, q);
      else {
        if (result) result = status;
        if (!report.failed_cells) report.first_cell = {stage, i, 3, status.detail};
        ++report.failed_cells;
        if (repeated) {
          if (troubled_[i]) *repeated = true;
          troubled_[i] = 1;
        }
      }
    }
    report.thermo_seconds += std::chrono::duration<double>(Clock::now()-stamp).count();
    return agree(result);
  };

  const auto initial = restore(state.data, 0);
  if (!initial) return initial;
  // Both MUSCL donor layers are fixed for all pressure trials and retries.
  if(extra) {
    std::copy_n(moment.data,n,remap_.data());
    const int sizes[]{dims.x,dims.y,dims.z};
    if(exchange) for(unsigned d=0;d<3;++d) if(exchange->peer(2*d) || exchange->peer(2*d+1)) {
      const auto status=exchange->planes(d,n/sizes[d],1,remap_.data());
      if(!status) return status;
    }
  }
  auto halo=[&]()->Status {
    if(exchange) {
      auto status=exchange->start(sweep.stage,faces_.data(),troubled_.data());
      if(!status) return status;
      status=exchange->finish(faces_.data(),troubled_.data(),slot(2*n).data);
      if(!status) return status;
    }
    if(control.scheme==GasScheme::sharp && !sweep.initial) {
      for(std::size_t i=0;i<count;++i) {
        initial_faces_[i]=faces_[i];
        if(ns) {
          auto* data=initial_fractions_.data()+i*ns;
          std::copy_n(faces_[i].fractions.data,ns,data);
          initial_faces_[i].fractions={data,ns};
        }
      }
      sweep.initial=initial_faces_.data();
    }
    return {};
  };
  // LES and sampled wall stresses depend on halo values at the current
  // stage. Use the same coefficients in the CFL estimate and face update.
  const bool early=grid.transport && grid.transport->before_cfl();
  auto prepare_transport=[&](unsigned level) -> Status {
    if(!early) return {};
    sweep.stage=level;
    std::fill(troubled_.begin(),troubled_.end(),0);
    auto ready=halo();
    if(ready) ready=grid.transport->prepare(grid,faces_.data(),level);
    if(ready && grid.transport->wall_model)
      ready=grid.transport->sample_walls(gas,grid,faces_.data());
    return ready;
  };
  const auto ready=prepare_transport(1);
  if(!ready) return ready;
  double initial_rate{};
  GasDiffusionReport first{};
  if(limit) *limit={};
  const auto bounds=rate_limit(grid,{faces_.data(),n},report.limiting_cell,initial_rate,first,1,limit);
  if(!bounds) return bounds;
  if(!control.acoustic) {
    const auto ports=detail::static_planes(gas,grid,state.data,slot(scratch));
    if(!ports) return ports;
  }
  double rate_bound=initial_rate;
  if(control.acoustic) {
    // A constant-volume reaction keeps the velocity. Its new physical
    // sound speed is evaluated separately after the first half-step.
    rate_bound=0.;
    for(std::size_t i=0;i<n;++i)
      rate_bound=std::max(rate_bound,detail::gas_rate(dims,h,faces_[i].velocity,0.));
    const auto port_limit=detail::acoustic_rate(gas,grid,faces_.data(),slot(scratch),rate_bound);
    if(!port_limit) return port_limit;
    if(exchange) {
      const auto status=exchange->maximum(rate_bound);
      if(!status) return status;
    }
  }
  const detail::PressureWindow window{control.resolve_frequency_hz};
  double dt=window.step(max_dt,rate_bound,control.cfl);
  for (;;) {
    if (!(dt > 0.) || !std::isfinite(dt)) return kRetry;
    detail::GasSourceTrial source(grid.source);
    report.vapor_mass_kg = 0.;
    const GasConserved* base=state.data;
    sweep.dt=dt;
    report.wall_tails=0;
    std::fill(report.ports.begin(),report.ports.end(),PortFlow{});
    report.port_exchange.clear();
    std::fill(report.boundary_change.begin(), report.boundary_change.end(), 0.);
    if(grid.surface_budget) {
      report.surfaces.fill(0.);
      for(auto& plane:report.profiles) std::fill(plane.begin(),plane.end(),std::array<double,6>{});
    }
    report.wall_impulse_x=0.;
    report.diffusion=first;
    if(grid.transport)
      for(auto& zone:grid.transport->internal.zones) zone.heat_w=0.;
    report.peak_cfl = initial_rate * dt;
    report.linear={};
    bool accepted = true;
    auto react=[&](const GasConserved* from,GasConserved* into) {
      auto status=agree(reaction->integrate(gas,grid,from,into,n,.5*dt,report));
      if(status.code==StatusCode::rejected_step) {
        if(from==state.data) ++report.rejected_first;
        else ++report.rejected_second;
        accepted=false;
        return Status{};
      }
      return status;
    };
    if(reaction) {
      report.reaction={};
      std::fill(report.production.begin(),report.production.end(),0.);
      auto* mixed=trial_.data()+2*n;
      auto status=react(state.data,mixed);
      if(!status) return status;
      if(accepted) {
        base=mixed;
        status=restore(base,0);
        if(!status) return status;
      }
    }
    const GasConserved* current=base;
    if(control.acoustic && accepted) {
      double wave=initial_rate;
      if(reaction) {
        report.diffusion={};
        const auto bound=rate_limit(grid,{faces_.data(),n},report.limiting_cell,wave,
                                    report.diffusion,1);
        if(!bound) return bound;
      }
      if(exchange) {
        sweep.stage=1;
        std::fill(troubled_.begin(),troubled_.end(),0);
        const auto status=halo();
        if(!status) return status;
      }
      const auto status=acoustic(gas,grid,{base,n},dt,wave,control.resolve_frequency_hz>0.,report);
      if(status.code==StatusCode::rejected_step) accepted=false;
      else if(!status) return status;
      current=trial_.data();
    }
    for (unsigned s = 0; !control.acoustic && s < 3 && accepted; ++s) {
      if(early && (s || reaction || report.halvings)) {
        const auto refreshed=prepare_transport(s+1);
        if(!refreshed) return refreshed;
      }
      if (s || reaction) {
        std::size_t cell{};
        double rate{};
        const auto bound=rate_limit(grid,{faces_.data(),n},cell,rate,report.diffusion,s+1);
        if(!bound) return bound;
        const double cfl=dt*rate;
        if (cfl > report.peak_cfl) {
          report.peak_cfl = cfl;
          report.limiting_cell = cell;
        }
        if (cfl > 1.) { accepted = false; break; }
      }
      auto* next = trial_.data() + (s % 2)*n;
      sweep.stage = s + 1;
      const auto clock=detail::gas_stage(s,control.time_s,dt);
      sweep.time_s=clock.time_s;
      std::fill(troubled_.begin(), troubled_.end(), 0);
      for (unsigned pass = 0; ; ++pass) {
        sweep.replay = pass != 0;
        std::fill(rates_.begin(), rates_.end(), 0.);
        std::fill(boundary_.begin(), boundary_.end(), 0.);
        auto status=early && !pass?Status{}:halo();
        if(status) status=sweep.run();
        if(status.code==StatusCode::rejected_step && status.detail==857U) {
          ++report.rejected_open_correct;
          accepted=false;
          break;
        }
        if (!status) {
          std::fill(report.boundary_change.begin(), report.boundary_change.end(), 0.);
          report.wall_impulse_x=0.;
          return status;
        }
        const auto stamp = Clock::now();
        for (std::size_t i = 0; i < n; ++i)
          detail::update_gas(base[i], current[i], &rates_[i*width], clock, next[i]);
        report.update_seconds += std::chrono::duration<double>(Clock::now()-stamp).count();
        bool repeated = false;
        const auto checked=restore(next,s+1,&repeated);
        if(checked) break;
        if(checked.code==StatusCode::mpi_failure) return checked;
        if (!detail::gas_retry(pass,control.scheme,false)) { accepted = false; break; }
        if (pass == 1) {
          // Switching a shared face can exhaust its other neighbor. Allow
          // one extension of the marked set. A cell already using HLLE on
          // every face cannot benefit, so all ranks shorten the step then.
          double blocked = repeated ? 1. : 0.;
          if (exchange) {
            const auto synced = exchange->maximum(blocked);
            if (!synced) return synced;
          }
          if (!detail::gas_retry(pass,control.scheme,blocked!=0.)) { accepted = false; break; }
        }
        // Only faces incident to failed cells change order. Recompute the
        // shared flux for both neighbors before retrying this complete stage.
        const auto previous = restore(current, s);
        if (!previous) return previous;
      }
      if (!accepted) break;
      for (std::size_t k = 0; k < width; ++k)
        report.boundary_change[k] += clock.integral_s() * boundary_[k];
      for(std::size_t i=0;i<report.ports.size();++i)
        report.ports[i].integrate(port_stage_[i],clock.quadrature);
      report.port_exchange.integrate(exchange_stage_,clock.quadrature);
      report.wall_tails+=sweep.wall_tails;
      report.wall_impulse_x+=clock.integral_s()*sweep.wall_force;
      if(grid.surface_budget) {
        for(std::size_t i=0;i<sweep.surfaces.size();++i)
          report.surfaces[i]+=clock.integral_s()*sweep.surfaces[i];
        for(unsigned side=0;side<6;++side)
          for(std::size_t j=0;j<wall_stage_[side].size();++j)
            for(unsigned k=0;k<6;++k)
              report.profiles[side][j][k]+=clock.quadrature*wall_stage_[side][j][k];
      }
      if(grid.transport) {
        grid.transport->integrate(clock.integral_s(),report.diffusion);
        auto& zones=grid.transport->internal.zones;
        for(std::size_t i=0;i<zones.size();++i)
          zones[i].heat_w+=(clock.integral_s()/dt)*grid.transport->stage_heat_w[i];
      }
      current = next;
    }
    if (accepted && grid.source) {
      // restore() already populated the faces from RK stage three. Reject
      // both participants if exchange or the following reaction fails.
      const auto result = grid.source->prepare({faces_.data(), n}, {trial_.data(), n},
                                               dt, report);
      if (result.code == StatusCode::rejected_step) accepted = false;
      else if (!result) return result;
    }
    if(reaction && accepted) {
      // Both transport paths end in trial_[0..n). Nothing touched the caller's
      // state yet, even if the last rank rejects this second half-step.
      const auto status=react(current,trial_.data());
      if(!status) return status;
    }
    if(accepted && !control.acoustic) {
      const auto status=detail::static_planes(gas,grid,current,slot(scratch));
      if(status.code==StatusCode::numerical_failure || status.code==StatusCode::rejected_step) {
        ++report.rejected_open_end;
        accepted=false;
      } else if(!status) return status;
    }
    if(accepted && open_acoustic) {
      const auto status=acoustic_endpoint(gas,grid,current,slot(scratch),slot(scratch+1),dt,report);
      if(status.code==StatusCode::rejected_step) {
        ++report.rejected_open_end;
        accepted=false;
      } else if(!status) return status;
    }
    if (accepted) {
      if(control.acoustic) {
        // No trial rates reach a port until both half-steps have passed.
        std::copy(port_stage_.begin(),port_stage_.end(),report.ports.begin());
        report.port_exchange.integrate(exchange_stage_,1.);
        report.fluid_volume=n*h.x*h.y*h.z;
      }
      if(grid.transport && grid.transport->track_energy) {
        auto& k=report.diffusion.kinetic;
        const auto energy=[](const GasConserved& u) {
          const auto m=u.momentum_density;
          return .5*(m.x*m.x+m.y*m.y+m.z*m.z)/u.density;
        };
        long double start{},end{};
        for(std::size_t i=0;i<n;++i) {
          if(grid.solid(i)) continue;
          const double v=grid.widths.data?detail::gas_volume(grid,i):1.;
          start+=energy(state.data[i])*v;
          end+=energy(current[i])*v;
        }
        const double volume=grid.widths.data?1.:h.x*h.y*h.z;
        k.initial=double(start)*volume;
        k.final=double(end)*volume;
      }
      for (std::size_t i = 0; i < n; ++i) {
        if(control.acoustic) {
          const double rate=(current[i].density-state.data[i].density)/dt;
          report.mass_residual+=rate*rate*h.x*h.y*h.z;
        } else if(grid.surface_budget && !grid.solid(i)) {
          const double v=detail::gas_volume(grid,i);
          const double rate=(current[i].density-state.data[i].density)/dt;
          report.mass_residual+=v*rate*rate;
          report.fluid_volume+=v;
        }
        const auto dst = state.data[i].species_density;
        state.data[i] = current[i];
        state.data[i].species_density = dst;
        if (ns) std::copy_n(current[i].species_density.data, ns, dst.data);
      }
      if(extra) std::copy_n(remap_.data()+count,n,moment.data);
    source.commit();
      report.dt = dt;
      return {};
    }
    std::fill(report.boundary_change.begin(), report.boundary_change.end(), 0.);
    report.wall_impulse_x=0.;
    if(control.acoustic) {
      report.surfaces.fill(0.);
      report.pressure_error=0.;
    }
    report.reaction={};
    std::fill(report.production.begin(),report.production.end(),0.);
    if (report.halvings == control.max_halvings) return kRetry;
    ++report.halvings;
    dt *= 0.5;
    const auto original = restore(state.data, 0);
    if (!original) return original;
  }
}

}  // namespace hundun
