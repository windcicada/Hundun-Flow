// SPDX-License-Identifier: Apache-2.0
#include "flow_block_pressure_detail.hpp"
#include "flow_block_guard_detail.hpp"
#include "flow_block_interval_detail.hpp"
#include "flow_pressure_stage_detail.hpp"
#include "pdf_blocks_detail.hpp"
#include "io_output_detail.hpp"
#include "discrete_acoustic_detail.hpp"
#include "supersonic_stage_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace hundun::detail {
namespace {
constexpr Status reject{StatusCode::rejected_step,883U};
constexpr Status communication{StatusCode::mpi_failure,883U};

double length(Real3 u) { return std::sqrt(metric::dot(u,u)); }

constexpr double Real3::* direction_member[]{&Real3::x,&Real3::y,&Real3::z};

// Receiver EOS row only, in kg/(s Pa). The packet is oriented by the
// sweep owner. Its smaller coefficient is rho_d M and the signed gap
// preserves |Q|/c_d^2, even when the full flux carries a reconstructed state.
PressureResponse receiver_response(PressureResponse a,double sign,double ri,double rd) noexcept {
  const double drift=sign*(a.neighbor-a.owner);
  const double base=std::min(a.owner,a.neighbor);
  if(!(drift>0. && base>0. && ri>0. && rd>0.) || ri==rd) return a;
  // Near pressure equilibrium K_i/c_i^2 is approximated by rho_i.
  const double diag=base*(ri/rd),off=diag+drift;
  if(!(diag>0. && off>diag && std::isfinite(off))) return a;
  return sign>0.?PressureResponse{diag,off}:PressureResponse{off,diag};
}
}  // namespace

Status allocate_projection(GasRun& a) {
  return output_collective_stage(a.comm,[&]() -> Status {
    a.blocks->projection=std::make_shared<BlockProjection>(
      a.comm,*a.blocks,a.input.names.size()-1,a.trace || a.input.pressure_window().staged_waves(),
      a.input.blocks->time==PressureTime::midpoint);
    if(staged(a.input.blocks->time)) {
      auto& s=*a.blocks;
      auto& q=*s.projection;
      const auto ns=a.input.names.size()-1;
      // Seed pressure uses grid slots only until predict() returns. Later
      // IMEX trials reuse this scratch for two dense wet-cell columns.
      if(a.input.blocks->time==PressureTime::imex)
        q.stage.resize(std::max(q.p.size(),2*s.wet.size()));
      else if(a.input.pressure_window().staged_waves()) q.stage.resize(q.p.size());
      if(a.input.blocks->hybrid) q.reduced.resize(q.p.size());
      q.known.allocate(s.wet.size(),ns);
      if(a.input.blocks->segmented) q.endpoint.allocate(s.wet.size(),ns);
      q.first.resize(s.wet.size()*(ns+5));
      if(a.input.blocks->time==PressureTime::imex) {
        q.reduced.resize(q.p.size());
        q.inlet.bind(a);
        q.walls.enabled=a.input.blocks->acoustic_wall;
        q.second.resize(q.first.size());
        // A non-null excess marks a complete residual, including on dry
        // ranks. All ranks must use the same face width and veto decisions.
        for(auto& v:q.slow) v.resize(std::max<std::size_t>(1,q.first.size()));
        q.implicit.resize(ns+5);
      }
      if(a.input.blocks->nested) q.deferred.resize(q.first.size());
      q.accepted.resize(a.input.grid.port_count,ns);
      q.ports.resize(a.input.grid.port_count);
    }
    return {};
  });
}

bool BlockProjection::assemble(GasRun& a,double dt,bool corrected,bool inner,double* excess,
                               double* lifted_prepare_s,bool prepared_seed) {
  auto& s=*a.blocks;
  const auto& b=s.mesh.grid;
  const auto& join=s.mesh.join;
  const auto& zones=a.input.blocks->zones;
  auto& step=a.step;
  const auto w=step.boundary_change.size();
  step.ports.assign(a.input.grid.port_count,{});
  step.port_exchange.clear();
  std::fill(rows.begin(),rows.end(),metric::BlockRow{});
  std::fill(s.rates.begin(),s.rates.end(),0.);
  std::fill(s.signals.begin(),s.signals.end(),metric::Signal{});
  std::fill(advective.begin(),advective.end(),metric::Signal{});
  const bool observe=a.trace || a.input.pressure_window().staged_waves();
  const bool refresh=a.input.blocks->nested && !inner;
  const auto offset=w+(observe?8:7);
  const auto extra=offset+(refresh?w-1:0);
  const auto width=extra+(excess?w:0);
  const bool split=a.input.pressure_window().imex;
  const bool pair_rhs=split && dt>0. && !replaying && s.projected.guard==0.;
  if(excess) std::fill_n(excess,s.rates.size(),0.);
  const bool budget=excess && (level_id==1 || interval) && s.work.convection.width && !y.empty();
  // Only a complete IMEX residual has the actual reconstructed fluxes.
  const bool enlarged=excess && !opening_band.empty();
  OpeningStep check;
  if(enlarged) check.audit=passive;
  if(budget) std::fill(second.begin(),second.end(),0.);
  guard=0.;
  if(refresh) std::fill(deferred.begin(),deferred.end(),0.);
  if(inner) for(std::size_t i=0;i<s.wet.size();++i) {
    const auto* slow=deferred.data()+w*i;
    s.signals[i].diffusion=slow[0];
    std::copy(slow+1,slow+w,s.rates.data()+w*i+1);
  }
  auto* tr=a.input.grid.transport;
  if(tr) tr->stage={};

  // Keep the EOS unknown at the end of the step. Project and exchange
  // one pressure level for ALL faces, including the non-orthogonal term.
  const bool centered=a.input.blocks->time==PressureTime::midpoint;
  const bool coupled=staged(a.input.blocks->time);
  if(centered) for(int j:s.wet) {
    const double start=s.face[j].pressure_pa;
    stage[j]=PressureStage{start}.at(p[j]-start,.5);
  }
  auto* pressure=centered?stage.data():p.data();
  exits={};
  wave_faces=blended_faces=low_faces=shared_waves=tails=0;
  const bool hybrid=a.input.blocks->hybrid;
  // Positive implicit diagonal, including the stage pressure predictor.
  const bool receiver=split && a.input.blocks->receiver && dt>0. && !hybrid && !replaying;
  const metric::ProjectionFaces model{s,zones,pressure,grad.data(),velocity.data(),
                                      slopes,{y.data(),y.size()},a.input.gas.thermo(),coupled?dt:.5*dt,
                                      hybrid?reduced.data():nullptr,centered,coupled,
                                      split,replaying && split?reduced.data():nullptr};
  // The conservative trial already carries the preceding pressure
  // impulse. Predict only its change at this DIRK stage. Retain the
  // previous gradient until the new one is available on the same mesh.
  const bool lift=corrected && coupled && !hybrid;
  if(lift) for(std::size_t i=0;i<s.wet.size();++i) load[i]=grad[s.wet[i]];
  // The uncorrected seed sees the same p and gas on static panels.
  // boundary() does not use the RK diagonal. Rebuild all fluxes and
  // their pressure response below; only these base traces are identical.
  const bool base=prepared_seed && interval && split && coupled && !hybrid &&
                  !corrected && !excess && !lifted_prepare_s;
  if(!base && !metric::gradients(a.comm,b,join,work,pressure,grad.data(),
                                 [&](const metric::Panel& f){return model.boundary(f);},&axes)) return false;
  if(lift) for(std::size_t i=0;i<s.wet.size();++i) {
    const int j=s.wet[i];
    const auto dg=metric::difference(grad[j],load[i]);
    const double k=dt/s.face[j].density; // dt here is the implicit diagonal h
    auto& v=velocity[j];
    const auto u=v.mid;
    v.free=v.mid={u.x-k*dg.x,u.y-k*dg.y,u.z-k*dg.z};
    if(lifted_prepare_s) {
      // Use the same lifted velocity, not a second pressure impulse.
      // Keep the recovered internal energy, composition and temperature.
      auto& q=s.face[j];
      q.energy_density+=.5*q.density*(metric::dot(v.mid,v.mid)-metric::dot(q.velocity,q.velocity));
      q.velocity=v.mid;
    }
  }
  if(lifted_prepare_s) {
    const double start=a.trace?MPI_Wtime():0.;
    if(inner || (split && !excess)) {
      exchange_block_states(a);
      if(!inner && !s.slopes.prepare(a.comm,s,*tr)) return false;
    } else if(!reconstruct_blocks(a)) return false;
    if(a.trace) *lifted_prepare_s=MPI_Wtime()-start;
  }
  std::fill(load.begin(),load.end(),Real3{});
  s.work.convection.counts={};
  if(!centered && !coupled && !s.work.convection.width) slopes.exchange(a.comm,b,join,work,pressure);
  if(base) {
    // imex_faces initializes only local predictors. Copy both velocities
    // from the same wet halos already populated by metric::traces.
    for(const auto& e:join.links) {
      const int q=e.cell+b.step(e.side);
      if(b.wet[e.cell] && b.wet[q]) velocity[q]={s.face[q].velocity,s.face[q].velocity};
    }
  } else metric::halos(a.comm,b,join,3,work,[&](int i,double* v) {
    const auto u=velocity[i].free;
    v[0]=u.x; v[1]=u.y; v[2]=u.z;
  },[&](int i,const double* v){
    velocity[i].free={v[0],v[1],v[2]};
    if(coupled) velocity[i].mid=velocity[i].free;
  });

  std::uint64_t shared{};
  // The known velocity defect enters the face interpolation directly.
  // A wet cell next to a wall can still supply it without a six-point
  // pressure fit. Keep the existing bulk path, and admit only aligned
  // Cartesian wall neighbours with the same two-point volume weights.
  const auto rhs_pair=[&](const metric::Panel& f) {
    if(axes.contains(b,f.p) && axes.contains(b,f.q)) return true;
    const int dim=f.side/2;
    for(int k=0;k<3;++k) if(k!=dim) {
      const auto axis=direction_member[k];
      if(f.face.area.*axis!=0. || b.centre[f.p].*axis!=b.centre[f.q].*axis ||
         b.centre[f.p].*axis!=f.face.centre.*axis) return false;
    }
    // InletSchur already eliminates the velocity defect on the face
    // opposite a mass inlet. Reserve both through directions for ports.
    const auto through=[&](int j,int side) {
      return !b.wet[j+b.step(side)] && s.ports.zone(j,side)>=0;
    };
    if(through(f.p,f.side^1) || through(f.q,f.side)) return false;
    for(int d:b.stride)
      if(!b.wet[f.p-d] || !b.wet[f.p+d] || !b.wet[f.q-d] || !b.wet[f.q+d])
        return true;
    return false;
  };
  auto flux=[&](const metric::Panel& f,double* r) {
    const auto area=f.face.area;
    const double size=length(area);
    const Real3 n{area.x/size,area.y/size,area.z/size};
    const auto& left=s.face[f.p];
    metric::ProjectionFlux out{};
    auto& v=out.gas;
    v.species={r+5,w-5};
    // Form the viscous increment directly, never by subtracting two
    // nearly equal total fluxes. A shared face has one owner and one
    // message. Every diffusion refresh appends its viscous increment.
    GasFlux slow{},delta{};
    if(excess) {
      std::fill(r+extra,r+width,0.);
      delta.species={r+extra+5,w-5};
    }
    if(refresh) {
      std::fill(r+offset,r+extra,0.);
      slow.species={r+offset+4,w-5};
    }
    auto& transport=refresh?slow:v;
    double diffusion{};
    const bool interior=b.wet[f.q];
    if(interior) {
      if(!model.interior(f,n,size,out,excess?&delta:nullptr)) return false;
      if(split) guard=std::max(guard,out.guard);
      if(enlarged) {
        const double ul=metric::dot(velocity[f.p].mid,n),ur=metric::dot(velocity[f.q].mid,n);
        const double cl=left.sound_speed,cr=s.face[f.q].sound_speed;
        if(out.guard!=0. || imex::speed(ul,cl)!=0. || imex::speed(ur,cr)!=0. ||
           ul-ur>=.5*std::min(cl,cr)) check.peak[OpeningStep::bulk]=1.;
      }
      if(excess) {
        r[extra]=delta.mass;
        r[extra+1]=delta.momentum.x;
        r[extra+2]=delta.momentum.y;
        r[extra+3]=delta.momentum.z;
        r[extra+4]=delta.energy;
        for(std::size_t k=extra;k<width;++k) r[k]*=size;
      }
      const bool remote=b.site[f.q]==metric::Site::partition;
      if(remote) ++shared;
      // IMEX uses the conservative traction already in momentum. Its load
      // scratch is free here until trial(). Store one coefficient at the
      // later cell Q, only for an eligible local axial pair.
      if(pair_rhs && !remote && rhs_pair(f)) {
        const auto axis=direction_member[f.side/2];
        const int i=s.slot[f.p],j=s.slot[f.q];
        const double sum=a.volumes[i]+a.volumes[j];
        if(std::abs(area.*axis)==size &&
           std::abs(metric::weight(b,f)-a.volumes[i]/sum)<=1.e-12) {
          const double rho=out.normal_velocity>=0.?left.density:s.face[f.q].density;
          load[j].*axis=rho*(area.*axis)/sum;
        }
      }
      if(hybrid) {
        wave_faces+=out.donors.wave==1.;
        blended_faces+=out.donors.wave>0. && out.donors.wave<1.;
        low_faces+=out.donors.diffusive;
        shared_waves+=remote && out.donors.wave==1.;
      }
      if(tr && !inner) {
        if(tr->track_energy) tr->power(size,left,s.face[f.q],n,0,v);
        if(!s.slopes.interior(s,a.input.gas,*tr,f,transport,diffusion)) return false;
      }
    } else {
      const int z=s.ports.zone(f.p,f.side);
      if(hybrid && z<0) {
        if(!wall_flux(&a.input.gas.thermo(),left,n,v,tails)) return false;
        out.pressure=metric::dot(v.momentum,n);
        out.speed=std::max(-v.left_speed,v.right_speed);
      } else if(!walls.exterior(model,f,n,size,out,tails,metric::WallSample::stage)) return false;
      if(split) {
        const auto port=z>=0?s.ports.condition(zones,f.p,f.side):GasPort{};
        const auto edge=imex::boundary(left,n,z>=0?&port:nullptr,p[f.p],
                                       out.pressure,out.normal_velocity);
        guard=std::max(guard,edge);
        if(enlarged) {
          const auto mid=velocity[f.p].mid;
          if(z<0 && imex::speed(metric::dot(mid,n),left.sound_speed)!=0.)
            check.peak[OpeningStep::wall]=1.;
          check.face(f.p,n,left,z>=0?&port:nullptr,z>=0?zones[z].response:OutletResponse::native,
                     out,edge,a.input.gas.thermo(),p[f.p],mid,f.side);
        }
      }
      if(tr && !inner && z<0 && !s.slopes.wall(s,*tr,f,n,transport,diffusion)) return false;
    }
    if(refresh) {
      r[offset]=slow.momentum.x;
      r[offset+1]=slow.momentum.y;
      r[offset+2]=slow.momentum.z;
      r[offset+3]=slow.energy;
      v.momentum.x+=slow.momentum.x;
      v.momentum.y+=slow.momentum.y;
      v.momentum.z+=slow.momentum.z;
      v.energy+=slow.energy;
      for(std::size_t k=0;k<w-5;++k) v.species.data[k]+=slow.species.data[k];
      for(std::size_t k=offset;k<extra;++k) r[k]*=size;
    }
    if(!interior) {
      if(tr && !inner && tr->track_energy) tr->power(size,left,left,n,1,v);
      out.outlet.record(exits);
      block_inward(step,6+s.ports.ledger(f.p,f.side),v,size,1.);
    }
    // A deferred pressure prediction cannot publish a material flux.
    // Only complete assemblies can become the accepted stage.
    if(s.pdf && !inner && (!split || excess)) {
      double l=std::max(v.mass,0.),h=std::min(v.mass,0.);
      if(hybrid && interior) {
        l=out.donors.left;
        h=out.donors.right;
      } else if(out.outlet.kind!=metric::OutletFlow::none) {
        l=out.outlet.left;
        h=out.outlet.right;
      }
      if(!s.pdf->record(s.slot[f.p],f.side,size,v.mass,l,h)) return false;
    }
    r[0]=size*v.mass;
    r[1]=size*v.momentum.x;
    r[2]=size*v.momentum.y;
    r[3]=size*v.momentum.z;
    r[4]=size*v.energy;
    for(std::size_t k=5;k<w;++k) r[k]*=size;
    r[w]=out.response.owner;
    r[w+1]=out.response.neighbor;
    r[w+2]=out.pressure*area.x;
    r[w+3]=out.pressure*area.y;
    r[w+4]=out.pressure*area.z;
    r[w+5]=size*out.speed;
    r[w+6]=diffusion;
    if(observe) r[w+7]=size*std::abs(out.normal_velocity);
    for(std::size_t k=0;k<width;++k) if(!std::isfinite(r[k])) return false;
    return r[w+5]>0. && diffusion>=0.;
  };
  auto add=[&](int cell,int side,double sign,const double* r) {
    const auto i=s.slot[cell];
    auto* rates=s.rates.data()+w*i;
    for(std::size_t k=0;k<w;++k) rates[k]-=sign*r[k];
    if(excess) for(std::size_t k=0;k<w;++k) excess[i*w+k]-=sign*r[extra+k];
    if(budget) {
      // Outgoing antidiffusive rates in kg/s. Reuse the exact integrated
      // packet on both sides, including the remote side of a partition.
      auto* debit=second.data()+i*w;
      double balance=r[extra];
      for(std::size_t k=5;k<w;++k) {
        const double x=r[extra+k];
        debit[k]+=std::max(0.,sign*x);
        balance-=x;
      }
      debit[4]+=std::max(0.,sign*balance);
    }
    PressureResponse response{r[w],r[w+1]};
    if(receiver && sign*r[0]<0.) {
      const int donor=cell+b.step(side);
      // A wet halo contains the same centre density used by the face owner.
      if(b.wet[donor])
        response=receiver_response(response,sign,s.face[cell].density,s.face[donor].density);
    }
    metric::add_pressure(rows[i],side,sign,response);
    if(!pair_rhs) {
      load[i].x+=sign*r[w+2];
      load[i].y+=sign*r[w+3];
      load[i].z+=sign*r[w+4];
    }
    s.signals[i].add(side,r[w+5]);
    s.signals[i].diffusion+=r[w+6];
    if(refresh) {
      auto* slow=deferred.data()+w*i;
      slow[0]+=r[w+6];
      for(std::size_t k=1;k<w;++k) slow[k]-=sign*r[offset+k-1];
    }
    if(observe) advective[i].add(side,r[w+7]);
  };
  if(!metric::sweep(a.comm,b,join,int(width),work,flux,add)) return false;
  opening_veto=enlarged && check.rejected();
  if(split && dt>0.) inlet.begin(a,model,dt);
  step.shared_faces=shared;
  return true;
}

// Reintegrate from the SAME base on every sweep. Pressure changes the
// mass flux, the face traction and total energy, never the cell state by
// an extra post-solve overwrite. The Jacobian is only a preconditioner
// for the nonlinear EOS and velocity fixed point.
Status BlockProjection::trial(GasRun& a,const GasConserved* base,double h,double dt,unsigned index,
                              bool* rebuild,double* excess) {
  const bool coupled=staged(a.input.blocks->time);
  auto& s=*a.blocks;
  auto& step=a.step;
  auto& d=step.diffusion;
  const auto w=step.boundary_change.size();
  const auto& b=s.mesh.grid;
  const bool resolved=a.input.pressure_window().staged_waves();
  const bool split=a.input.pressure_window().imex;
  const bool pair_rhs=split && h>0. && !replaying && s.projected.guard==0.;
  double peak[11]{};
  peak[9]=guard;
  // Slot 8 is a rebuild flag only on a deferred inner trial. On a
  // complete enlarged trial it carries the ring CFL or an independent
  // veto, reduced on all ranks by the same existing maximum.
  const bool enlarged=excess && !rebuild && !opening_band.empty();
  if(enlarged && opening_veto) peak[8]=imex::invalid;
  int at[3]{-1,-1,-1};
  const bool locate=coupled && a.trace;
  step.diffusion={};
  for(std::size_t i=0;i<rows.size();++i) {
    const int j=s.wet[i];
    const auto& start=s.face[j];
    const double inv=1./a.volumes[i];
    if(split) peak[9]=std::max(peak[9],imex::change(s.step_pressure[i],start.pressure_pa));
    const double wave=s.signals[i].rate(a.volumes[i]);
    const double diffusion=s.signals[i].diffusion*inv;
    if(enlarged) {
      if(imex::change(s.step_pressure[i],start.pressure_pa)!=0. ||
         imex::change(s.step_pressure[i],p[j])!=0.) peak[8]=imex::invalid;
      if(opening_band[j]) {
        // As in initial_rate, retain the cell estimate as well as the
        // actual face rate, taking opposite-side maxima before summing.
        auto signal=s.signals[i];
        for(int side=0;side<6;++side) {
          metric::Face f;
          if(!b.face(j,side,f)) {peak[8]=imex::invalid; break;}
          signal.add(side,std::abs(metric::dot(f.area,start.velocity))+start.sound_speed*length(f.area));
        }
        const double local=dt*(signal.rate(a.volumes[i])+diffusion);
        peak[8]=std::isfinite(local)?std::max(peak[8],local):imex::invalid;
      }
    }
    if(wave+diffusion>d.wave_rate+d.diffusion_rate) {
      d.wave_rate=wave;
      d.diffusion_rate=diffusion;
      const int x=j%b.stride[1]-1,y0=(j/b.stride[1])%(b.n[1]+2)-1,z=j/b.stride[2]-1;
      d.cell=x+b.n[0]*(y0+b.n[1]*z);
      d.stage=index+1;
    }
    peak[2]=std::max(peak[2],dt*(wave+diffusion));
    if(a.trace || resolved) {
      peak[4]=std::max(peak[4],advective[i].rate(a.volumes[i])+diffusion);
      peak[5]=std::max(peak[5],wave);
      peak[6]=std::max(peak[6],diffusion);
    }
    auto* rate=s.rates.data()+i*w;
    for(std::size_t k=0;k<w;++k) rate[k]*=inv;
    if(excess) {
      auto* slow_rate=excess+i*w;
      double change{};
      for(std::size_t k=0;k<w;++k) {
        slow_rate[k]*=inv;
        implicit[k]=rate[k]-slow_rate[k];
        if(a.trace) {
          const double scale=k==4?std::max(start.pressure_pa,std::abs(start.energy_density)):
                             k>0 && k<4?start.density*start.sound_speed:start.density;
          change=std::max(change,std::abs(slow_rate[k])/scale);
        }
      }
      peak[10]=std::max(peak[10],dt*change);
      rate=implicit.data();
    }
    // A segmented trial also budgets the step-start excess. Capture
    // the actual velocity before replacing it with the updated donor.
    if(interval && excess) {
      const auto mid=velocity[j].mid;
      second[w*i+1]=mid.x;
      second[w*i+2]=mid.y;
      second[w*i+3]=mid.z;
    }
    if(h==0.) continue;  // first physical trace, no storage equation
    const auto cell=[&]() {
      return j%b.stride[1]-1+b.n[0]*((j/b.stride[1])%(b.n[1]+2)-1+b.n[1]*(j/b.stride[2]-1));
    };
    const double old_peak[]{peak[0],peak[1],peak[7]};
    auto& trial=s.stage.cells[i];
    update_gas(base[i],base[i],rate,{0.,h,1.,1.},trial);
    GasRecovery q;
    q.primitive.fractions={y.data(),y.size()};
    if(!a.input.gas.recover(trial,q,start.temperature_k)) {
      if(rebuild) {
        // A new donor may drain a species absent in the lagged
        // diffusion stencil. Rebuild at this iterate on every rank.
        peak[8]=1.;
        if(locate) at[0]=cell();
        break;
      }
      ++step.failed_cells;
      peak[0]=std::numeric_limits<double>::infinity();
      if(locate) at[0]=cell();
      if(a.input.blocks->hybrid || split) {
        reduced[j]=1;
        failed=true;
        continue;
      }
      break;
    }
    if(split) {
      const auto jump=imex::change(s.step_pressure[i],q.primitive.pressure_pa);
      peak[9]=std::max(peak[9],jump);
      if(enlarged && jump!=0.) peak[8]=imex::invalid;
      // Keep the actual recovered trial, before the inlet Schur row or
      // the linear solve. Neither the pressure unknown nor its halo is scratch.
      stage[i]=q.primitive.pressure_pa;
      stage[rows.size()+i]=q.sound_speed;
    }
    const double defect_kg_s=a.volumes[i]*((trial.density-base[i].density)/h-rate[0]);
    peak[3]=std::max(peak[3],std::abs(defect_kg_s));
    const double delta=q.primitive.pressure_pa-p[j];
    const double storage=coupled ?
      projection::storage(a.volumes[i],start.density,start.sound_speed,h).mass :
      a.volumes[i]/(dt*start.sound_speed*start.sound_speed);
    rows[i].diagonal+=storage;
    rhs[i]=delta*storage;
    peak[0]=std::max(peak[0],PressureStage{start.pressure_pa}.relative(delta));

    // A DIRK stage transports the actual trial, including the pressure
    // impulse. Also require convergence of all material flux donors.
    if(coupled) {
      // Preserve the physical predictor until the stage-one face budget.
      // Entries 4 and above hold outgoing excesses, not a second rate yet.
      if(excess && index==1 && !interval) {
        const auto mid=velocity[j].mid;
        second[w*i+1]=mid.x;
        second[w*i+2]=mid.y;
        second[w*i+3]=mid.z;
      }
      const auto m=trial.momentum_density;
      const Real3 u{m.x/trial.density,m.y/trial.density,m.z/trial.density};
      const auto dv=std::max(length(metric::difference(start.velocity,u)),
                             length(metric::difference(velocity[j].mid,u)));
      peak[1]=std::max(peak[1],dv/start.sound_speed);
      const double rho=start.density;
      const auto v0=start.velocity;
      const Real3 dm{m.x-rho*v0.x,m.y-rho*v0.y,m.z-rho*v0.z};
      peak[7]=std::max({peak[7],length(dm)/(rho*start.sound_speed),
        std::abs(trial.density-start.density)/start.density,
        std::abs(trial.energy_density-start.energy_density)/
          std::max(start.pressure_pa,std::abs(start.energy_density))});
      for(std::size_t k=0;k<y.size();++k)
        peak[7]=std::max(peak[7],std::abs(trial.species_density.data[k]/start.density-
                                         start.fractions.data[k]));
      // Keep the projected face predictor intact until the global
      // admissibility check. DIRK has no further use for the load here.
      if(locate) for(int k=0;k<3;++k)
        if(peak[BlockDefect::component[k]]>old_peak[k]) at[k]=cell();
      if(pair_rhs) {
        // This is the defect of the velocity actually used on faces.
        // The pressure lift is already in mid and must not be added again.
        const auto du=metric::difference(u,velocity[j].mid);
        increment[i]=0.;
        for(int dim=0;dim<3;++dim) {
          const auto axis=direction_member[dim];
          const double coefficient=load[i].*axis;
          if(coefficient==0.) continue;
          const int site=j-b.stride[dim];
          const int k=s.slot[site]; // local P precedes Q in wet order
          // Inner passes keep mid intact until the collective rebuild
          // decision. Full passes have already saved the difference.
          const double prev=rebuild?load[k].*axis-velocity[site].mid.*axis:load[k].*axis;
          const double transfer=coefficient*(a.volumes[i]*prev+a.volumes[k]*(du.*axis));
          increment[k]-=transfer;
          increment[i]+=transfer;
        }
        if(!rebuild) load[i]=du;
      }
      if(rebuild) load[i]=u;
      else velocity[j]={u,u};
      continue;
    }

    // Remove precisely this sweep's pressure force from midpoint
    // momentum. Only the face projection applies it to the volume flux.
    auto& v=velocity[j];
    const auto m=trial.momentum_density;
    const auto n=base[i].momentum_density;
    const double r=1./(trial.density+base[i].density);
    const Real3 mid{r*(m.x+n.x),r*(m.y+n.y),r*(m.z+n.z)};
    const double k=dt*inv*r;
    const Real3 free{mid.x+k*load[i].x,mid.y+k*load[i].y,mid.z+k*load[i].z};
    if(!metric::finite(free) || !metric::finite(mid)) {
      peak[1]=std::numeric_limits<double>::infinity();
      break;
    }
    const double change=std::max(length(metric::difference(v.mid,mid)),
                                  length(metric::difference(v.free,free)));
    peak[1]=std::max(peak[1],change/start.sound_speed);
    v={free,mid};
  }
  const int metrics=split?(a.trace?11:10):rebuild?9:(coupled?8:(a.trace?7:4));
  if(!defect.collect(a.comm,a.size,a.rank,peak,metrics,at,locate))
    return communication;
  if(rebuild) {
    *rebuild=peak[8]!=0.;
    if(!*rebuild) for(std::size_t i=0;i<s.wet.size();++i)
      velocity[s.wet[i]]={load[i],load[i]};
  }
  if(a.trace || resolved) {
    if(split) s.projected.guard=std::max(s.projected.guard,peak[9]);
    s.projected.full=std::max(s.projected.full,peak[2]/dt);
    s.projected.transport=std::max(s.projected.transport,peak[4]);
    s.projected.wave=std::max(s.projected.wave,peak[5]);
    s.projected.diffusion=std::max(s.projected.diffusion,peak[6]);
  }
  step.pressure_error=peak[0];
  step.predictor_error=peak[1];
  step.conserved_error=peak[7];
  step.continuity_kg_s=peak[3];
  step.peak_cfl=std::max(step.peak_cfl,peak[2]);
  const double cfl=a.input.control.cfl;
  if(enlarged && passive && a.trace && !a.rank)
    std::fprintf(stdout,"GAS opening_audit phase=stage level=%u ring_cfl=%.17g flow_cfl=%.17g full_cfl=%.17g\n",
                 index,peak[8],dt*peak[4],peak[2]);
  if(enlarged && !OpeningStep::accepts(passive!=nullptr,peak[8],dt*peak[4],cfl)) {
    // A lower-order replay cannot waive a band or a strong-wave veto.
    failed=false;
    if(a.trace && !a.rank) {
      if(std::isfinite(peak[8]))
        std::fprintf(stdout,"GAS opening_retry phase=stage level=%u cause=ring ring_cfl=%.17g\n",
                     index,peak[8]);
      else std::fprintf(stdout,"GAS opening_retry phase=stage level=%u cause=guard\n",index);
    }
    return reject;
  }
  if(split && h>0. && (!rebuild || !*rebuild) && std::isfinite(peak[0]))
    columns=inlet.prepare(a,h,rows,rhs);
  if(resolved) {
    const bool wave=interval?
        (enlarged?interval->audit(index?static_cast<IntervalGuard::Point>(2*index):IntervalGuard::u0,
                                 peak[2],dt*peak[4],peak[8],peak[9],!std::isfinite(peak[8])):
                  interval->raw(peak[2],dt*peak[4],peak[9])):
        a.input.pressure_window().wave_ok(step.peak_cfl,s.projected.guard);
    if(!wave || !PressureWindow::stable(dt,peak[4])) {
      if(interval && a.trace && !a.rank)
        std::fprintf(stdout,"GAS interval_reject phase=stage level=%u full=%d full_cfl=%.17g flow_cfl=%.17g guard=%.0f\n",
                     index,int(enlarged),peak[2],dt*peak[4],peak[9]);
      return reject;
    }
    return {};
  }
  return step.peak_cfl<=1.?Status{}:reject;
}

Status BlockProjection::correct(GasRun& a,bool seed,BlockForcing* forcing) {
  auto& step=a.step;
  auto& s=*a.blocks;
  // Do not use an incomplete trial, a stage predictor or a guarded step.
  // Inlet pairs have their own elimination. The zero initial guess and
  // mass-rate matrix are unchanged.
  if(!seed && !replaying && a.input.pressure_window().imex && s.projected.guard==0.) {
    for(std::size_t i=0;i<increment.size();++i) {
      rhs[i]+=increment[i];
      increment[i]=0.;
    }
  } else std::fill(increment.begin(),increment.end(),0.);
  const bool split=a.input.pressure_window().imex;
  const auto& control=a.input.blocks->tolerances;
  const double cap=split?control.relative:pressure_relative;
  const double absolute_limit=split?control.absolute:1.e-30;
  const bool adaptive=split && control.inexact;
  const bool full=forcing && forcing->full;
  const double previous=forcing?forcing->previous:0.;
  // The globally reduced physical defects are a proxy for the nonlinear
  // residual, independent of the linear mass-rate norm and the predictor.
  const double d=forcing?std::max({step.pressure_error,step.predictor_error,step.conserved_error}):0.;
  double eta=cap;
  const char* source=seed?"seed":"fixed";
  bool tail=false;
  if(adaptive && !seed) {
    if(!forcing) return reject;
    if(full && previous>0. && d<previous) {
      const double ratio=d/previous;
      eta=std::clamp(.9*ratio*ratio,std::min(pressure_relative,cap),cap);
      source="ratio";
    } else if(forcing->recent>0.) {
      eta=forcing->recent;
      source=full && previous>0.?"restart":"reuse";
    } else source="cap";
    tail=d<=10.*control.nonlinear && control.nonlinear<eta;
    if(tail) eta=control.nonlinear;
  }
  const auto report=matrix.solve(rows,rhs,increment,{absolute_limit,eta,80,4,0});
  step.pressure_iterations+=report.iterations;
  const bool solved=report.status && report.true_residual_criterion_valid &&
                    report.final_true_residual<=report.true_residual_limit;
  const auto trace=[&](bool applied) {
    if(!a.trace || a.rank || !staged(a.input.blocks->time)) return;
    char detail[320]{};
    if(split) std::snprintf(detail,sizeof detail,
        " policy=%s eta=%.17g forcing=%s defect=%.17g previous=%.17g full=%d "
        "tail=%d tightened=%d rhs=%.17g applied=%d",
        control.policy(),eta,source,d,previous,int(full),int(tail),int(eta<cap),
        report.rhs_norm,int(applied));
    std::fprintf(stdout,"GAS pressure_solve stage=%u kind=%s iterations=%u initial=%.17g "
                 "residual=%.17g limit=%.17g ok=%d%s\n",level_id,seed?"seed":"correct",
                 unsigned(report.iterations),report.initial_true_residual,report.final_true_residual,
                 report.true_residual_limit,int(solved),detail);
  };
  if(!solved) {
    trace(false);
    return report.status.code==StatusCode::mpi_failure?communication:reject;
  }
  record_pressure(step.linear,report.initial_true_residual>0.?
      report.final_true_residual/report.initial_true_residual:0.);
  int ok=1;
  for(std::size_t i=0;i<s.wet.size();++i) {
    auto& absolute=p[s.wet[i]];
    absolute+=increment[i];
    if(!(absolute>0. && std::isfinite(absolute))) ok=0;
  }
  if(MPI_Allreduce(MPI_IN_PLACE,&ok,1,MPI_INT,MPI_MIN,a.comm)!=MPI_SUCCESS) {
    trace(false);
    return communication;
  }
  if(ok && !seed && a.input.pressure_window().imex)
    inlet.back_substitute(a,increment,velocity,{y.data(),y.size()},stage.data());
  if(ok && adaptive && forcing) {
    forcing->recent=eta;
    if(full) forcing->previous=d;
  }
  trace(ok!=0);
  return ok?Status{}:reject;
}

Status project_blocks(GasRun& a,const GasConserved* from,double dt) {
  auto& s=*a.blocks;
  auto& q=*s.projection;
  auto& step=a.step;
  if(staged(a.input.blocks->time)) return q.stages(a,from,dt);
  if(s.pdf) s.pdf->clear_flux();
  for(int j:s.wet) {
    q.p[j]=s.face[j].pressure_pa;
    q.velocity[j]={s.face[j].velocity,s.face[j].velocity};
  }
  const auto solved=pressure_sweeps(step,reject,[&]() {
    if(!q.assemble(a,dt)) return reject;
    return q.trial(a,from,dt,dt,0);
  },[&]() -> Status {
    return q.correct(a);
  });
  if(solved && s.pdf) s.pdf->integrate(1.);
  if(solved && a.input.grid.transport) a.input.grid.transport->integrate(dt,step.diffusion);
  return solved;
}

}  // namespace hundun::detail
