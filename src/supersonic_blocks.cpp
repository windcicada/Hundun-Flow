// SPDX-License-Identifier: Apache-2.0
#include "supersonic_blocks_detail.hpp"
#include "pdf_blocks_detail.hpp"
#include "discrete_hybrid_detail.hpp"
#include "bc_oriented_detail.hpp"
#include "bc_block_wave_detail.hpp"
#include "bc_outlet_detail.hpp"
#include "io_output_detail.hpp"
#include "supersonic_reaction_detail.hpp"
#include "supersonic_recover_detail.hpp"
#include "supersonic_stage_detail.hpp"
#include "flow_pressure_stage_detail.hpp"
#include "flow_block_pressure_detail.hpp"
#include "flow_block_guard_detail.hpp"
#include "flow_block_interval_detail.hpp"
#include "discrete_acoustic_detail.hpp"
#include "supersonic_source_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <memory>
#include <new>

namespace hundun::detail {
// The last source check already evaluates the exact gas committed by
// GasBuffer::commit. Keep only its spatial probe, not a stage, CFL,
// cumulative veto, trial state or pointer into a temporary workspace.
struct BlockEndpoint {
  BlockRates rate;
  OpeningStep opening;
  OpeningAudit audit;
  std::uint64_t step{};
  double time{};
  bool sampled{};
};

namespace {
bool static_probe(const GasCase& c) noexcept {
  const auto& b=*c.blocks;
  if(!b.receiver || b.time!=PressureTime::imex || b.hybrid || !b.local_opening_step ||
     !b.passive_opening_step || !c.grid.reaction || !c.block_pdf.fields || c.reaction.pasr() ||
     c.grid.source || c.drops || c.thermal_moment) return false;
  // Selection::condition is constant in time for these fixed panels.
  return std::all_of(b.zones.begin(),b.zones.end(),[](const auto& z) {
    return (z.port.kind==GasPortKind::mass_flux_inlet && z.response==OutletResponse::native) ||
           (z.port.kind==GasPortKind::characteristic && z.response==OutletResponse::characteristic);
  });
}

std::shared_ptr<BlockEndpoint> next_probe(const GasRun& a) noexcept {
  // This allocation is optional and local. Even a single missing
  // descriptor will force all ranks to repeat the ordinary start probe.
  try {
    auto next=std::make_shared<BlockEndpoint>();
    const auto sites=a.blocks->face.size();
    next->opening.opening.resize(sites);
    next->audit.init(sites,a.input.gas);
    next->opening.audit=&next->audit;
    return next;
  } catch(const std::bad_alloc&) {
    return {};
  }
}

constexpr Status kReject{StatusCode::rejected_step,881U};
constexpr Status kReactionWave{StatusCode::rejected_step,888U};
constexpr Status kInvalid{StatusCode::numerical_failure,881U};
constexpr Status kMpi{StatusCode::mpi_failure,881U};

// The trial's temperature hint and the default inversion can stop at
// different Newton iterates. Reuse only a previous default recovery with
// identical EOS inputs. Never retain the trial's single-cell Y scratch.
bool reuse_thermal(const GasConserved& u,Span<double> local,GasFace& face) noexcept {
  const double rho=u.density;
  if(rho!=face.density || std::memcmp(&u.energy_density,&face.energy_density,sizeof(double)) ||
     face.fractions.data!=local.data || face.fractions.size!=local.size ||
     !point::valid_span(u.species_density,local.size)) return false;
  const auto m=u.momentum_density;
  const Real3 v{m.x/rho,m.y/rho,m.z/rho};
  const auto prior=face.velocity;
  if(v.x!=prior.x || v.y!=prior.y || v.z!=prior.z) {
    // Near rest both kinetic terms may round out of the specific
    // energy. Neither can then dominate the inversion's endpoint noise.
    const double total=u.energy_density/rho;
    const double kinetic=point::kinetic_energy(v);
    if(total-kinetic!=total || total-point::kinetic_energy(prior)!=total ||
       !std::isfinite(std::sqrt(2.*kinetic)/face.sound_speed)) return false;
  }
  for(std::size_t k=0;k<face.fractions.size;++k) {
    const double y=u.species_density.data[k]/rho;
    if(std::memcmp(&y,face.fractions.data+k,sizeof(y))!=0) return false;
  }
  face.velocity=v;
  return true;
}

// After a pressure correction the conservative trial U* still belongs
// to the preceding pressure. Predict only its frozen-composition acoustic
// response. At fixed u and Y, d(rho E) = (rho E + p*) d(rho)/rho.
// Do not apply a second impulse here; assemble() lifts the face velocity.
bool thermal_guess(BlockProjection& q,std::size_t i,int p,const GasConserved& u,
                   GasConserved& out) noexcept {
  const double pressure=q.stage[i]; // zero excludes an inlet pair
  const double target=q.p[p];
  if(!pressure || target==pressure || imex::change(pressure,target)!=0. ||
     !point::valid_span(u.species_density,q.y.size())) return false;
  const double c=q.stage[q.rows.size()+i];
  const double fraction=(target-pressure)/(c*c*u.density);
  const double scale=1.+fraction;
  if(!(scale>0.) || scale==1. || !std::isfinite(scale)) return false;
  const auto m=u.momentum_density;
  out.density=u.density*scale;
  out.momentum_density={m.x*scale,m.y*scale,m.z*scale};
  out.energy_density=u.energy_density+(u.energy_density+pressure)*fraction;
  out.species_density={q.y.data(),q.y.size()};
  for(std::size_t k=0;k<q.y.size();++k) q.y[k]=u.species_density.data[k]*scale;
  return true;
}

// Restore wet cells in physical coordinates, always indexed on the owner.
template<bool Iterate,bool Selected=false>
Status restore(GasRun& a,const GasConserved* src,bool initial,Span<const std::size_t> sites,
               BlockProjection* prediction=nullptr,bool check_jump=false) {
  auto& s=*a.blocks;
  const auto& gas=a.input.gas;
  const auto ns=gas.thermo().independent_species_count();
  Status ok;
  const auto count=Selected?sites.size:s.wet.size();
  for(std::size_t j=0;j<count;++j) {
    const auto i=Selected?sites.data[j]:j;
    const auto p=s.wet[i];
    GasRecovery r;
    r.primitive.fractions={ns?s.fractions.data()+i*ns:nullptr,ns};
    auto& face=s.face[p];
    if constexpr(Iterate) {
      GasConserved guess;
      const bool shifted=prediction && thermal_guess(*prediction,i,p,src[i],guess);
      if(a.trace) {
        ++s.cost.eos_checked;
        s.cost.thermal_guesses+=shifted;
      }
      if(reuse_thermal(shifted?guess:src[i],r.primitive.fractions,face)) {
        if(a.trace) ++s.cost.eos_reused;
        continue;
      }
      if(shifted) {
        if(gas.recover(guess,r)) {
          face=gas_face(guess,r);
          continue;
        }
        // The attempted recovery touched only local fraction scratch.
        // Recover the unmodified physical trial directly on failure.
        if(a.trace) ++s.cost.thermal_fallbacks;
      }
    }
    if(!gas.recover(src[i],r)) {
      ++a.step.failed_cells;
      ok=initial?kInvalid:kReject;
      break;
    }
    face=gas_face(src[i],r);
    // The step-start CFL is a lower bound on every later peak. A temporal
    // jump at stage zero survives even a first-order face replay. Carry
    // this failure in the existing recovery collective, before assembly.
    if(check_jump && imex::change(s.step_pressure[i],face.pressure_pa)==imex::pressure)
      ok=kReactionWave;
  }
  return output_collective_status(a.comm,ok);
}

// Called only after a successful reaction. Both entrances have a complete
// default recovery, including the restored step start on each retry. With
// one uncoupled field, screen() copies every omitted state unchanged.
Status restore_reaction(GasRun& a,const GasConserved* src,bool check_jump=false) {
  const auto& s=*a.blocks;
  const auto& c=a.input;
  if(a.striped_chemistry() && s.chemistry && !s.pdf && !c.grid.source &&
     !c.reaction.pasr() && !c.thermal_moment && !a.drops)
    return restore<false,true>(a,src,false,reaction_sites(*s.chemistry),nullptr,check_jump);
  return restore<false>(a,src,false,{},nullptr,check_jump);
}
}  // namespace

Status restore_blocks(GasRun& a,const GasConserved* src,bool initial) {
  return restore<false>(a,src,initial,{});
}

Status restore_iterate(GasRun& a,bool thermal) {
  return restore<true>(a,a.blocks->stage.cells.data(),false,{},
                       thermal?a.blocks->projection.get():nullptr);
}

void exchange_block_states(GasRun& a) {
  auto& s=*a.blocks;
  const auto ns=a.input.gas.thermo().independent_species_count();
  metric::traces(a.comm,s.mesh.grid,s.mesh.join,ns,s.face.data(),s.work.trace);
}

void prepare_block_convection(GasRun& a) {
  auto& s=*a.blocks;
  s.work.convection.prepare(a.comm,s.mesh.grid,s.mesh.join,s.wet,s.face.data(),s.work.flux);
}

bool reconstruct_blocks(GasRun& a,bool transport) {
  auto& s=*a.blocks;
  const auto* tr=a.input.grid.transport;
  exchange_block_states(a);
  prepare_block_convection(a);
  return !transport || !tr || s.slopes.prepare(a.comm,s,*tr);
}

namespace {
// Probe actual compact normal speeds without accumulating flux, material
// history or a pressure impulse. The end states do not in general equal a
// DIRK level. Evaluate one trace per shared face even on a skew interface.
Status imex_faces(GasRun& a,BlockRates& rate,OpeningStep* local,OpeningStep* next,
                  bool* transport_eddy) {
  std::uint64_t tails{};
  auto& s=*a.blocks;
  const auto& b=s.mesh.grid;
  const auto& join=s.mesh.join;
  auto& v=*s.projection;
  const auto& gas=a.input.gas.thermo();
  const auto& zones=a.input.blocks->zones;
  const auto* tr=a.input.grid.transport;
  const bool les=tr && tr->les();
  if(!reconstruct_blocks(a,les)) return kInvalid;
  // Only this endpoint has just prepared the recovered carrier's gradients.
  if(transport_eddy) *transport_eddy=les && tr->turbulence.kind==TurbulenceKind::vreman;
  for(int p:s.wet) {
    v.p[p]=s.face[p].pressure_pa;
    v.velocity[p]={s.face[p].velocity,s.face[p].velocity};
  }
  const metric::ProjectionFaces model{s,zones,v.p.data(),v.grad.data(),v.velocity.data(),
      v.slopes,{v.y.data(),v.y.size()},gas,0.,nullptr,false,true};
  if(!metric::gradients(a.comm,b,join,v.work,v.p.data(),v.grad.data(),
                         [&](const metric::Panel& f){return model.boundary(f);},&v.axes))
    return kInvalid;
  std::fill(v.advective.begin(),v.advective.end(),metric::Signal{});
  std::fill(s.signals.begin(),s.signals.end(),metric::Signal{});
  auto face=[&](const metric::Panel& f,double* result) {
    const auto area=f.face.area;
    const double size=std::sqrt(metric::dot(area,area));
    const Real3 n{area.x/size,area.y/size,area.z/size};
    const auto& l=s.face[f.p];
    double un{},wave{};
    if(b.wet[f.q]) {
      const auto& r=s.face[f.q];
      const double t=metric::weight(b,f);
      if(!(t>=0. && t<=1.)) return false;
      // Same velocity as ProjectionFaces::physical, independent of h.
      const auto d=metric::difference(b.centre[f.q],b.centre[f.p]);
      const auto m=projection::metric({area,d,t},{l.density,v.grad[f.p]},
                                      {r.density,v.grad[f.q]},v.p[f.q]-v.p[f.p],0.);
      const double sound=(1.-t)*l.sound_speed+t*r.sound_speed;
      const double forecast=(1.-t)*metric::dot(l.velocity,n)+t*metric::dot(r.velocity,n);
      un=forecast-.5*m.jump/(m.density*sound);
      const double pf=model.trace(f,t);
      const auto bulk=imex::interior(l,r,n,v.p[f.p],v.p[f.q],pf,un);
      rate.guard=std::max(rate.guard,bulk);
      if(local && bulk!=0.) local->peak[OpeningStep::bulk]=1.;
      double c=std::max(l.sound_speed,r.sound_speed);
      auto& conv=s.work.convection;
      if(conv.width) {
        const auto pair=conv.pair(gas,b,f,s.face.data());
        const auto& hi=pair.left;
        const auto& hj=pair.right;
        const auto trace=imex::interior(hi,hj,n,hi.pressure_pa,hj.pressure_pa,pf,un);
        rate.guard=std::max(rate.guard,trace);
        if(local && trace!=0.) local->peak[OpeningStep::trace]=1.;
        c=std::max({c,hi.sound_speed,hj.sound_speed});
      }
      wave=std::abs(un)+c;
    } else {
      metric::ProjectionFlux out{};
      out.gas.species={v.y.data(),v.y.size()};
      if(!v.walls.exterior(model,f,n,size,out,tails,metric::WallSample::endpoint)) return false;
      un=out.normal_velocity;
      wave=out.speed;
      const auto z=s.ports.zone(f.p,f.side);
      const auto port=z>=0?s.ports.condition(zones,f.p,f.side):GasPort{};
      const auto edge=imex::boundary(l,n,z>=0?&port:nullptr,v.p[f.p],out.pressure,un);
      rate.guard=std::max(rate.guard,edge);
      if(local) local->face(f.p,n,l,z>=0?&port:nullptr,
                            z>=0?zones[z].response:OutletResponse::native,out,edge,gas,
                            l.pressure_pa,l.velocity,f.side);
      // A quiet endpoint must start quiet, even if an earlier stage
      // already established a direction. No writes to the active audit.
      if(next && z>=0) next->face(f.p,n,l,&port,zones[z].response,out,edge,gas,
                                  l.pressure_pa,l.velocity,f.side);
    }
    result[0]=size*wave;
    result[1]=size*std::abs(un);
    return result[0]>0. && std::isfinite(result[0]) && std::isfinite(result[1]);
  };
  auto add=[&](int cell,int side,double,const double* result) {
    const auto i=s.slot[cell];
    s.signals[i].add(side,result[0]);
    v.advective[i].add(side,result[1]);
  };
  if(!metric::sweep(a.comm,b,join,2,v.work,face,add)) return kInvalid;
  return {};
}

// Preserve the cell estimate in every method. IMEX additionally checks
// compact speeds at the initial, transported and post-source endpoints.
Status initial_rate(GasRun& a,BlockRates& estimate,OpeningStep* local,
                    BlockEndpoint* next=nullptr,bool* transport_eddy=nullptr) {
  auto& s=*a.blocks;
  const auto& b=s.mesh.grid;
  const auto* tr=a.input.grid.transport;
  const bool probe=a.input.pressure_window().imex;
  if(probe) {
    if(next && (!local || !local->audit || s.projection->opening_band.empty() ||
                s.projection->opening_band.size()!=next->opening.opening.size())) next=nullptr;
    const auto status=imex_faces(a,estimate,local,next?&next->opening:nullptr,transport_eddy);
    if(!status) return status;
    if(local && !local->opening.empty()) local->exchange(a.comm,b,s.mesh.join,s.projection->work);
  } else if(tr && tr->les() && !reconstruct_blocks(a)) return kInvalid;
  const double spatial=estimate.guard; // before the old-to-new pressure test
  Status ok;
  for(std::size_t i=0;i<s.wet.size();++i) {
    const auto p=s.wet[i];
    const auto& face=s.face[p];
    metric::Signal wave,flow;
    if(probe) {
      wave=s.signals[i];
      flow=s.projection->advective[i];
      const auto jump=imex::change(s.step_pressure[i],face.pressure_pa);
      estimate.guard=std::max(estimate.guard,jump);
      if(local && jump!=0.) local->peak[OpeningStep::jump]=1.;
    }
    for(int side=0;side<6;++side) {
      metric::Face f;
      if(!b.face(p,side,f)) {ok=kInvalid;break;}
      const auto n=f.area;
      const double speed=std::abs(metric::dot(n,face.velocity));
      wave.add(side,speed+face.sound_speed*std::sqrt(metric::dot(n,n)));
      if(a.trace || a.input.pressure_window().staged_waves()) flow.add(side,speed);
    }
    if(tr && !s.slopes.estimate(s,*tr,p,wave.diffusion)) {ok=kInvalid;break;}
    const double full=wave.rate(a.volumes[i]),transport=flow.rate(a.volumes[i]);
    const double diffusion=wave.diffusion/a.volumes[i];
    if(probe && !(diffusion>=0. && std::isfinite(full+diffusion) && std::isfinite(transport+diffusion))) {
      ok=kInvalid;
      break;
    }
    estimate.observe(full,transport,diffusion);
    if(next) {
      auto& x=next->opening.peak;
      x[OpeningStep::wave_excess]=std::max(x[OpeningStep::wave_excess],full-transport);
      if(s.projection->opening_band[p]) {
        x[OpeningStep::ring_wave]=std::max(x[OpeningStep::ring_wave],full);
        x[OpeningStep::ring_diffusion]=std::max(x[OpeningStep::ring_diffusion],diffusion);
      }
    }
    if(local) {
      if(!local->opening.empty()) {
        local->observe(b,p,full,diffusion);
        if(local->audit) {
          auto& extra=local->peak[OpeningStep::wave_excess];
          extra=std::max(extra,full-transport);
        }
      } else if(s.projection->opening_band[p])
        local->peak[OpeningStep::ring]=std::max(local->peak[OpeningStep::ring],full+diffusion);
    }
  }
  if(next) {
    next->rate=estimate;
    next->sampled=true;
    next->rate.guard=spatial;
    // The band is static and already exchanged. These four maxima are
    // purely spatial. Jump is zero against the next step's own pressure.
    for(auto k:{OpeningStep::ring,OpeningStep::bulk,OpeningStep::trace,OpeningStep::wall})
      next->opening.peak[k]=local->peak[k];
    const auto& band=s.projection->opening_band;
    std::copy(band.begin(),band.end(),next->opening.opening.begin());
  }
  return output_collective_status(a.comm,ok);
}

Status check_rate(GasRun& a,double dt,const char* phase,BlockEndpoint* next=nullptr,
                  bool* transport_eddy=nullptr,unsigned segment=0) {
  auto& s=*a.blocks;
  auto& r=a.step;
  const auto window=a.input.pressure_window();
  BlockRates end;
  const bool enlarged=s.projection && !s.projection->opening_band.empty();
  OpeningStep review;
  if(enlarged) review.audit=s.projection->passive;
  const auto status=initial_rate(a,end,enlarged?&review:nullptr,next,transport_eddy);
  if(!status) {
    if(window.imex && a.trace && !a.rank)
      std::fprintf(stdout,"GAS imex_check phase=%s guard=invalid accepted=0\n",phase);
    return status.code==StatusCode::mpi_failure?status:kReject;
  }
  double peaks[]{end.full,end.transport,end.wave,end.diffusion,end.guard,
                 review.peak[OpeningStep::ring],review.rejected()?1.:0.};
  if(MPI_Allreduce(MPI_IN_PLACE,peaks,enlarged?7:window.imex?5:4,MPI_DOUBLE,MPI_MAX,a.comm)!=MPI_SUCCESS)
    return kMpi;
  s.projected.wave=std::max(s.projected.wave,peaks[2]);
  s.projected.transport=std::max(s.projected.transport,peaks[1]);
  s.projected.diffusion=std::max(s.projected.diffusion,peaks[3]);
  s.projected.full=std::max(s.projected.full,peaks[0]);
  s.projected.guard=std::max(s.projected.guard,peaks[4]);
  r.peak_cfl=std::max(r.peak_cfl,dt*peaks[0]);
  const bool transport=PressureWindow::stable(dt,peaks[1]);
  const double cfl=a.input.control.cfl;
  auto* interval=s.projection?s.projection->interval:nullptr;
  if(review.audit && a.trace && !a.rank)
    std::fprintf(stdout,"GAS opening_audit phase=%s veto=%.0f ring_cfl=%.17g flow_cfl=%.17g full_cfl=%.17g\n",
                 phase,peaks[6],dt*peaks[5],dt*peaks[1],dt*peaks[0]);
  const bool denied=enlarged &&
      (peaks[6] || !OpeningStep::accepts(review.audit!=nullptr,dt*peaks[5],dt*peaks[1],cfl));
  bool wave;
  if(interval) {
    // This is the freshly restored conservative endpoint, NOT the last
    // pressure iterate. The opening, transport and jump tests use H.
    using G=IntervalGuard;
    const auto point=segment==1?G::v1:segment==2?G::v2:segment==3?G::v3:G::source;
    wave=!denied && transport && enlarged && review.audit && !r.halvings &&
         !s.projection->replaying && s.projected.guard==imex::unclassified &&
         r.peak_cfl<=G::envelope && dt*s.projected.transport<=cfl &&
         interval->audit(point,dt*peaks[0],dt*peaks[1],dt*peaks[5],peaks[4],peaks[6]!=0.) &&
         interval->close(point);
    if(segment && a.trace && !a.rank)
      std::fprintf(stdout,"GAS imex_segment level=%u accepted=%d dt_s=%.17g h_s=%.17g full_cfl=%.17g\n",
                   segment,int(wave),dt/3.,dt/6.,dt*peaks[0]/3.);
  } else wave=window.wave_ok(r.peak_cfl,s.projected.guard);
  if(denied) {
    if(a.trace && !a.rank)
      std::fprintf(stdout,"GAS opening_retry phase=%s veto=%.0f ring_cfl=%.17g\n",
                   phase,peaks[6],dt*peaks[5]);
    return kReject;
  }
  if(window.imex && a.trace && !a.rank)
    std::fprintf(stdout,"GAS imex_check phase=%s guard=%s cumulative=%s "
                 "wave_ok=%d transport_ok=%d full_cfl=%.17g transport_cfl=%.17g peak_cfl=%.17g\n",
                 phase,imex::reason(peaks[4]),imex::reason(s.projected.guard),
                 int(wave),int(transport),dt*peaks[0],dt*peaks[1],r.peak_cfl);
  return wave && transport?Status{}:kReject;
}

Status derivative(GasRun& a,GasStage clock,unsigned stage) {
  const auto& c=a.input;
  auto& s=*a.blocks;
  auto& report=a.step;
  const auto width=report.boundary_change.size();
  const auto& b=s.mesh.grid;
  const auto& zones=c.blocks->zones;
  std::fill(s.rates.begin(),s.rates.end(),0.);
  std::fill(s.signals.begin(),s.signals.end(),metric::Signal{});
  auto* tr=c.grid.transport;
  if(tr) tr->stage={};
  // The accepted step-start gradients are still valid until the first
  // reaction or conservative update. Other stages always reconstruct.
  if((stage || report.halvings || c.grid.reaction || !tr || !tr->les()) && !reconstruct_blocks(a)) return kReject;
  auto complete=[&](const metric::Panel& f,Real3 n,const GasFace& cell,
                    GasFlux& flux,std::uint64_t& tails,double& diffusion) {
    const double area=std::sqrt(metric::dot(f.face.area,f.face.area));
    if(b.wet[f.q]) {
      if(!tr) return false;
      if(s.pdf) {
        const auto& other=s.face[f.q];
        double l=std::max(flux.mass,0.),r=std::min(flux.mass,0.);
        if(flux.fallback!=GasFallback::none) {
          const auto flow=hybrid::decompose(cell,other,metric::dot(n,cell.velocity),
                                            metric::dot(n,other.velocity),flux,true);
          l=flow.left;
          r=flow.right;
        }
        if(!s.pdf->record(s.slot[f.p],f.side,area,flux.mass,l,r)) return false;
      }
      if(tr->track_energy) tr->power(area,cell,s.face[f.q],n,0,flux);
      return s.slopes.interior(s,c.gas,*tr,f,flux,diffusion);
    }
    const int z=s.ports.zone(f.p,f.side);
    auto origin=PortMaterial::interior;
    const bool transonic=z>=0 && zones[z].response==OutletResponse::transonic;
    if(z<0) {
      if(!wall_flux(&c.gas.thermo(),cell,n,flux,tails)) return false;
      if(tr && !s.slopes.wall(s,*tr,f,n,flux,diffusion)) return false;
    } else {
      const auto port=s.ports.condition(zones,f.p,f.side);
      if(transonic) {
        metric::OutletTrace result;
        if(!metric::outlet_trace(c.gas.thermo(),port,n,cell,flux,result)) return false;
        result.record(s.exits);
        if(s.pdf && !s.pdf->record(s.slot[f.p],f.side,area,flux.mass,result.left,result.right))
          return false;
      } else if(zones[z].response==OutletResponse::characteristic) {
        // Match both gases at this stage. The trace is the physical flux
        // state, not a ghost state for a second boundary Riemann solve.
        metric::AcousticTrace wave;
        if(!metric::acoustic_trace(c.gas.thermo(),n,cell,port.reference,wave)) return false;
        wave.transport(n,flux);
        const double ui=metric::dot(cell.velocity,n);
        flux.left_speed=std::min(ui-cell.sound_speed,wave.speed-wave.state.sound_speed);
        flux.right_speed=std::max(ui+cell.sound_speed,wave.speed+wave.state.sound_speed);
      } else if(zones[z].response==OutletResponse::isentropic) {
        double derivative{};
        if(!metric::isentropic_outlet(c.gas.thermo(),port,n,cell,cell.velocity,cell.pressure_pa,
                                      flux,derivative)) return false;
      } else if(!oriented_port(c.gas,port,n,cell,flux,c.control,clock.time_s,false,&origin)) return false;
    }
    if(s.pdf && !transonic) {
      double left=std::max(0.,flux.mass);
      if(origin==PortMaterial::split && flux.fallback!=GasFallback::none &&
         flux.left_speed<0. && flux.right_speed>0.) {
        const double a=flux.right_speed/(flux.right_speed-flux.left_speed);
        left=a*(metric::dot(cell.velocity,n)-flux.left_speed)*cell.density;
      }
      if(!s.pdf->record(s.slot[f.p],f.side,area,flux.mass,left,flux.mass-left)) return false;
    }
    if(tr && tr->track_energy) tr->power(area,cell,cell,n,1,flux);
    block_inward(report,6+s.ports.ledger(f.p,f.side),flux,area,clock.quadrature);
    return true;
  };
  auto add=[&](int p,int side,double sign,const double* flux) {
    const auto i=s.slot[p];
    auto* rate=s.rates.data()+width*i;
    for(std::size_t k=0;k<width;++k) rate[k]-=sign*flux[k];
    s.signals[i].add(side,flux[width]);
    if(tr) s.signals[i].diffusion+=flux[width+1];
  };
  if(!metric::gas_faces(a.comm,b,s.mesh.join,c.gas,gas_wave(c.control,false,false),
                        s.face.data(),s.work,tr!=nullptr,complete,add)) return kReject;
  if(s.pdf) s.pdf->integrate(clock.quadrature);
  if(tr) tr->integrate(clock.dt*clock.quadrature,report.diffusion);
  report.wall_tails+=s.work.extensions;
  report.downgraded_faces+=s.work.reduced;
  report.shared_faces+=s.work.shared;
  report.shared_downgrades+=s.work.shared_reduced;
  double peak{};
  auto& d=report.diffusion;
  for(std::size_t i=0;i<s.wet.size();++i) {
    const double wave=s.signals[i].rate(a.volumes[i]);
    const double diffusion=s.signals[i].diffusion/a.volumes[i];
    peak=std::max(peak,wave+diffusion);
    if(wave+diffusion>d.wave_rate+d.diffusion_rate) {
      d.wave_rate=wave;
      d.diffusion_rate=diffusion;
      const int p=s.wet[i];
      const int x=p%b.stride[1]-1,y=(p/b.stride[1])%(b.n[1]+2)-1,z=p/b.stride[2]-1;
      d.cell=x+b.n[0]*(y+b.n[1]*z);
      d.stage=stage+1;
    }
    auto* rate=s.rates.data()+i*width;
    const double inv=1./a.volumes[i];
    for(std::size_t k=0;k<width;++k) rate[k]*=inv;
  }
  if(MPI_Allreduce(MPI_IN_PLACE,&peak,1,MPI_DOUBLE,MPI_MAX,a.comm)!=MPI_SUCCESS) return kMpi;
  report.peak_cfl=std::max(report.peak_cfl,clock.dt*peak);
  return report.peak_cfl<=1.?Status{}:kReject;
}

Status local_reaction(GasRun& a,const GasConserved* from,GasBuffer& into,double dt,unsigned half) {
  const auto& c=a.input;
  if(a.blocks->pdf && !a.striped_chemistry()) return a.blocks->pdf->react(a,from,into,dt,half);
  Span<const double> eddy{};
  if(c.reaction.pasr() && c.grid.transport->les()) {
    auto& s=*a.blocks;
    // Only the first attempt has fresh accepted velocity gradients from initial_rate.
    if((from!=a.states.data() || a.step.halvings) &&
       !s.slopes.mixing(a.comm,s,*c.grid.transport,from)) return kReject;
    eddy={s.slopes.eddy.data(),s.wet.size()};
  }
  if(a.striped_chemistry()) return distribute_reaction(a,from,into,dt,eddy,half);
  const auto result=c.grid.reaction->integrate(c.gas,c.grid,from,into.cells.data(),
                                             a.states.size(),dt,a.step,
                                             {a.volumes.data(),a.volumes.size()},eddy);
  if(a.trace) a.blocks->cost.chemistry[half].observe(*c.grid.reaction);
  if(a.trace && result) a.blocks->cost.hits+=c.grid.reaction->reused_intervals();
  return result;
}

Status react(GasRun& a,const GasConserved* from,GasBuffer& into,double dt,unsigned half) {
  // Temperature screening needs precisely this input, including any
  // interphase transfer. A retry still has the previous trial's traces.
  if(a.striped_chemistry() && (half?a.input.grid.source!=nullptr:a.step.halvings!=0)) {
    const auto ready=restore_blocks(a,from);
    if(!ready) return ready;
  }
  if(!a.trace) return output_collective_status(a.comm,local_reaction(a,from,into,dt,half));
  const auto begin=MPI_Wtime();
  auto& cost=a.blocks->cost;
  const auto before=a.step.reaction;
  const auto hits=cost.hits;
  const auto local=local_reaction(a,from,into,dt,half);
  const auto ready=MPI_Wtime();
  const auto status=output_collective_status(a.comm,local);
  auto& sample=cost.chemistry[half];
  sample.local+=ready-begin;
  sample.sync+=MPI_Wtime()-ready;
  sample.add(before,a.step.reaction);
  sample.hits+=cost.hits-hits;
  return status;
}

// Until the collective last recovery succeeds, states and densities still
// own the last accepted solution. All explicit stages or pressure sweeps
// use a separate trial. A failed stage discards both chemistry halves.
Status attempt(GasRun& a,double dt,const BlockRates& estimate,BlockEndpoint* next=nullptr,
               bool check_spray=false) {
  auto& s=*a.blocks;
  auto& r=a.step;
  const auto& c=a.input;
  const auto w=a.ledger.boundary.size();
  s.work.convection.counts={};
  s.exits={};
  const auto window=c.pressure_window();
  s.projected=window.imex?estimate:BlockRates{};
  r.peak_cfl=estimate.full*dt;
  r.linear={};
  r.reaction={};
  r.diffusion={};
  r.wall_tails=0;
  r.production.assign(a.ledger.production.size(),0.);
  r.boundary_change.assign(w,0.);
  r.ports.assign(c.grid.port_count,{});
  r.port_exchange.resize(c.grid.port_count,w-5);
  r.port_exchange.clear();

  if(s.pdf) s.pdf->reset(a);
  const auto* base=a.states.data();
  if(c.grid.reaction) {
    auto status=react(a,base,s.split,.5*dt,0);
    if(!status) {
      if(status.code==StatusCode::rejected_step) ++r.rejected_first;
      return status;
    }
    base=s.split.cells.data();
  }
  if(c.grid.reaction || r.halvings) {
    const bool check_jump=window.imex && (!s.projection->opening_band.empty() ||
                                         !window.wave_ok(r.peak_cfl,imex::pressure));
    const auto status=c.grid.reaction?restore_reaction(a,base,check_jump):restore_blocks(a,base);
    if(status.code==kReactionWave.code && status.detail==kReactionWave.detail) {
      s.projected.guard=std::max(s.projected.guard,imex::pressure);
      if(a.trace && !a.rank)
        std::fprintf(stdout,"GAS imex_check phase=first_reaction guard=pressure "
                     "accepted=0 initial_cfl=%.17g\n",r.peak_cfl);
      return kReject;
    }
    if(!status) return status;
  }
  const auto* current=base;
  bool transport_eddy=false;
  if(s.projection) {
    if(!reconstruct_blocks(a)) return kReject;
    auto status=project_blocks(a,base,dt);
    if(!status) return status;
    current=s.stage.cells.data();
    status=restore_blocks(a,current);
    if(!status) return status;
    if(window.imex) {
      // A failed endpoint returns before transport. Never carry this
      // evidence to another attempt, replay or source-modified state.
      const bool reuse=s.pdf && !r.halvings && !s.projection->replaying;
      status=check_rate(a,dt,"transport",nullptr,reuse?&transport_eddy:nullptr,
                        s.projection->interval?3U:0U);
      if(!status) return status;
    }
  } else for(unsigned stage=0;stage<3;++stage) {
    const auto clock=gas_stage(stage,c.control.time_s,dt);
    auto status=derivative(a,clock,stage);
    if(!status) return status;
    for(std::size_t i=0;i<a.states.size();++i)
      update_gas(base[i],current[i],s.rates.data()+w*i,clock,s.stage.cells[i]);
    current=s.stage.cells.data();
    status=restore_blocks(a,current);
    if(!status) return status;
  }
  // Both projection and RK finish in stage with the same restored cell gas.
  // The second reaction is still allowed to reject the entire transaction.
  if(s.pdf) {
    const auto status=s.pdf->transport(a,dt,transport_eddy);
    if(!status) return status;
  }
  GasSourceTrial source(c.grid.source);
  r.vapor_mass_kg=0.;
  if(c.grid.source) {
    auto status=c.grid.source->prepare({s.face.data(),s.face.size()},
                                     {s.stage.cells.data(),s.stage.cells.size()},dt,r);
    if(!status) return status;
    if(s.pdf || check_spray) {
      // The film saw the transported carrier. Mixing and the next reaction
      // see its updated composition, temperature, pressure and eddy viscosity.
      status=restore_blocks(a,current);
      if(!status) return status;
      if(check_spray) {
        // Probe the actual gas trial, before mixing can hide a transfer peak.
        // Keep the post-reaction check and never cache this intermediate state.
        const double tick=a.trace?MPI_Wtime():0.;
        status=check_rate(a,dt,"spray");
        if(a.trace && !a.rank)
          std::fprintf(stdout,"GAS spray_probe accepted=%d rank0_s=%.9g\n",
                       int(bool(status)),MPI_Wtime()-tick);
        if(!status) return status;
      }
      if(s.pdf && !s.slopes.mixing(a.comm,s,*c.grid.transport,current)) return kReject;
    }
  }
  if(s.pdf) {
    const auto status=output_collective_status(a.comm,s.pdf->mix(a,dt));
    if(!status) return status;
  }
  auto* final=&s.stage;
  if(c.grid.reaction) {
    auto status=react(a,current,s.split,.5*dt,1);
    if(!status) {
      if(status.code==StatusCode::rejected_step) ++r.rejected_second;
      return status;
    }
    final=&s.split;
    status=restore_reaction(a,final->cells.data());
    if(!status) return status;
  }
  if(s.pdf) {
    const auto status=output_collective_status(a.comm,
        s.pdf->check(a,final->cells.data(),s.pdf->trial.data()));
    if(!status) return status;
  }
  // Port pressure and the committed trial sources can change the
  // fastest cell. Check the end state before committing either phase.
  if(window.staged_waves() && (!window.imex || c.grid.source || c.grid.reaction)) {
    if(c.grid.source && !c.grid.reaction) {
      const auto status=restore_blocks(a,final->cells.data());
      if(!status) return status;
    }
    const auto status=check_rate(a,dt,"source",next);
    if(!status) return status;
  }
  if(s.projection && s.projection->interval && !s.projection->interval->complete()) return kReject;
  for(std::size_t i=6;i<r.ports.size();++i) {
    const auto* flux=r.port_exchange.row(i);
    for(std::size_t k=0;k<w;++k) r.boundary_change[k]+=dt*flux[k];
  }
  const bool track=c.grid.transport && c.grid.transport->track_energy;
  long double start{},end{};
  for(std::size_t i=0;i<a.states.size();++i) {
    if(track) {
      const auto kinetic=[](const GasConserved& u) {
        return .5*metric::dot(u.momentum_density,u.momentum_density)/u.density;
      };
      start+=a.volumes[i]*kinetic(a.states[i]);
      end+=a.volumes[i]*kinetic(final->cells[i]);
    }
    const double dr=(final->cells[i].density-a.states[i].density)/dt;
    r.mass_residual+=a.volumes[i]*dr*dr;
    r.fluid_volume+=a.volumes[i];
  }
  r.diffusion.kinetic.initial=double(start);
  r.diffusion.kinetic.final=double(end);
  if(a.trace && c.blocks->linear) {
    std::array<unsigned long long,6> counts{};
    if(MPI_Reduce(s.work.convection.counts.data(),counts.data(),int(counts.size()),
                  MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,a.comm)!=MPI_SUCCESS) return kMpi;
    if(!a.rank) std::fprintf(stdout,
      "GAS reconstruction wet_faces=%llu first_order=%llu contracted=%llu "
      "shared=%llu shared_first=%llu star_fallback=%llu\n",
      counts[0],counts[1],counts[2],counts[3],counts[4],counts[5]);
  }
  if(a.trace && std::any_of(c.blocks->zones.begin(),c.blocks->zones.end(),[](const auto& z) {
       return z.response==OutletResponse::transonic;
     })) {
    decltype(s.exits) hits{};
    if(MPI_Reduce(s.exits.data(),hits.data(),int(hits.size()),
                  MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,a.comm)!=MPI_SUCCESS) return kMpi;
    if(!a.rank) std::fprintf(stdout,
      "GAS outlet_faces imposed=%llu choked=%llu outgoing=%llu exterior=%llu\n",
      hits[0],hits[1],hits[2],hits[3]);
  }
  final->commit(a);
  if(s.pdf) s.pdf->trial.swap(a.samples);
  source.commit();
  r.dt=dt;
  return {};
}
}  // namespace

// The caller has restored V_i and sealed the corresponding flow ledger.
// Only V3 at the usual transport endpoint may supply the PDF eddy state.
Status check_segment(GasRun& a,double dt,unsigned level) {
  if((level!=1 && level!=2) || !a.blocks->projection || !a.blocks->projection->interval)
    return kReject;
  return check_rate(a,dt,level==1?"segment1":"segment2",nullptr,nullptr,level);
}

Status trace_blocks(const GasRun& a,std::uint64_t step,std::uint64_t elapsed_ns) {
  const auto& cost=a.blocks->cost;
  std::array<double,33> row{double(elapsed_ns),double(a.states.size()),cost.prepare,
                             cost.full,cost.inner,cost.trial,cost.linear};
  for(unsigned i=0;i<2;++i) {
    const auto& v=cost.chemistry[i];
    const double metrics[]{v.local,v.sync,double(v.active),double(v.below),
                             double(v.calls),double(v.equal),double(v.hits)};
    std::copy_n(metrics,7,row.data()+7+7*i);
    const auto w=v.progress;
    const double counts[]{double(w.checked),double(w.accepted),double(w.retried),double(w.extra_rhs)};
    std::copy_n(counts,4,row.data()+25+4*i);
  }
  row[21]=double(cost.eos_checked);
  row[22]=double(cost.eos_reused);
  row[23]=double(cost.thermal_guesses);
  row[24]=double(cost.thermal_fallbacks);
  const bool report_thermal=a.input.pressure_window().imex;
  const bool report_progress=a.input.reaction.progress();
  const int width=report_progress?int(row.size()):(report_thermal?25:23);
  std::vector<double> all;
  const auto status=output_collective_stage(a.comm,[&]() -> Status {
    if(!a.rank) all.resize(std::size_t(width)*a.size);
    return {};
  });
  if(!status) return status;
  if(MPI_Gather(row.data(),width,MPI_DOUBLE,all.data(),width,MPI_DOUBLE,0,a.comm)!=MPI_SUCCESS)
    return kMpi;
  if(!a.rank) for(int r=0;r<a.size;++r) {
    const auto* p=all.data()+r*width;
    std::fprintf(stdout,"GAS block_work step=%llu rank=%d advance_ns=%.0f wet=%.0f "
                 "prepare_s=%.9g full_s=%.9g inner_s=%.9g trial_s=%.9g linear_s=%.9g",
                 static_cast<unsigned long long>(step),r,p[0],p[1],p[2],p[3],p[4],p[5],p[6]);
    for(unsigned i=0;i<2;++i) {
      const auto* v=p+7+7*i;
      std::fprintf(stdout," chem%u_s=%.9g sync%u_s=%.9g active%u=%.0f below%u=%.0f "
                   "rhs%u=%.0f equal%u=%.0f hits%u=%.0f",
                   i,v[0],i,v[1],i,v[2],i,v[3],i,v[4],i,v[5],i,v[6]);
    }
    if(staged(a.input.blocks->time))
      std::fprintf(stdout," eos_checked=%.0f eos_reused=%.0f",p[21],p[22]);
    if(report_thermal)
      std::fprintf(stdout," thermal_guesses=%.0f thermal_fallbacks=%.0f",p[23],p[24]);
    if(report_progress) for(unsigned i=0;i<2;++i) {
      const auto* v=p+25+4*i;
      std::fprintf(stdout," progress_checked%u=%.0f progress_accepted%u=%.0f "
                   "progress_retry%u=%.0f progress_extra_rhs%u=%.0f",
                   i,v[0],i,v[1],i,v[2],i,v[3]);
    }
    std::fputc('\n',stdout);
  }
  return {};
}

Status advance_blocks(GasRun& a,double ceiling,std::uint64_t next_step) {
  a.step={};
  auto saved=std::move(a.blocks->endpoint);
  if(a.trace) a.blocks->cost={};
  auto* pdf=a.blocks->pdf.get();
  if(pdf && !pdf->work.draw(a.input.block_pdf,a.comm,a.rank,next_step)) return kMpi;
  BlockRates rate;
  auto status=restore_blocks(a,a.states.data(),true);
  if(!status) return status;
  const auto& control=a.input.control;
  const auto window=a.input.pressure_window();
  const bool reusable=static_probe(a.input);
  int hit=reusable && next_step>1 && saved && saved->step==next_step-1 &&
          saved->time==control.time_s;
  // The ordinary probe exchanges halo data. Never skip it on a subset
  // of the ranks, even if one descriptor could not be allocated.
  if(reusable && next_step>1 &&
     MPI_Allreduce(MPI_IN_PLACE,&hit,1,MPI_INT,MPI_MIN,a.comm)!=MPI_SUCCESS) return kMpi;
  if(!hit) saved.reset();
  OpeningStep fresh;
  OpeningAudit directions;
  auto& opening=saved?saved->opening:fresh;
  auto& audit=saved?saved->audit:directions;
  auto* local=a.input.blocks->local_opening_step?&opening:nullptr;
  if(local && !window.imex) return kInvalid;
  if(window.imex) {
    if(window.hybrid || !a.blocks->projection) return kInvalid;
    status=output_collective_stage(a.comm,[&]() -> Status {
      auto& s=*a.blocks;
      s.step_pressure.resize(s.wet.size());
      if(local && !saved) {
        local->opening.resize(s.face.size());
        if(a.input.blocks->passive_opening_step && !a.input.grid.source && !a.input.drops) {
          audit.init(s.face.size(),a.input.gas);
          local->audit=&audit;
        }
      }
      for(std::size_t i=0;i<s.wet.size();++i) s.step_pressure[i]=s.face[s.wet[i]].pressure_pa;
      return {};
    });
    if(!status) return status;
  }
  if(saved) rate=saved->rate;
  else {
    status=initial_rate(a,rate,local);
    if(!status) return status;
  }
  if(reusable && a.trace && !a.rank)
    std::fprintf(stdout,"GAS endpoint_probe step=%llu hit=%d\n",
                 static_cast<unsigned long long>(next_step),hit);
  const bool resolved=window.staged_waves();
  double peak[5+OpeningStep::count]{rate.full,rate.transport,rate.wave,rate.diffusion,rate.guard};
  if(local) std::copy_n(local->peak,OpeningStep::count,peak+5);
  const int width=local?5+(local->audit?OpeningStep::count:OpeningStep::passive_veto):
                  window.imex?5:(a.trace || resolved)?4:1;
  if(MPI_Allreduce(MPI_IN_PLACE,peak,width,MPI_DOUBLE,MPI_MAX,a.comm)!=MPI_SUCCESS) return kMpi;
  rate={peak[0],peak[1],peak[2],peak[3],peak[4]};
  if(!(rate.full>0.) || !std::isfinite(rate.full) || !std::isfinite(rate.guard)) return kInvalid;
  // A resting inviscid gas may have no finite transport time scale.
  // Never infer an unlimited step from roundoff in the face velocity.
  const bool resting=window.imex && ceiling==std::numeric_limits<double>::max() &&
      !window.frequency_hz && rate.transport<=std::sqrt(std::numeric_limits<double>::epsilon())*rate.full;
  if(resting) rate.guard=std::max(rate.guard,imex::unclassified);
  const double original=window.wave_step(control.cfl,rate.full,rate.guard);
  double stage_limit=original;
  // A carrier-only check does not qualify the mass-inlet supply path.
  if(local && peak[5+OpeningStep::supply] && a.input.grid.source && a.input.grid.reaction)
    peak[5+OpeningStep::unsupported]=1.;
  if(local) stage_limit=OpeningStep::bound(peak+5,rate,control.cfl,stage_limit,resting,a.trace && !a.rank);
  const double ordinary=stage_limit;
  // Bound the same initial W+D by separating either D or T+D from
  // the rest. W-T is a difference of signal estimates, not a new sound
  // speed. Every later residual still checks the actual combined rate.
  const double excess=peak[5+OpeningStep::wave_excess];
  const double full_bound=std::max(rate.wave+rate.diffusion,excess+rate.transport);
  if(local && local->audit && stage_limit>original && peak[5+OpeningStep::supply] &&
     !peak[5+OpeningStep::passive_veto]) {
    const auto band=peak[5+OpeningStep::ring_wave]+peak[5+OpeningStep::ring_diffusion];
    const double bound=std::min(1./full_bound,
                                 std::min(.42,control.cfl)/(ark::gamma_ark*band));
    stage_limit=std::max(ordinary,std::nextafter(bound,0.));
  }
  IntervalGuard interval;
  bool segmented=false;
  const auto& plan=*a.input.blocks;
  if(plan.segmented && reusable && plan.nested && plan.linear && plan.acoustic_wall && local && local->audit &&
     !resting && ordinary>original && a.input.grid.transport &&
     !a.input.grid.transport->mixture_diffusion() && full_bound>0.) {
    const auto* x=peak+5;
    const double proposal=IntervalGuard::proposal(window,rate,x,control.cfl,ceiling);
    if(proposal>0. && interval.begin(window,rate,x,control.cfl,ceiling,proposal)) {
      stage_limit=proposal;
      segmented=true;
    }
  }
  if(local && local->audit && a.trace && !a.rank)
    std::fprintf(stdout,"GAS opening_audit phase=initial veto=%.0f ordinary_s=%.17g stage_s=%.17g "
                 "wave_excess_hz=%.17g full_bound_hz=%.17g\n",
                 peak[5+OpeningStep::passive_veto],ordinary,stage_limit,excess,full_bound);
  double dt=window.step(std::min(ceiling,stage_limit),resolved?rate.transport:0.,control.cfl);
  const char* cause=dt==ceiling?"time":dt==window.interval()?"frequency":
                    dt==stage_limit?(segmented?"segment":window.imex?"strong_wave":resolved?"stage_wave":"wave_diffusion"):"transport";
  if(window.imex && a.trace && !a.rank)
    std::fprintf(stdout,"GAS imex_check phase=initial guard=%s control=%s dt_s=%.17g "
                 "full_cfl=%.17g transport_cfl=%.17g\n",
                 imex::reason(rate.guard),cause,dt,dt*rate.full,dt*rate.transport);
  for(unsigned pass=0;pass<=control.max_halvings && dt>0.;++pass,dt*=.5) {
    a.step.halvings=pass;
    const bool first_interval=segmented && !pass;
    if(first_interval || (local && peak[5+OpeningStep::supply] && dt>original)) {
      // This condition is global. Keep the exchanged mask through all
      // replays and both chemistry halves, then return it before retry.
      auto& band=a.blocks->projection->opening_band;
      struct ReturnBand {
        std::vector<unsigned char>& cells;
        std::vector<unsigned char>& saved;
        OpeningAudit*& audit;
        IntervalGuard*& trial;
        ~ReturnBand() { cells.swap(saved); audit=nullptr; trial=nullptr; }
      } restore{band,opening.opening,a.blocks->projection->passive,a.blocks->projection->interval};
      // All later attempts restart at the accepted gas using the GKC
      // table and its original gates, with this macro time halved.
      if(first_interval) restore.trial=&interval;
      if(first_interval || dt>ordinary) {
        audit.reset();
        a.blocks->projection->passive=&audit;
      }
      band.swap(opening.opening);
      auto next=(reusable && !pass && restore.audit)?next_probe(a):nullptr;
      status=attempt(a,dt,rate,next.get());
      if(status && next && next->sampled && !a.blocks->projection->replaying) {
        next->step=next_step;
        next->time=control.time_s+dt;
        a.blocks->endpoint=std::move(next);
      }
    } else {
      // Use only global selectors, even on ranks without parcels. A retry
      // below the original wave limit follows the ordinary source path.
      const auto& c=a.input;
      const bool check_spray=local && !peak[5+OpeningStep::supply] && dt>original &&
          window.imex && !window.hybrid && !c.blocks->passive_opening_step &&
          c.drops && c.grid.source && c.grid.reaction;
      status=attempt(a,dt,rate,nullptr,check_spray);
    }
    if(window.imex && a.trace && !a.rank && status.code==StatusCode::rejected_step)
      std::fprintf(stdout,"GAS imex_retry pass=%u dt_s=%.17g guard=%s "
                   "peak_cfl=%.17g transport_cfl=%.17g\n",
                   pass,dt,imex::reason(a.blocks->projected.guard),
                   a.step.peak_cfl,dt*a.blocks->projected.transport);
    if(status && a.trace && !a.rank) {
      const auto& s=*a.blocks;
      std::fprintf(stdout,"GAS block_limit control=%s cap_s=%.17g full_s=%.17g "
                   "full_hz=%.17g wave_hz=%.17g transport_hz=%.17g diffusion_hz=%.17g "
                   "accepted_s=%.17g retries=%u",pass?"retry":cause,
                   ceiling,control.cfl/rate.full,rate.full,rate.wave,rate.transport,rate.diffusion,dt,pass);
      if(window.hybrid && window.frequency_hz>0.)
        std::fprintf(stdout," frequency_s=%.17g",window.interval());
      if(window.imex) {
        std::fprintf(stdout," imex=1 initial_guard=%s guard=%s stage_cfl=%.17g",
                     imex::reason(rate.guard),imex::reason(s.projected.guard),
                     first_interval?a.step.peak_cfl/6.:ark::gamma_ark*a.step.peak_cfl);
        if(plan.segmented) std::fprintf(stdout," table=%s legacy_diag_cfl=%.17g",
                     first_interval?"segmented":"gkc",ark::gamma_ark*a.step.peak_cfl);
        if(window.frequency_hz>0.) std::fprintf(stdout," frequency_s=%.17g",window.interval());
        if(rate.guard) std::fprintf(stdout," wave_limit_s=%.17g",stage_limit);
        if(rate.transport>0.) std::fprintf(stdout," transport_s=%.17g",control.cfl/rate.transport);
      } else if(resolved) std::fprintf(stdout,
        " frequency_s=%.17g stage_limit_s=%.17g stage_cfl=%.17g",
        window.interval(),stage_limit,ark::gamma_ark*a.step.peak_cfl);
      if(s.projection) std::fprintf(stdout,
        " trial_transport_cfl=%.17g trial_wave_cfl=%.17g trial_diffusion_cfl=%.17g"
        " eos=%.17g predictor=%.17g continuity_kg_s=%.17g",
        dt*s.projected.transport,dt*s.projected.wave,dt*s.projected.diffusion,
        a.step.pressure_error,a.step.predictor_error,a.step.continuity_kg_s);
      std::fputc('\n',stdout);
    }
    if(status.code!=StatusCode::rejected_step) return status;
  }
  return kReject;
}
}  // namespace hundun::detail
