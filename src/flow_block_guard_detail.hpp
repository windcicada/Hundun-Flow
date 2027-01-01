// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "flow_block_flux_detail.hpp"
#include "flow_block_tangent_detail.hpp"
#include "flow_pressure_stage_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <limits>
#include <vector>

namespace hundun::detail {

// Opt-in acoustic check, owned by a single step. It never classifies the
// physical flux, change a donor, or grant a step on its own.
struct OpeningAudit {
  OpeningAudit()=default;
  OpeningAudit(const OpeningAudit&)=delete;
  OpeningAudit& operator=(const OpeningAudit&)=delete;

  // Called inside the collective allocation block before the first sweep.
  void init(std::size_t sites,const SupersonicGas& gas) {
    sides.assign(sites,0);
    changed=false;
    table=GasCaloric::export_table(gas,polynomials);
  }

  // A base-six digit per oriented face fits in 16 bits per cell. Zero
  // means unseen, 1 quiet, 2/3 initial out/in, 4/5 out/in after quiet.
  // A quiet stage cannot hide a reversal between two resolved stages.
  bool direction(int p,int side,bool initial,double un,double noise) noexcept {
    if(p<0 || std::size_t(p)>=sides.size() || side<0 || side>=6 ||
       !(noise>=0. && std::isfinite(noise) && std::isfinite(un))) return false;
    constexpr unsigned unit[]{1,6,36,216,1296,7776};
    const unsigned scale=unit[side];
    auto& mark=sides[p];
    const unsigned before=(mark/scale)%6;
    const unsigned now=std::abs(un)<=noise?1:un>0.?2:3;
    if(initial) {
      if(before) return false;
      mark=std::uint16_t(mark+now*scale);
      return true;
    }
    if(!before) return false;
    if(now==1) return true;
    if(before!=1) return before==now || before==now+2;
    mark=std::uint16_t(mark+(now+1)*scale);
    changed=true;
    return true;
  }

  // Before an attempt or a synchronized lower-order replay, keep only
  // directions already resolved at the accepted step start.
  void reset() noexcept {
    if(!changed) return;
    for(auto& mark:sides) if(mark)
      for(unsigned scale=1;scale<46656;scale*=6) {
        const unsigned code=(mark/scale)%6;
        if(code>=4) mark=std::uint16_t(mark-(code-1)*scale);
      }
    changed=false;
  }

  // Frozen acoustic work for incident perturbations x=dp, y=du_n:
  // x*du_b+y*dp_b-x*y >= 0. At fixed exterior, dp_b=(r*x+Z*y)/(1+k*Z)
  // and du_b=k*dp_b. Only the acoustic tangent is tested, not the mass
  // derivative of the pressure row or the stability of the full operator.
  static bool passive(double r,double kz) noexcept {
    const double bound=4.*r*kz;
    return r>0. && kz>0. && std::isfinite(bound) && (r-1.)*(r-1.)<=bound;
  }

  using Path=point::Isentrope<ThermodynamicsPlan>;
  static bool wave(const GasFace& q,double pb,const Path& left,const Path& right) noexcept {
    const double zl=pb*left.sound/(left.r*left.temperature);
    const double zr=pb*right.sound/(right.r*right.temperature);
    // The iterated pressure anchor freezes T,Y. A physical acoustic
    // perturbation instead freezes entropy,Y along the incident path.
    return passive(pb/q.pressure_pa,zl/zr) && passive(zl/(q.density*q.sound_speed),zl/zr);
  }

  bool supply(const ThermodynamicsPlan& gas,const GasFace& q,double ui,
              const GasPort& port,double pb) const noexcept {
    const auto& ref=port.reference;
    const double ub=-port.mass_flux_kg_m2_s*(ref.pressure_pa/ref.density)/pb;
    const double c=q.sound_speed,rho=q.density,kz=(-ub/pb)*rho*c;
    if(!passive(1.,kz)) return false; // frozen incident impedance
    // Along ds=dY=du=0 use d(rho)=dp/c^2 and d(E/V)=H*d(rho).
    // Use the actual heat-capacity slope in dZ=c*d(rho)+rho*dc.
    const double dr=1./(c*c);
    const auto u=q.velocity;
    const Real3 dm{dr*u.x,dr*u.y,dr*u.z};
    const double de=dr*((q.energy_density+q.pressure_pa)/rho);
    double dp{},dc{};
    Real3 du;
    if(!block_tangent::state(gas,q,dr,dm,de,[&](std::size_t k) {
         return q.fractions.data[k]*dr;
       },dp,du,&table,&dc) || !(dp>0.)) return false;
    const double dz=(dr*c+rho*dc)/dp;
    return passive(1.+(ui-ub)*dz,kz);
  }

private:
  std::vector<std::uint16_t> sides;
  std::vector<GasCaloric::Polynomial> polynomials;
  GasCaloric table{};
  bool changed{};
};

// The original guard is always retained. Its collective maximum alone
// can hide an independent veto at an opening or an interior face.
struct OpeningStep {
  enum Index { ring, trigger, bulk, trace, wall, unsupported, strong, jump, supply, ring_wave, ring_diffusion,
               passive_veto, wave_excess, count };
  enum Mark : unsigned char { port_cell=1, supply_cell, neighbour };
  double peak[count]{};
  std::vector<unsigned char> opening;
  OpeningAudit* audit{};

  // A passive boundary may use the implicit stage time only on the
  // acoustic part. The full-step wave and explicit bounds still apply.
  static bool accepts(bool passive,double ring_cfl,double flow_cfl,double cfl) noexcept {
    if(!passive) return ring_cfl<=cfl;
    return ark::gamma_ark*ring_cfl<=std::min(.42,cfl) && ring_cfl<=1. && flow_cfl<=cfl;
  }

  bool rejected() const noexcept {
    return veto(peak) || (audit && peak[passive_veto]!=0.);
  }

  static bool veto(const double* x) noexcept {
    return x[bulk] || x[trace] || x[wall] || x[unsupported] || x[strong] || x[jump];
  }

  // The positive-root solver has already checked normal choking. This
  // boundary has zero mass derivative; p_ref/rho_ref fixes R*T, not a
  // pressure target. Check the actual face and both incident velocities.
  static bool normal_supply(Real3 n,const GasFace& q,const GasPort& port,
                            const metric::ProjectionFlux& out,Real3 mid) noexcept {
    const auto tilt=metric::cross(port.direction,n);
    const double mu=-imex::normal(port.direction,n),un=out.normal_velocity;
    const double ci=q.sound_speed,cb=port.reference.sound_speed,c=std::min(ci,cb);
    if(!(mu>0. && metric::dot(tilt,tilt)<=1.e-20 && un<0. && c>0. &&
         out.gas.mass<0. && out.gas.mass==-port.mass_flux_kg_m2_s)) return false;
    const double ui=std::max(imex::normal(q.velocity,n),imex::normal(mid,n));
    const double speed=(-un/mu)*std::sqrt(metric::dot(port.direction,port.direction));
    return ui<=std::sqrt(std::numeric_limits<double>::epsilon())*c && ui-un<.5*c &&
           imex::speed(std::sqrt(metric::dot(q.velocity,q.velocity)),ci)==0. &&
           imex::speed(std::sqrt(metric::dot(mid,mid)),ci)==0. &&
           imex::speed(un,c)==0. && imex::speed(speed,cb)==0. &&
           imex::change(q.pressure_pa,out.pressure)==0.;
  }

  static bool subsonic(const ThermodynamicsPlan& gas,Real3 n,const GasFace& cell,
                       const GasPort& port,const metric::ProjectionFlux& out,
                       bool* passive=nullptr) noexcept {
    const auto& ext=port.reference;
    const double p=out.pressure,un=out.normal_velocity;
    const auto mach_guard=[](const GasFace& q) {
      return imex::speed(std::sqrt(metric::dot(q.velocity,q.velocity)),q.sound_speed)!=0.;
    };
    if(!(ext.pressure_pa>0. && ext.density>0. && ext.temperature_k>0. &&
         std::isfinite(ext.pressure_pa+ext.density+ext.temperature_k) &&
         out.response.owner>0. && std::isfinite(out.response.owner)) ||
       mach_guard(cell) || mach_guard(ext) ||
       imex::interior(cell,ext,n,cell.pressure_pa,ext.pressure_pa,p,un)!=0.) return false;

    double ci=cell.sound_speed,ce=ext.sound_speed;
    if(port.kind==GasPortKind::characteristic) {
      const double ue=imex::normal(ext.velocity,n);
      const double noise=std::sqrt(std::numeric_limits<double>::epsilon())*std::min(ci,ce);
      if((ue>noise && un< -noise) || (ue< -noise && un>noise)) return false;
      // Both isentropes must remain safe at the actual interface pressure.
      point::Isentrope<ThermodynamicsPlan> inner{gas,cell},outer{gas,ext};
      if(!inner.datum(p) || !outer.datum(p)) return false;
      if(passive) *passive=OpeningAudit::wave(cell,p,inner,outer);
      ci=inner.sound;
      ce=outer.sound;
    }
    // A native outlet may admit gas even when the cell velocity points
    // out. Test the actual donor, including its tangential velocity.
    const auto u=un<0.?ext.velocity:cell.velocity;
    const double v=imex::normal(u,n);
    const auto tangent=metric::difference(u,Real3{v*n.x,v*n.y,v*n.z});
    const double speed=std::sqrt(metric::dot(tangent,tangent)+un*un);
    return imex::speed(un,std::min(ci,ce))==0. && imex::speed(speed,un<0.?ce:ci)==0.;
  }

  void face(int p,Real3 n,const GasFace& cell,const GasPort* port,OutletResponse response,
            const metric::ProjectionFlux& out,double guard,const ThermodynamicsPlan& gas,
            double pi,Real3 mid,int side=-1) {
    if(!port) {
      if(guard!=0.) {
        peak[wall]=1.;
        if(audit) peak[passive_veto]=1.;
      }
      return;
    }
    const bool fixed=port->kind==GasPortKind::mass_flux_inlet;
    const bool initial=!opening.empty();
    if(initial) {
      if(opening[p]==supply_cell || (fixed && opening[p])) {
        peak[unsupported]=1.;
        if(audit) peak[passive_veto]=1.;
      }
      opening[p]=fixed?supply_cell:port_cell;
    }
    if(fixed) {
      // A supply may accompany a qualified opening but never trigger
      // expansion on its own. A reversed incident cell remains a veto.
      peak[supply]=1.;
      if(response!=OutletResponse::native || guard!=0. || !normal_supply(n,cell,*port,out,mid)) {
        peak[unsupported]=1.;
        if(audit) peak[passive_veto]=1.;
      } else if(audit && (!audit->direction(p,side,initial,out.normal_velocity,0.) ||
                         !audit->supply(gas,cell,imex::normal(mid,n),*port,out.pressure)))
        peak[passive_veto]=1.;
      return;
    }
    const bool wave=port->kind==GasPortKind::characteristic;
    const bool native=port->kind==GasPortKind::pressure_outlet && response==OutletResponse::native;
    const bool lifted=!initial && (pi!=cell.pressure_pa || mid.x!=cell.velocity.x ||
                                  mid.y!=cell.velocity.y || mid.z!=cell.velocity.z);
    // Test the wave tangent at the same incident state used by the flux.
    // Keep the original subsonic checks at both the donor and the iterate.
    bool passive=false;
    if(!wave && !native) peak[unsupported]=1.;
    else if((wave?guard!=imex::unclassified:(guard!=0. && guard!=imex::reversal)) ||
            !subsonic(gas,n,cell,*port,out,audit && !lifted?&passive:nullptr)) peak[strong]=1.;
    else if(guard!=0.) peak[trigger]=1.;
    // A coupled stage can carry a lifted velocity and a pressure iterate
    // distinct from the current EOS donor. Check both before accepting it.
    if(lifted && (wave || native)) {
      auto incident=cell;
      incident.velocity=mid;
      incident.density*=pi/cell.pressure_pa;
      incident.pressure_pa=pi;
      if(imex::change(cell.pressure_pa,pi)!=0. ||
         !subsonic(gas,n,incident,*port,out,audit?&passive:nullptr))
        peak[strong]=1.;
    }
    if(audit) {
      const double noise=std::sqrt(std::numeric_limits<double>::epsilon())*
                         std::min(cell.sound_speed,port->reference.sound_speed);
      if(!wave || response!=OutletResponse::characteristic || peak[strong] || !passive ||
         !audit->direction(p,side,initial,out.normal_velocity,noise)) peak[passive_veto]=1.;
    }
  }

  // Exchange only wet owners' opening marks. Never propagate a neighbour
  // mark through another face, even at a partition corner.
  void exchange(MPI_Comm comm,const metric::Block& b,const metric::Interface& join,
                metric::Workspace& work) {
    metric::halos(comm,b,join,1,work,
      [&](int p,double* a){*a=opening[p];},
      [&](int q,const double* a){opening[q]=*a!=0.;});
  }

  void observe(const metric::Block& b,int p,double wave,double diffusion) noexcept {
    if(!opening[p]) {
      int side=0;
      for(;side<6;++side) {
        const int q=p+b.step(side);
        if(b.wet[q] && opening[q] && opening[q]!=neighbour) break;
      }
      if(side==6) return;
      opening[p]=neighbour; // never propagate a second ring during this sweep
    }
    peak[ring]=std::max(peak[ring],wave+diffusion);
    peak[ring_wave]=std::max(peak[ring_wave],wave);
    peak[ring_diffusion]=std::max(peak[ring_diffusion],diffusion);
  }

  // One maximum per veto, reduced alongside the ordinary rate estimates.
  static double bound(const double* x,const BlockRates& rate,double cfl,double original,
                      bool resting,bool report) {
    const bool eligible=rate.guard!=0. && !resting && x[trigger] && x[ring]>0. &&
                        x[ring]<=rate.full && !veto(x);
    double limit=original;
    if(eligible) {
      // Supply cases recheck the band using face transport after the first
      // source half. Bound the initial estimate by separate component
      // peaks. Later changes are still checked on the actual states.
      const double band=x[supply]?std::max(x[ring],x[ring_wave]+x[ring_diffusion]):x[ring];
      limit=std::max(original,std::min(cfl/band,1./rate.full));
      if(limit*rate.full>1.) limit=std::nextafter(limit,0.);
      // Round the enlarged proposal inward at the ring threshold. The
      // actual full residuals still have to meet the unchanged limit.
      if(x[supply] && limit>original) limit=std::max(original,std::nextafter(limit,0.));
    }
    if(report)
      std::fprintf(stdout,"GAS opening_step eligible=%d full_hz=%.17g ring_hz=%.17g transport_hz=%.17g "
                   "trigger=%.0f bulk=%.0f trace=%.0f wall=%.0f unsupported=%.0f strong=%.0f "
                   "jump=%.0f resting=%d supply=%.0f ring_wave_hz=%.17g ring_diffusion_hz=%.17g\n",
                   int(eligible),rate.full,x[ring],rate.transport,
                   x[trigger],x[bulk],x[trace],x[wall],x[unsupported],x[strong],x[jump],int(resting),
                   x[supply],x[ring_wave],x[ring_diffusion]);
    return limit;
  }
};

}  // namespace hundun::detail
