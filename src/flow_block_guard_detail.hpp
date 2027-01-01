// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "flow_block_flux_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <vector>

namespace hundun::detail {

// The original guard is always retained. Its collective maximum alone
// can hide an independent veto at an opening or an interior face.
struct OpeningStep {
  enum Index { ring, trigger, bulk, trace, wall, unsupported, strong, jump, supply, ring_wave, ring_diffusion, count };
  enum Mark : unsigned char { port_cell=1, supply_cell, neighbour };
  double peak[count]{};
  std::vector<unsigned char> opening;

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
                       const GasPort& port,const metric::ProjectionFlux& out) noexcept {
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
            double pi,Real3 mid) {
    if(!port) {
      if(guard!=0.) peak[wall]=1.;
      return;
    }
    const bool fixed=port->kind==GasPortKind::mass_flux_inlet;
    if(!opening.empty()) {
      if(opening[p]==supply_cell || (fixed && opening[p])) peak[unsupported]=1.;
      opening[p]=fixed?supply_cell:port_cell;
    }
    if(fixed) {
      // A supply may accompany a qualified opening but never trigger
      // expansion on its own. A reversed incident cell remains a veto.
      peak[supply]=1.;
      if(response!=OutletResponse::native || guard!=0. || !normal_supply(n,cell,*port,out,mid))
        peak[unsupported]=1.;
      return;
    }
    const bool wave=port->kind==GasPortKind::characteristic;
    const bool native=port->kind==GasPortKind::pressure_outlet && response==OutletResponse::native;
    if(!wave && !native) peak[unsupported]=1.;
    else if((wave?guard!=imex::unclassified:(guard!=0. && guard!=imex::reversal)) ||
            !subsonic(gas,n,cell,*port,out)) peak[strong]=1.;
    else if(guard!=0.) peak[trigger]=1.;
    // A coupled stage can carry a lifted velocity and a pressure iterate
    // distinct from the current EOS donor. Check both before accepting it.
    if(opening.empty() && (wave || native) &&
       (pi!=cell.pressure_pa || mid.x!=cell.velocity.x || mid.y!=cell.velocity.y ||
        mid.z!=cell.velocity.z)) {
      auto incident=cell;
      incident.velocity=mid;
      incident.density*=pi/cell.pressure_pa;
      incident.pressure_pa=pi;
      if(imex::change(cell.pressure_pa,pi)!=0. || !subsonic(gas,n,incident,*port,out))
        peak[strong]=1.;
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
