// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "flow_block_flux_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <vector>

namespace hundun::detail {

// Step-start proposal only. Preserve the original guard for all later
// evaluations. Its collective maximum alone can hide a second veto.
struct OpeningStep {
  enum Index { ring, trigger, bulk, trace, wall, unsupported, strong, jump, count };
  double peak[count]{};
  std::vector<unsigned char> opening;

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
            const metric::ProjectionFlux& out,double guard,const ThermodynamicsPlan& gas) {
    if(!port) {
      if(guard!=0.) peak[wall]=1.;
      return;
    }
    opening[p]=1;
    const bool wave=port->kind==GasPortKind::characteristic;
    const bool native=port->kind==GasPortKind::pressure_outlet && response==OutletResponse::native;
    if(!wave && !native) peak[unsupported]=1.;
    else if((wave?guard!=imex::unclassified:(guard!=0. && guard!=imex::reversal)) ||
            !subsonic(gas,n,cell,*port,out)) peak[strong]=1.;
    else if(guard!=0.) peak[trigger]=1.;
  }

  // Exchange only wet owners' opening marks. Never propagate a neighbour
  // mark through another face, even at a partition corner.
  void exchange(MPI_Comm comm,const metric::Block& b,const metric::Interface& join,
                metric::Workspace& work) {
    metric::halos(comm,b,join,1,work,
      [&](int p,double* a){*a=opening[p];},
      [&](int q,const double* a){opening[q]=*a!=0.;});
  }

  void observe(const metric::Block& b,int p,double full) noexcept {
    if(!opening[p]) {
      int side=0;
      for(;side<6;++side) {
        const int q=p+b.step(side);
        if(b.wet[q] && opening[q]) break;
      }
      if(side==6) return;
    }
    peak[ring]=std::max(peak[ring],full);
  }

  // One maximum per veto, reduced alongside the ordinary rate estimates.
  static double bound(const double* x,const BlockRates& rate,double cfl,double original,
                      bool resting,bool report) {
    const bool eligible=rate.guard!=0. && !resting && x[trigger] && x[ring]>0. &&
                        x[ring]<=rate.full && !x[bulk] && !x[trace] && !x[wall] &&
                        !x[unsupported] && !x[strong] && !x[jump];
    double limit=original;
    if(eligible) {
      limit=std::min(cfl/x[ring],1./rate.full);
      if(limit*rate.full>1.) limit=std::nextafter(limit,0.);
    }
    if(report)
      std::fprintf(stdout,"GAS opening_step eligible=%d full_hz=%.17g ring_hz=%.17g transport_hz=%.17g "
                   "trigger=%.0f bulk=%.0f trace=%.0f wall=%.0f unsupported=%.0f strong=%.0f "
                   "jump=%.0f resting=%d\n",int(eligible),rate.full,x[ring],rate.transport,
                   x[trigger],x[bulk],x[trace],x[wall],x[unsupported],x[strong],x[jump],int(resting));
    return limit;
  }
};

}  // namespace hundun::detail
