// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "bc_characteristic_detail.hpp"
#include "discrete_hybrid_detail.hpp"
#include "mesh_metric_detail.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace hundun::detail::metric {

enum class OutletFlow { none, imposed, choked, outgoing, exterior };

struct OutletTrace {
  OutletFlow kind{};
  double pressure{};    // physical face pressure used in the momentum flux
  double derivative{};  // d(m/A)/dp for the pressure preconditioner, s/m
  double speed{};       // transport bound, m/s
  double left{},right{}; // interior (+) and exterior (-) material, kg/(m^2 s)

  void record(std::array<unsigned long long,4>& hits) const noexcept {
    switch(kind) {
    case OutletFlow::imposed: ++hits[0]; break;
    case OutletFlow::choked: ++hits[1]; break;
    case OutletFlow::outgoing: ++hits[2]; break;
    case OutletFlow::exterior: ++hits[3]; break;
    case OutletFlow::none: break;
    }
  }
};

// Interior temperature, velocity and Y are frozen in a pressure correction.
// The accepted flux is always rebuilt with the recovered conservative state.
inline bool outlet_trace(const ThermodynamicsPlan& gas,const GasPort& port,Real3 n,
                         const GasFace& cell,GasFlux& f,OutletTrace& trace) noexcept {
  const auto ui=dot(cell.velocity,n);
  const auto c=cell.sound_speed;
  if(!(cell.pressure_pa>0. && c>0.) || f.species.size!=cell.fractions.size) return false;
  f.left_speed=ui-c;
  f.right_speed=ui+c;
  if(ui>=c) {
    // No incoming characteristic. Do not even evaluate the imposed datum.
    point::advect(cell,n,ui,f);
    trace={OutletFlow::outgoing,cell.pressure_pa,f.mass/cell.pressure_pa,ui,f.mass,0.};
    return true;
  }
  if(ui>=0.) {
    // The 1-D root uses normal velocity only. Restore the full tangential
    // kinetic energy and global velocity before evaluation of total flux.
    const auto vt=difference(cell.velocity,{ui*n.x,ui*n.y,ui*n.z});
    const auto kt=.5*dot(vt,vt);
    GasFace axis=cell,face{};
    axis.velocity={ui,0.,0.};
    axis.energy_density-=cell.density*kt;
    if(!point::outlet(gas,port,axis,0,1,face)) return false;
    const double u=face.velocity.x;
    if(u>=0.) {
      face.velocity=point::combine(1.,vt,u,n);
      face.energy_density+=face.density*kt;
      point::advect(face,n,u,f);
      f.left_speed=std::min(f.left_speed,u-face.sound_speed);
      f.right_speed=std::max(f.right_speed,u+face.sound_speed);
      const bool sonic=u>=face.sound_speed*(1.-4.e-12);
      // d(ln T_b)/d(ln p_i)=-R/cp_b at prescribed p_b. At the sonic
      // root, T_b and u_b are independent of p_i and p_b scales with p_i.
      const double beta=1.-1./face.gamma;
      const double slope=sonic?f.mass/cell.pressure_pa:
        (face.pressure_pa/face.sound_speed+f.mass*beta)/cell.pressure_pa;
      trace={sonic?OutletFlow::choked:OutletFlow::imposed,face.pressure_pa,slope,u,f.mass,0.};
      return slope>=0. && std::isfinite(slope);
    }
  }

  // As at the native Riemann opening, current or predicted backflow
  // supplies ONLY the exterior state. Neither direction nor composition
  // is inferred from the net sign after the pressure solve.
  const auto& ext=port.reference;
  if(!point::flux(gas,GasWave::hllc,n,cell,ext,f)) return false;
  const double ue=dot(ext.velocity,n);
  const auto wave=hybrid::decompose(cell,ext,ui,ue,f,f.fallback!=GasFallback::none);
  // Positive impedance approximation only. The nonlinear residual
  // retains the actual HLLC/HLLE flux with both material contributions.
  const double slope=f.right_speed<=0.?0.:
    (f.mass>=0.?cell.density:ext.density)/(cell.density*c+ext.density*ext.sound_speed);
  trace={OutletFlow::exterior,wave.pressure,slope,std::max(std::abs(ui),std::abs(ue)),
         wave.left,wave.right};
  return trace.pressure>0. && std::isfinite(trace.pressure);
}

}  // namespace hundun::detail::metric
