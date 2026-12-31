// SPDX-License-Identifier: Apache-2.0
#include "flow_block_pressure_detail.hpp"
#include "discrete_projection_detail.hpp"
#include "io_output_detail.hpp"

#include <algorithm>
#include <cmath>

namespace hundun::detail {
namespace {
constexpr Status reject{StatusCode::rejected_step,887U};

// Linearize the physical ideal-mixture EOS at a valid state. The known
// RK base plus h*F can be outside the gas domain, so never invert it here.
// dI = dE - u.dm + |u|^2/2 d(rho), with formation energies included.
bool tangent(const ThermodynamicsPlan& thermo,const GasFace& q,const GasConserved& base,
             const double* rate,double tau,double& pressure,Real3& du) noexcept {
  const double rho=q.density;
  const double dr=base.density-rho+tau*rate[0];
  const auto u=q.velocity;
  const auto m=base.momentum_density;
  const Real3 dm{m.x-rho*u.x+tau*rate[1],m.y-rho*u.y+tau*rate[2],m.z-rho*u.z+tau*rate[3]};
  du={(dm.x-u.x*dr)/rho,(dm.y-u.y*dr)/rho,(dm.z-u.z*dr)/rho};
  const double de=base.energy_density-q.energy_density+tau*rate[4];
  const double heat=de-metric::dot(u,dm)+(metric::dot(u,u)-q.energy_density/rho)*dr;
  pressure=(q.gamma-1.)*heat+q.pressure_pa*dr/rho;
  for(std::size_t k=0;k<q.fractions.size;++k) {
    const double y=q.fractions.data[k];
    const double partial=base.species_density.data[k]-rho*y+tau*rate[5+k]-y*dr;
    if(!partial) continue;
    double dh{},gas{};
    if(!thermo.independent_species_enthalpy_difference(k,q.temperature_k,dh) ||
       !thermo.independent_species_gas_constant_difference(k,gas)) return false;
    pressure+=partial*(q.gamma*q.temperature_k*gas-(q.gamma-1.)*dh);
  }
  return std::isfinite(pressure) && metric::finite(du);
}
}  // namespace

// Cold start of one implicit stage. Its pressure matrix and applied
// loads are disposable: only the pressure/velocity guess survives.
// No nonlinear residual, physical port ledger, reaction or accepted
// conservative component can come from this linear prediction.
Status BlockProjection::predict(GasRun& a,double h) {
  auto& s=*a.blocks;
  // The preceding converged stage supplies the transport divergence.
  // Rebuild the pressure row at h, even for the first implicit stage.
  if(!assemble(a,h,false,a.input.blocks->nested)) return reject;
  const auto width=a.step.boundary_change.size();
  const auto& thermo=a.input.gas.thermo();
  Status ok;
  for(std::size_t i=0;i<s.wet.size();++i) {
    const int j=s.wet[i];
    const auto& q=s.face[j];
    const double v=a.volumes[i];
    const double storage=projection::storage(v,q.density,q.sound_speed,h).mass;
    Real3 du;
    double dp{};
    if(!tangent(thermo,q,known.cells[i],s.rates.data()+i*width,h/v,dp,du)) {
      ok=reject;
      break;
    }
    const auto u=q.velocity;
    velocity[j].mid={u.x+du.x,u.y+du.y,u.z+du.z};
    rows[i].diagonal+=storage;
    rhs[i]=storage*dp;
  }
  ok=output_collective_status(a.comm,ok);
  if(!ok) return ok;
  const auto result=correct(a,true);
  if(!result) return result;
  const auto& b=s.mesh.grid;
  for(std::size_t i=0;i<s.wet.size();++i) stage[s.wet[i]]=increment[i];
  if(!metric::gradients(a.comm,b,s.mesh.join,work,stage.data(),grad.data(),
    [&](const metric::Panel& f) {
      const int z=s.ports.zone(f.p,f.side);
      const bool fixed=z>=0 && a.input.blocks->zones[z].port.kind==GasPortKind::pressure_outlet;
      return metric::Sample{!fixed,0.};
    },&axes)) return reject;
  for(int j:s.wet) {
    const double tau=h/s.face[j].density;
    auto& v=velocity[j];
    const auto r=v.mid;
    v.mid=v.free={r.x-tau*grad[j].x,r.y-tau*grad[j].y,r.z-tau*grad[j].z};
    if(!metric::finite(v.mid)) ok=reject;
  }
  return output_collective_status(a.comm,ok);
}

}  // namespace hundun::detail
