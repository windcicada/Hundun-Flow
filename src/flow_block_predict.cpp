// SPDX-License-Identifier: Apache-2.0
#include "flow_block_pressure_detail.hpp"
#include "flow_block_tangent_detail.hpp"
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
  const double de=base.energy_density-q.energy_density+tau*rate[4];
  return block_tangent::state(thermo,q,dr,dm,de,[&](std::size_t k) {
    return base.species_density.data[k]-rho*q.fractions.data[k]+tau*rate[5+k];
  },pressure,du);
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
  // Only the first interval starts on the preceding physical stage.
  // Later intervals have fresh endpoint gradients, not a W_i residual.
  const bool reuse=a.input.blocks->nested && !(interval && level_id>1);
  // Only the first guess of a segment starts on a freshly checked base:
  // stage zero assembled U0, or check_segment probed V1/V2. Neither
  // known() nor the face budget changes that base pressure or gradient.
  // This is unrelated to reuse of the lagged diffusive rate above.
  const bool prepared=interval && level_id>=1 && level_id<=3 && !replaying && !a.step.halvings;
  if(!assemble(a,h,false,reuse,nullptr,nullptr,prepared)) return reject;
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
