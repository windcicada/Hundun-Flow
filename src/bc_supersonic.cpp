// SPDX-License-Identifier: Apache-2.0
#include "bc_characteristic_detail.hpp"

#include <algorithm>

namespace hundun::detail {
// Stateless in physical time: RK stages are not monotone, and a rejected
// step must not consume a knot. The caller supplies a face-local port copy.
Status drive_port(const ThermodynamicsPlan& gas,double t,GasPort& port) noexcept {
  const auto data=port.drive;
  if(!data.size) return {};
  if(!data.data || data.size<2 || !(t>=0. && std::isfinite(t))) return point::kPort;
  const auto* begin=data.data;
  const auto* end=begin+data.size;
  auto* hi=std::upper_bound(begin,end,t,[](double time,const GasDrive& v) {
    return time<v.time_s;
  });
  GasDrive sample=hi==begin?*begin:hi[-1];
  if(hi!=begin && hi!=end) {
    const double x=(t-sample.time_s)/(hi->time_s-sample.time_s);
    const double w=x*x*(3.-2.*x);
    sample.pressure_pa+=w*(hi->pressure_pa-sample.pressure_pa);
    sample.temperature_k+=w*(hi->temperature_k-sample.temperature_k);
  }
  if(port.kind==GasPortKind::pressure_outlet) {
    // The optional external state is independent of the outgoing pressure.
    port.pressure_pa=sample.pressure_pa;
    return {};
  }
  if(port.kind!=GasPortKind::total_inlet) return point::kPort;
  auto& q=port.reference;
  double h{},cp{},r{};
  const double T=sample.temperature_k;
  if(!gas.mixture_enthalpy(T,q.fractions,h,cp,r) || !(cp>r && r>0.)) return point::kPort;
  q.pressure_pa=sample.pressure_pa;
  q.temperature_k=T;
  q.density=sample.pressure_pa/(r*T);
  q.energy_density=q.density*(h-r*T);
  q.gamma=cp/(cp-r);
  q.sound_speed=std::sqrt(q.gamma*r*T);
  return {};
}

bool imposed_inlet(const GasPort& port,unsigned d,int side) noexcept {
  return point::prescribed(port,d,side);
}

Status gas_boundary(const SupersonicGas& gas,const GasPort& port,unsigned d,int side,
                    const GasFace& cell,GasFace& left,GasFace& right,PortMaterial* origin) noexcept {
  return point::boundary(gas.thermo(),port,d,side,cell,left,right,origin);
}
}  // namespace hundun::detail
