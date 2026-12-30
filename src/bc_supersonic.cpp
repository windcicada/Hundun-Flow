// SPDX-License-Identifier: Apache-2.0
#include "bc_block_wave_detail.hpp"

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
  if(fixed_static(port)) {
    if(d>2 || (side!=-1 && side!=1)) return point::kPort;
    Real3 n{};
    point::set_axis(n,d,double(side));
    metric::StaticOutlet result;
    if(!metric::static_trace(gas.thermo(),port,n,cell,cell.velocity,cell.pressure_pa,result))
      return point::kPort;
    // One face state for the physical flux and the pressure correction.
    // Exterior material carries no deviations of the interior samples.
    left=right=result.state;
    if(origin) *origin=result.speed>=0.?PortMaterial::interior:PortMaterial::prescribed;
    return {};
  }
  return point::boundary(gas.thermo(),port,d,side,cell,left,right,origin);
}

Status check_static(const SupersonicGas& gas,const GasPort& port,unsigned d,int side,
                    const GasConserved& state,Span<double> work,double slope) noexcept {
  GasRecovery q{};
  q.primitive.fractions=work;
  auto status=gas.recover(state,q);
  if(!status) return status;
  const GasFrame frame(slope);
  auto datum=port;
  if(frame.s) datum.reference=frame.trace(datum.reference);
  const auto cell=frame.trace(gas_face(state,q));
  auto l=cell,r=cell;
  return gas_boundary(gas,datum,d,side,cell,l,r);
}

namespace {
// The root finder has already converged. Complete one local Newton
// correction on its isentrope so a large acoustic CFL does not amplify
// a quantized final pressure into a spurious port flux.
double pressure_temperature(double t,double gamma,double p,double target) noexcept {
  return t+t*((gamma-1.)/gamma)*((target-p)/p);
}

Status opening_flux(const SupersonicGas& gas,const GasPort& port,unsigned d,int side,
                    const GasFace& inner,GasOpening& face,double& impedance) noexcept {
  if(!(std::abs(component(inner.velocity,d))<inner.sound_speed)) return point::kPort;
  auto left=inner,right=inner;
  PortMaterial material{};
  auto status=gas_boundary(gas,port,d,side,inner,left,right,&material);
  if(!status) return status;
  if(material==PortMaterial::interior) {
    if(!(std::abs(component(left.velocity,d))<left.sound_speed) ||
       std::abs(left.pressure_pa/port.pressure_pa-1.)>=2.e-12) return point::kPort;
    if(left.pressure_pa!=port.pressure_pa) {
      point::Isentrope<ThermodynamicsPlan> path{gas.thermo(),left};
      if(!path.at(pressure_temperature(left.temperature_k,left.gamma,left.pressure_pa,port.pressure_pa)))
        return point::kPort;
      auto u=left.velocity;
      point::set_axis(u,d,component(u,d)-side*path.wave);
      left=right=path.state(u);
    }
  }
  Real3 normal{};
  point::set_axis(normal,d,1.);
  status=gas_flux(gas,GasWave::hllc,normal,left,right,face.flux);
  if(!status) return status;
  face.origin=material;
  if(face.traces) {
    face.traces[0]=left;
    face.traces[1]=right;
  }
  face.donor=face.flux.mass>=0.?left.velocity:right.velocity;
  face.response=0.;
  if(port.kind==GasPortKind::pressure_outlet) {
    // Fixed back pressure gives du_n/dp_i ~ 1/Z_i. With a separate
    // exterior state both acoustic impedances resist this change.
    const auto& ref=port.reference;
    const double zi=inner.density*inner.sound_speed;
    const double ze=material==PortMaterial::split?ref.density*ref.sound_speed:0.;
    face.response=inner.sound_speed*zi/(zi+ze);
    impedance=zi*ze/(zi+ze);
  }
  return {};
}
}

Status gas_opening(const SupersonicGas& gas,const GasPort& port,unsigned d,int side,
                   const GasFace& cell,Real3 velocity,double change,GasOpening& face,
                   const PortBalance* balance) noexcept {
  auto inner=cell;
  if(change!=0.) {
    // An isentropic trace for this pressure trial, never a cell overwrite.
    point::Isentrope<ThermodynamicsPlan> path{gas.thermo(),cell};
    const double target=cell.pressure_pa+change;
    if(!path.datum(target) ||
       !path.at(pressure_temperature(path.temperature,path.gamma,path.pressure,target)))
      return {StatusCode::rejected_step,857U};
    inner=path.state(velocity);
  } else {
    auto squared=[](Real3 v) { return v.x*v.x+v.y*v.y+v.z*v.z; };
    inner.energy_density+=.5*inner.density*(squared(velocity)-squared(cell.velocity));
    inner.velocity=velocity;
  }
  double impedance{};
  if(!balance) return opening_flux(gas,port,d,side,inner,face,impedance);

  // The pressure trace and the cell normal velocity must refer to the
  // same stage. Use the actual oriented flux, including pressure once.
  const double k=balance->scale, zi=inner.density*inner.sound_speed;
  const double start=side*component(velocity,d), energy=inner.energy_density;
  double z=start, previous{}, residual{};
  const bool supply=port.kind==GasPortKind::mass_flux_inlet;
  if(supply) {
    // For inward G>0 the outward speed is w=-G RT/p. Eliminate z
    // between p+Z w=P+Z z and (D+kG)z=M-k(p-G w). The positive root
    // selects the same supply as mass_inlet, now at the momentum stage.
    const double g=port.mass_flux_kg_m2_s, rt=port.reference.pressure_pa/port.reference.density;
    const double D=balance->density, M=balance->momentum, P=inner.pressure_pa;
    if(!(D>0.)) return {StatusCode::rejected_step,857U};
    const double denom=D+k*(zi+g);
    const double b=.5*((D+k*g)*P+zi*M)/denom;
    const double c=zi*D*g*rt/denom;
    const double root=std::sqrt(b*b+c);
    const double p=b>=0.?b+root:c/(root-b);
    z=(std::fma(-k,P,M)-k*(zi+g)*g*rt/p)/denom;
    if(!(std::abs(z)<inner.sound_speed)) return {StatusCode::rejected_step,857U};
  }
  bool split=false;
  for(unsigned it=0;it<12;++it) {
    point::set_axis(inner.velocity,d,side*z);
    inner.energy_density=energy+.5*inner.density*(z-start)*(z+start);
    const auto status=opening_flux(gas,port,d,side,inner,face,impedance);
    if(!status) return status;
    const double rho=balance->density-k*side*face.flux.mass;
    const double f=rho*z+std::fma(k,component(face.flux.momentum,d),-balance->momentum);
    if(std::abs(f)<=1.e-13*zi) {
      if(!(rho>0.)) break;
      face.velocity=side*z;
      // Lump the opposite pressure response in the CG diagonal. This
      // modifies only the linear solve, never a physical pressure force.
      face.response*=(inner.density+k*zi)/(inner.density+k*impedance);
      return {};
    }
    if(supply) break;  // check the closed form against the actual flux
    double slope=balance->density+k*impedance;
    if(it && (impedance>0.)==split && z!=previous) {
      const double secant=(f-residual)/(z-previous);
      if(secant>0. && std::isfinite(secant)) slope=secant;
    }
    if(!(slope>0.)) break;
    split=impedance>0.;
    previous=z;
    residual=f;
    z-=f/slope;
    if(!(std::abs(z)<inner.sound_speed)) break;
  }
  return {StatusCode::rejected_step,857U};
}
}  // namespace hundun::detail
