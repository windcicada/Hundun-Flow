// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "bc_block_wave_detail.hpp"
#include "bc_outlet_detail.hpp"
#include "flow_block_face_detail.hpp"
#include "discrete_projection_detail.hpp"
#include "discrete_hybrid_detail.hpp"
#include "flow_pressure_stage_detail.hpp"
#include "supersonic_blocks_detail.hpp"

namespace hundun::detail::metric {

// Cell pressure is absolute. The two velocity traces differ by the
// pressure impulse of the previous trial, not by a second pressure force.
struct Predictor {
  Real3 free{},mid{};
};

struct ProjectionFlux {
  GasFlux gas;
  PressureResponse response;
  hybrid::Parts donors{};
  OutletTrace outlet{};
  double normal_velocity{};   // m/s, transport bound for a two-donor flux
  double pressure{},speed{};  // Pa, m/s (advective + physical sound)
  double implicit_mass{};     // IMEX kg/(m^2 s), before the advective correction
  double guard{};

  void carry(Real3 n,double mass,Real3 velocity,double h0,Span<const double> y) noexcept {
    metric::carry(gas,n,pressure,mass,velocity,h0,y);
  }
};

struct ProjectionFaces {
  BlockRun& s;
  const std::vector<Zone>& zones;
  const double* p;
  const Real3* gradient;
  const Predictor* velocity;
  const PressureSlopes& slopes;
  Span<double> scratch;
  const ThermodynamicsPlan& gas;
  double tau;
  const unsigned char* reduced;  // null outside the hybrid method
  bool centered;
  bool coupled;  // current-stage physical velocity, no free-velocity projection
  bool imex{};
  const unsigned char* lowered{}; // paired IMEX replay, unrelated to the hybrid wave flux

  // A null correction requests the implicit iterate. For a complete stage,
  // return the physical flux in out.gas and the signed advective excess in a
  // separate, caller-owned buffer. Never interpret that excess as a donor.
  bool prepare(const ProjectionFlux& out,GasFlux* correction) const noexcept {
    if(!imex) return !correction;
    if(!coupled || centered || reduced) return false;
    if(!correction) return true;
    const auto y=correction->species;
    if(correction==&out.gas || y.size!=out.gas.species.size ||
       (y.size && (!y.data || !out.gas.species.data || y.data==out.gas.species.data))) return false;
    *correction={};
    correction->species=y;
    return true;
  }

  // Common volume velocity and pressure for both donors. Only the transported
  // conserved state changes. Neither p*n nor p*un enters this difference.
  static void correct(GasFlux& change,const ProjectionFlux& out,
                      const GasFace& cell,const GasFace& face) noexcept {
    const double m=out.gas.mass;
    const double dm=out.normal_velocity*(face.density-cell.density);
    change.mass=dm;
    const auto du=difference(face.velocity,cell.velocity);
    const auto v=cell.velocity;
    change.momentum={dm*v.x+m*du.x,dm*v.y+m*du.y,dm*v.z+m*du.z};
    change.energy=out.normal_velocity*(face.energy_density-cell.energy_density);
    for(std::size_t k=0;k<change.species.size;++k) {
      const double y=cell.fractions.data[k];
      change.species.data[k]=dm*y+m*(face.fractions.data[k]-y);
    }
  }

  // Derivative with respect to the end pressure, at fixed predictor.
  double weight_p() const noexcept { return centered?.5:1.; }

  bool incident(const Panel& f,Real3 n,const GasPort& port,AcousticTrace& wave) const noexcept {
    auto cell=s.face[f.p];
    cell.velocity=velocity[f.p].mid;
    cell.density*=p[f.p]/cell.pressure_pa;
    cell.pressure_pa=p[f.p];
    return acoustic_trace(gas,n,cell,port.reference,wave);
  }

  bool discharge(const Panel& f,Real3 n,GasFlux& flux,OutletTrace& face) const noexcept {
    auto cell=s.face[f.p];
    const auto u=velocity[f.p].mid;
    const double energy=cell.energy_density/cell.density+
                        .5*(dot(u,u)-dot(cell.velocity,cell.velocity));
    cell.velocity=u;
    cell.density*=p[f.p]/cell.pressure_pa;
    cell.energy_density=cell.density*energy;
    cell.pressure_pa=p[f.p];
    return outlet_trace(gas,s.ports.condition(zones,f.p,f.side),n,cell,flux,face);
  }

  Sample boundary(const Panel& v) const noexcept {
    const int z=s.ports.zone(v.p,v.side);
    if(z>=0 && zones[z].response==OutletResponse::transonic) {
      const auto a=v.face.area;
      const double area=std::sqrt(dot(a,a));
      GasFlux flux{};
      flux.species=scratch;
      OutletTrace face;
      if(!discharge(v,{a.x/area,a.y/area,a.z/area},flux,face))
        return {false,std::numeric_limits<double>::quiet_NaN()};
      return face.kind==OutletFlow::outgoing?Sample{true,0.}:Sample{false,face.pressure};
    }
    if(z>=0 && zones[z].port.kind==GasPortKind::pressure_outlet)
      return {false,zones[z].port.pressure_pa};
    if(z>=0 && zones[z].port.kind==GasPortKind::characteristic) {
      const auto a=v.face.area;
      const double size=std::sqrt(dot(a,a));
      const Real3 n{a.x/size,a.y/size,a.z/size};
      AcousticTrace wave;
      if(!incident(v,n,s.ports.condition(zones,v.p,v.side),wave))
        return {false,std::numeric_limits<double>::quiet_NaN()};
      return {false,wave.state.pressure_pa};
    }
    return {true,0.};
  }

  double normal(const Panel& v) const noexcept {
    return split(s.mesh.grid,v,p,gradient,[&](const Panel& f){return boundary(f);}).integral();
  }

  // Correct the interpolated pressure at a skew face. The normal
  // derivative above and this pressure traction have different units.
  double trace(const Panel& v,double t) const noexcept {
    const auto& b=s.mesh.grid;
    const auto x=difference(v.face.centre,b.centre[v.p]);
    const auto& g=gradient[v.p];
    if(!b.wet[v.q]) return p[v.p]+dot(g,x);
    const auto d=difference(b.centre[v.q],b.centre[v.p]);
    const Real3 skew{x.x-t*d.x,x.y-t*d.y,x.z-t*d.z};
    return p[v.p]+t*(p[v.q]-p[v.p])+dot(g,skew)+
           t*dot(difference(gradient[v.q],g),skew);
  }

  // One physical wave packet. The Schur row below is an approximation,
  // not another contribution to mass, momentum or total energy.
  bool wave(const Panel& f,Real3 n,double area,const GasTraces& states,
            double un,const GasFace& donor,ProjectionFlux& out) const noexcept {
    const auto& l=s.face[f.p];
    const auto& r=s.face[f.q];
    const bool low=reduced[f.p] || reduced[f.q] || !(out.pressure>0.);
    const hybrid::Trace tr{un,out.pressure,donor.density};
    auto& split=out.donors;
    auto& v=out.gas;
    if(low || !hybrid::flux(gas,states.left,states.right,n,tr,false,v,split) ||
       split.diffusive) {
      // Never keep the reconstructed material or energy after falling back.
      if(!hybrid::flux(gas,l,r,n,tr,true,v,split)) return false;
    }
    out.pressure=split.pressure;
    const auto& a=split.diffusive?l:states.left;
    const auto& b=split.diffusive?r:states.right;
    const double ul=dot(a.velocity,n),ur=dot(b.velocity,n);
    out.normal_velocity=std::max(std::abs(ul),std::abs(ur));
    out.speed=std::max(-v.left_speed,v.right_speed);
    if(split.wave<1.) {
      out.normal_velocity=std::max(out.normal_velocity,std::abs(un));
      out.speed=std::max(out.speed,std::abs(un)+std::max(a.sound_speed,b.sound_speed));
    }
    // Frozen pressure part: (1-w) times the projected derivative.
    // On the wave side use upstream transport for a one-way fan, or
    // the response of a linear two-impedance contact to a pressure jump.
    const bool right=v.left_speed>=0.,left=v.right_speed<=0.;
    const double impedance=a.density*a.sound_speed+b.density*b.sound_speed;
    const double m=right || left?0.:(v.mass>=0.?a.density:b.density)/impedance;
    const double ca=a.sound_speed,cb=b.sound_speed;
    const double forward=left?0.:std::max(0.,ul)/(ca*ca);
    const double backward=right?0.:std::max(0.,-ur)/(cb*cb);
    out.response={(1.-split.wave)*out.response.owner+split.wave*area*(m+forward),
                  (1.-split.wave)*out.response.neighbor+split.wave*area*(m+backward)};
    return std::isfinite(out.pressure) && std::isfinite(split.power);
  }

  // Seven-point approximation to the three-dimensional acoustic Schur
  // symbol. Keep the storage term and balance the largest relative errors
  // at the checkerboard and an interior wave number. Only the pressure
  // preconditioner sees this blend. |remainder|/area = |tan(skew angle)|.
  double acoustic_mobility(const Face& face,double area,double inertia,
                           double filter) const noexcept {
    if(!imex || !(inertia>filter && filter>0.) ||
       dot(face.remainder,face.remainder)>1.e-12*area*area)
      return compact_mobility(inertia,filter);
    const double c=.5*inertia/filter; // stage sound Courant number
    const double d=c*(c-.5);
    double w=.5;
    for(int i=0;i<2;++i) {
      const double z=std::sqrt(2.+24.*(.5*c+w*d));
      const double q=1./(1.+z);
      const double r=z*q;
      w-=(w-.5*r*r)/(1.-12.*d*q*q*q);
    }
    return w>0. && w<.5 ? filter+w*(inertia-filter) : inertia;
  }

  // The spatial pressure filter is independent of the RK diagonal.
  // Its correction to the physical velocity is present at stage zero too.
  // Use the same centre line integral in each direction on a skew mesh.
  double projected(const Panel& f,Real3 n,double t,projection::Metric& m,
                   double& sound) const noexcept {
    const auto& b=s.mesh.grid;
    const auto& l=s.face[f.p];
    const auto& r=s.face[f.q];
    const auto d=difference(b.centre[f.q],b.centre[f.p]);
    m=projection::metric({f.face.area,d,t},{l.density,gradient[f.p]},
                                    {r.density,gradient[f.q]},p[f.q]-p[f.p],0.);
    sound=(1.-t)*l.sound_speed+t*r.sound_speed;
    const double forecast=(1.-t)*dot(velocity[f.p].mid,n)+t*dot(velocity[f.q].mid,n);
    return forecast-.5*m.jump/(m.density*sound);
  }

  bool physical(const Panel& f,Real3 n,double area,double t,ProjectionFlux& out,
                GasFlux* correction) const noexcept {
    const auto& b=s.mesh.grid;
    const auto& l=s.face[f.p];
    const auto& r=s.face[f.q];
    projection::Metric m;
    double sound{};
    const double un=projected(f,n,t,m,sound);
    out.normal_velocity=un;
    auto& conv=s.work.convection;
    GasTraces pair{};
    const bool reconstruct=conv.width && (!imex || correction) &&
                           !(lowered && (lowered[f.p] || lowered[f.q]));
    if(reconstruct) {
      pair=conv.pair(gas,b,f,s.face.data());
      conv.record(b.site[f.q]==Site::partition,pair);
    }
    const auto& cell=un>=0.?l:r;
    const auto& q=reconstruct?(un>=0.?pair.left:pair.right):cell;
    out.pressure=trace(f,t);

    // Local compact approximation to a wide acoustic Schur complement.
    // Long waves act through velocity, short waves through the filter.
    // It never contributes a second correction to the physical flow.
    const double mobility=acoustic_mobility(f.face,area,tau*m.geometric,.5*area/sound)/m.density;
    const auto& implicit=imex?cell:q;
    out.response=projection::mass_response({area*un,0.,0.,mobility},
                                           implicit.density,implicit.sound_speed);
    if(reduced) return wave(f,n,area,conv.width?pair:GasTraces{l,r},un,q,out);
    out.carry(n,q.density*un,q.velocity,
              PressureFace{out.pressure}.enthalpy(q.energy_density/q.density,q.density),q.fractions);
    if(imex) {
      out.implicit_mass=cell.density*un;
      out.guard=detail::imex::interior(l,r,n,p[f.p],p[f.q],out.pressure,un);
      if(reconstruct)
        out.guard=std::max(out.guard,detail::imex::interior(pair.left,pair.right,n,
                           pair.left.pressure_pa,pair.right.pressure_pa,out.pressure,un));
    }
    if(correction) correct(*correction,out,cell,q);
    double fastest=std::max(l.sound_speed,r.sound_speed);
    if(reconstruct) fastest=std::max({fastest,pair.left.sound_speed,pair.right.sound_speed});
    out.speed=std::abs(un)+fastest;
    return out.pressure>0.;
  }

  bool interior(const Panel& f,Real3 n,double area,ProjectionFlux& out,
                GasFlux* correction=nullptr) const noexcept {
    if(!prepare(out,correction)) return false;
    const auto& b=s.mesh.grid;
    const double t=weight(b,f);
    const auto& l=s.face[f.p];
    const auto& r=s.face[f.q];
    if(!(t>=0. && t<=1.)) return false;
    if(coupled) return physical(f,n,area,t,out,correction);
    const double rho=(1.-t)*l.density+t*r.density;
    const double forecast=(1.-t)*dot(velocity[f.p].free,n)+t*dot(velocity[f.q].free,n);
    const double un=forecast-tau*normal(f)/(area*rho);
    out.normal_velocity=un;
    const int donor=un>=0.?f.p:f.q;
    auto& conv=s.work.convection;
    GasTraces pair{};
    if(conv.width) {
      pair=conv.pair(gas,b,f,s.face.data());
      conv.record(b.site[f.q]==Site::partition,pair);
    }
    const auto& q=conv.width?(un>=0.?pair.left:pair.right):s.face[donor];
    const double chi=1./(q.sound_speed*q.sound_speed);
    // Midpoint density predictor along the donor isentrope. Only the
    // conservative update below determines the new inventory.
    // Subtract the original centre pressure. The reconstructed spatial
    // pressure increment belongs to the trace, not to the elapsed time.
    const double predictor=centered?chi:.5*chi;
    const double advected=q.density+predictor*(p[donor]-s.face[donor].pressure_pa);
    if(!(advected>0.)) return false;
    out.pressure=trace(f,t);
    const PressureFace pressure{out.pressure};
    out.carry(n,advected*un,q.velocity,pressure.enthalpy(q.energy_density/q.density,advected),
              q.fractions);
    const double advective=chi*un*area;
    const double projection=weight_p()*tau*advected/rho;
    // Frozen predictor and trace: only the selected donor carries the
    // acoustic density derivative. The signed factor 1/2 is in pressure_response.
    out.response=(conv.width || centered) ?
      pressure_response(projection*f.face.coefficient,un>=0.?1.:0.,advective,0.):
      slopes.response(b,f,p,projection,advective);
    out.speed=std::abs(un)+std::max(l.sound_speed,r.sound_speed);
    if(conv.width) out.speed=std::max(out.speed,
      std::abs(un)+std::max(pair.left.sound_speed,pair.right.sound_speed));
    return out.pressure>0.;
  }

  bool exterior(const Panel& f,Real3 n,double area,ProjectionFlux& out,
                GasFlux* correction=nullptr) const noexcept {
    if(!prepare(out,correction) || !boundary_flux(f,n,area,out)) return false;
    // Keep the entire physical opening (including backflow) or wall implicit.
    if(imex) out.implicit_mass=out.gas.mass;
    if(correction)
      for(std::size_t k=0;k<correction->species.size;++k) correction->species.data[k]=0.;
    return true;
  }

  bool boundary_flux(const Panel& f,Real3 n,double area,ProjectionFlux& out) const noexcept {
    const auto& q=s.face[f.p];
    const int z=s.ports.zone(f.p,f.side);
    out.speed=q.sound_speed+std::abs(dot(q.velocity,n));
    if(z<0) {
      out.pressure=trace(f,0.);
      out.carry(n,0.,{},0.,q.fractions);
      return out.pressure>0.;
    }
    const auto port=s.ports.condition(zones,f.p,f.side);
    const auto& u=velocity[f.p];
    if(port.kind==GasPortKind::mass_flux_inlet) {
      auto cell=q;
      cell.pressure_pa=p[f.p];
      GasFace inlet;
      if(!point::normal_mass_inlet(port,cell,-dot(port.direction,n),dot(u.mid,n),inlet))
        return false;
      out.normal_velocity=dot(inlet.velocity,n);
      out.pressure=inlet.pressure_pa;
      out.speed=std::max(out.speed,inlet.sound_speed+std::abs(dot(inlet.velocity,n)));
      out.carry(n,-port.mass_flux_kg_m2_s,inlet.velocity,
                (inlet.energy_density+inlet.pressure_pa)/inlet.density,inlet.fractions);
      return true;
    }
    if(port.kind==GasPortKind::characteristic) {
      AcousticTrace wave;
      if(!incident(f,n,port,wave)) return false;
      const auto& state=wave.state;
      out.normal_velocity=wave.speed;
      out.pressure=state.pressure_pa;
      out.carry(n,state.density*wave.speed,state.velocity,
                (state.energy_density+out.pressure)/state.density,state.fractions);
      out.speed=std::max(out.speed,state.sound_speed+std::abs(wave.speed));
      out.response={weight_p()*area*wave.derivative,0.};
      return true;
    }
    if(port.kind!=GasPortKind::pressure_outlet) return false;
    if(zones[z].response==OutletResponse::transonic) {
      if(!discharge(f,n,out.gas,out.outlet)) return false;
      out.pressure=out.outlet.pressure;
      out.response={area*out.outlet.derivative,0.};
      out.normal_velocity=out.outlet.speed;
      out.speed=std::max({out.speed,-out.gas.left_speed,out.gas.right_speed});
      return true;
    }
    if(zones[z].response==OutletResponse::isentropic) {
      double derivative{};
      const double mid=(centered || coupled)?p[f.p]:.5*(q.pressure_pa+p[f.p]);
      if(!isentropic_outlet(gas,port,n,q,u.mid,mid,out.gas,derivative,&out.normal_velocity)) return false;
      out.pressure=port.pressure_pa;
      out.response={(coupled?1.:.5)*area*derivative,0.};
      out.speed=std::max({out.speed,-out.gas.left_speed,out.gas.right_speed});
      return true;
    }
    // Static pressure controls the face. The pressure projection sets
    // normal speed even if the exterior reference gas is at rest.
    out.pressure=port.pressure_pa;
    // A prescribed static pressure has a one-sided incident acoustic
    // characteristic at every DIRK stage, including the explicit first trace.
    const double un=coupled ?
      dot(u.mid,n)+(p[f.p]-out.pressure)/(q.density*q.sound_speed) :
      dot(u.free,n)-tau*normal(f)/(area*q.density);
    out.normal_velocity=un;
    const auto& donor=un>=0.?q:port.reference;
    const double rho=donor.density*out.pressure/donor.pressure_pa;
    if(!(rho>0. && std::abs(un)<donor.sound_speed)) return false;
    const auto v=donor.velocity;
    const double change=un-dot(v,n);
    const Real3 flow{v.x+change*n.x,v.y+change*n.y,v.z+change*n.z};
    const double h=(donor.energy_density+donor.pressure_pa)/donor.density-.5*dot(v,v);
    out.carry(n,rho*un,flow,h+.5*dot(flow,flow),donor.fractions);
    out.response=coupled ? PressureResponse{area*rho/(q.density*q.sound_speed),0.} :
                             pressure_end(f.face,weight_p()*tau*rho/q.density,true);
    out.speed=std::max(out.speed,std::abs(un)+donor.sound_speed);
    return true;
  }
};

}  // namespace hundun::detail::metric
