// SPDX-License-Identifier: Apache-2.0
#include "supersonic_blocks_detail.hpp"

#include <algorithm>
#include <cmath>

namespace hundun::detail {
namespace {

// m^3/s coefficients are divided by the receiving volume only after
// summing all faces. A single bound serves both cells at a shared face.
struct Diffusivity {
  double mu{},scalar{};  // m^2/s

  void sample(const GasTransport& tr,const metric::FaceMaterial& m,
              const GasFace& a,const GasFace& b) noexcept {
    const double inv=1./std::min(a.density,b.density);
    const auto cv=[](const GasFace& v) {
      return (v.gamma-1.)*v.temperature_k/v.pressure_pa;
    };
    mu=m.molecular.viscosity*inv;
    scalar=m.molecular.conductivity*std::max(cv(a),cv(b));
    if(tr.molecular_schmidt) scalar=std::max(scalar,mu/ *tr.molecular_schmidt);
    for(std::size_t k=0;k<m.diffusivity.size;++k)
      scalar=std::max(scalar,inv*m.density*m.diffusivity.data[k]);
  }

  double rate(const metric::Face& f,double l,bool wall) const noexcept {
    const double area=std::sqrt(metric::dot(f.area,f.area));
    // Absolute row sum of the split normal derivative plus a bound
    // on the transverse terms of the symmetric deviatoric stress.
    // A prescribed wall value contributes just one centre coefficient.
    const double split=(wall?1.:2.)*f.coefficient+
                       std::sqrt(metric::dot(f.remainder,f.remainder))*l;
    const double viscous=mu*((4./3.)*split+area*l);
    return wall?viscous:std::max(viscous,scalar*split);
  }
};

}  // namespace

// Step-start estimate only. Use the rates from the actual face properties
// at every RK stage, including after either a retry or a chemical half-step.
bool BlockSlopes::estimate(const BlockRun& s,const GasTransport& tr,int p,
                           double& rate) const noexcept {
  const auto& a=s.face[p];
  metric::FaceMaterial m;
  if(!metric::sample_face(tr,a.pressure_pa,a.temperature_k,a.fractions,m)) return false;
  Diffusivity d;
  d.sample(tr,m,a,a);
  const auto& b=s.mesh.grid;
  const double l=bound[s.slot[p]];
  for(int side=0;side<6;++side) {
    const int q=p+b.step(side);
    if(!b.wet[q] && s.ports.slot[q]>=0) continue;
    metric::Face f;
    if(!b.face(p,side,f)) return false;
    rate+=d.rate(f,l,!b.wet[q]);
  }
  return std::isfinite(rate) && rate>=0.;
}

bool BlockSlopes::interior(const BlockRun& s,const SupersonicGas& gas,GasTransport& tr,
                           const metric::Panel& f,GasFlux& flux,double& rate) const noexcept {
  const auto a=view(s,f.p),b=view(s,f.q);
  const double w=metric::weight(s.mesh.grid,f);
  const double l=(1.-w)*bound[s.slot[f.p]]+w*bound[s.slot[f.q]];
  const auto done=metric::add_viscous(gas,f.face,w,a,b,tr,flux,
      [&](double p,double t,Span<const double> y,metric::FaceMaterial& m) {
        const auto status=metric::sample_face(tr,p,t,y,m);
        if(status) {
          Diffusivity d;
          d.sample(tr,m,a.state,b.state);
          rate=d.rate(f.face,l,false);
        }
        return status;
      });
  return bool(done);
}

// Project only the normal viscous traction at a stationary slip wall.
// Tangential traction, wall work, heat and species transfer all vanish.
bool BlockSlopes::slip(const BlockRun& s,GasTransport& tr,const metric::Panel& f,
                       Real3 n,GasFlux& flux,double& rate) const noexcept {
  const auto a=view(s,f.p);
  auto w=a.state;
  const double un=metric::dot(w.velocity,n);
  w.velocity=metric::difference(w.velocity,{un*n.x,un*n.y,un*n.z});
  metric::FaceMaterial m;
  if(!metric::sample_face(tr,w.pressure_pa,w.temperature_k,w.fractions,m)) return false;
  const metric::ViscousCell wall{w,a.velocity};
  const double area=std::sqrt(metric::dot(f.face.area,f.face.area));
  const metric::NormalGradient d{f.face,a,wall,0.,1./area,area/f.face.coefficient};
  const double stress=metric::dot(metric::traction(d,m.molecular.viscosity),n);
  const Real3 tau{stress*n.x,stress*n.y,stress*n.z};
  flux.momentum=metric::difference(flux.momentum,tau);
  auto* load=tr.stage.walls.data()+5*f.side;
  for(unsigned j=0;j<3;++j) load[j]+=area*component(tau,j);
  Diffusivity local;
  local.mu=m.molecular.viscosity/w.density;
  rate=local.rate(f.face,bound[s.slot[f.p]],true);
  return std::isfinite(stress);
}
}  // namespace hundun::detail
