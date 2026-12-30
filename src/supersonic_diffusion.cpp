// SPDX-License-Identifier: Apache-2.0
#include "supersonic_blocks_detail.hpp"
#include "bc_viscous_detail.hpp"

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

  void add(const GasTransport& tr,const GasFace& a,const GasFace& b,
           metric::EddyTransport eddy) noexcept {
    const auto cv=[](const GasFace& v) {
      return (v.gamma-1.)*v.temperature_k/v.pressure_pa;
    };
    const double nu=eddy.viscosity/std::min(a.density,b.density);
    mu+=nu;
    const double mass=a.fractions.size?nu/tr.turbulence.turbulent_schmidt:0.;
    scalar+=std::max(mass,eddy.conductivity*std::max(cv(a),cv(b)));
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
  double fixed=-1.,sampled_k=-1.;
  for(int side=0;side<6;++side) {
    const int q=p+b.step(side);
    if(!b.wet[q] && s.ports.zone(p,side)>=0) continue;
    metric::Face f;
    if(!b.face(p,side,f)) return false;
    if(b.wet[q] || !s.ports.wall(p,side).no_slip) {
      auto local=d;
      double sensitivity=l;
      if(b.wet[q] && tr.les()) {
        const double w=metric::weight(b,{p,q,side,f});
        const double mut=(1.-w)*eddy[s.slot[p]]+w*eddy[s.slot[q]];
        if(!(w>=0. && w<=1.) || !std::isfinite(mut)) return false;
        const double cv= a.pressure_pa/((a.gamma-1.)*a.temperature_k*a.density);
        local.add(tr,a,a,{mut,eddy_conductivity(cv*a.gamma,mut,tr.turbulence.turbulent_prandtl)});
        sensitivity=(1.-w)*l+w*bound[s.slot[q]];
      }
      rate+=local.rate(f,sensitivity,!b.wet[q]);
      continue;
    }
    // The centre diffusivities have already been consumed. A new query
    // at Tw can overwrite the per-lane diffusion array.
    const auto t=s.ports.wall(p,side).temperature_k;
    if(t!=sampled_k) {
      sampled_k=t;
      auto material=m.molecular;
      double unused{};
      if(t>0. && !tr.properties(a.pressure_pa,t,a.fractions,material,unused)) return false;
      fixed=std::max((4./3.)*material.viscosity/a.density,
          t>0.?material.conductivity*(a.gamma-1.)*a.temperature_k/a.pressure_pa:0.);
    }
    rate+=fixed*f.coefficient;
  }
  return std::isfinite(rate) && rate>=0.;
}

bool BlockSlopes::interior(const BlockRun& s,const SupersonicGas& gas,GasTransport& tr,
                           const metric::Panel& f,GasFlux& flux,double& rate) const noexcept {
  const auto a=view(s,f.p),b=view(s,f.q);
  const double w=metric::weight(s.mesh.grid,f);
  const double l=(1.-w)*bound[s.slot[f.p]]+w*bound[s.slot[f.q]];
  metric::EddyTransport turbulent;
  Diffusivity d;
  const auto done=metric::add_viscous(gas,f.face,w,a,b,tr,flux,
      [&](double p,double t,Span<const double> y,metric::FaceMaterial& m) {
        const auto status=metric::sample_face(tr,p,t,y,m);
        if(status) d.sample(tr,m,a.state,b.state);
        return status;
      },&turbulent);
  if(!done) return false;
  if(tr.les()) d.add(tr,a.state,b.state,turbulent);
  rate=d.rate(f.face,l,false);
  return true;
}

// The physical flux carries the load and heat once. The diagnostic
// integral below only records their viscous and conductive parts.
bool BlockSlopes::wall(const BlockRun& s,GasTransport& tr,const metric::Panel& f,
                       Real3 n,GasFlux& flux,double& rate) const noexcept {
  const auto a=view(s,f.p);
  const double area=std::sqrt(metric::dot(f.face.area,f.face.area));
  auto* load=tr.stage.walls.data()+5*f.side;
  const auto& condition=s.ports.wall(f.p,f.side);
  if(condition.no_slip) {
    metric::WallDiffusion out;
    if(!metric::add_no_slip(f.face,a,condition.temperature_k,tr,flux,out)) return false;
    for(unsigned j=0;j<3;++j) load[j]+=area*component(out.traction_pa,j);
    load[3]+=area*out.heat_in_w_m2;
    rate=area*out.rate_m_s;
    return true;
  }
  // At a slip wall retain only the normal viscous stress.
  auto w=a.state;
  const double un=metric::dot(w.velocity,n);
  w.velocity=metric::difference(w.velocity,{un*n.x,un*n.y,un*n.z});
  metric::FaceMaterial m;
  if(!metric::sample_face(tr,w.pressure_pa,w.temperature_k,w.fractions,m)) return false;
  const metric::ViscousCell wall{w,a.velocity};
  const metric::NormalGradient d{f.face,a,wall,0.,1./area,area/f.face.coefficient};
  const double stress=metric::dot(metric::traction(d,m.molecular.viscosity),n);
  const Real3 tau{stress*n.x,stress*n.y,stress*n.z};
  flux.momentum=metric::difference(flux.momentum,tau);
  for(unsigned j=0;j<3;++j) load[j]+=area*component(tau,j);
  Diffusivity local;
  local.mu=m.molecular.viscosity/w.density;
  rate=local.rate(f.face,bound[s.slot[f.p]],true);
  return std::isfinite(stress);
}
}  // namespace hundun::detail
