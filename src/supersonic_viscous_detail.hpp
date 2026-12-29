// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "chem_material_detail.hpp"
#include "mesh_metric_detail.hpp"
#include "supersonic_face_detail.hpp"
#include "supersonic_transport_detail.hpp"
#include "thermo_diffusion_detail.hpp"

namespace hundun::detail::metric {

// Cell centred gas and physical gradients at the same stage. The entries
// of velocity are rows of grad(u). Mass and mole omit the closure species.
struct ViscousCell {
  const GasFace& state;
  std::array<Real3,3> velocity{};
  Real3 temperature{},pressure{};
  Span<const Real3> mass{},mole{};
  double eddy{}; // dynamic eddy viscosity, zero without LES
};

// One property query. The species views include closure last and must
// remain valid until this face is complete.
struct FaceMaterial {
  MolecularTransportState molecular{};
  double density{};
  Span<const double> weights{},diffusivity{};
};

inline Status sample_face(const GasTransport& tr,double p,double t,Span<const double> y,
                          FaceMaterial& m) noexcept {
  const auto status=tr.properties(p,t,y,m.molecular,m.density);
  if (status && tr.mixture_diffusion()) {
    const auto& w=tr.mechanism->weights();
    const auto& d=tr.mechanism->diffusivities();
    m.weights={w.data(),w.size()};
    m.diffusivity={d.data(),d.size()};
  }
  return status;
}

struct NormalGradient {
  const Face& face;
  const ViscousCell& a;
  const ViscousCell& b;
  double right,inverse_area,spacing;
  bool mapped() const noexcept { return true; }
  double mean(double x,double y) const noexcept {
    return right==.5?.5*(x+y):(1.-right)*x+right*y;
  }
  Real3 mean(Real3 x,Real3 y) const noexcept {
    return {mean(x.x,y.x),mean(x.y,y.y),mean(x.z,y.z)};
  }
  double normal(double jump,Real3 g) const noexcept {
    return gradient_flux(face,jump,g)*inverse_area;
  }
  double mass(std::size_t k) const noexcept {
    return normal(b.state.fractions.data[k]-a.state.fractions.data[k],
                  mean(a.mass.data[k],b.mass.data[k]));
  }
  // Slots: temperature, independent mole fractions, pressure.
  double operator()(std::size_t slot,double jump) const noexcept {
    if (!slot) return normal(jump,mean(a.temperature,b.temperature));
    return normal(jump,slot>a.state.fractions.size?mean(a.pressure,b.pressure):
                  mean(a.mole.data[slot-1],b.mole.data[slot-1]));
  }
};

inline Real3 traction(const NormalGradient& d,double viscosity) noexcept {
  const auto s=d.face.area;
  const Real3 n{s.x*d.inverse_area,s.y*d.inverse_area,s.z*d.inverse_area};
  const auto u=d.a.state.velocity,v=d.b.state.velocity;
  Real3 transpose{};
  double div{},slope[3]{};
  for (unsigned k=0;k<3;++k) {
    const auto g=d.mean(d.a.velocity[k],d.b.velocity[k]);
    slope[k]=d.normal(component(v,k)-component(u,k),g);
    // Replace only the normal derivative. The transpose and trace
    // need all three corrected rows, including transverse gradients.
    const double delta=slope[k]-dot(n,g);
    const Real3 row{g.x+delta*n.x,g.y+delta*n.y,g.z+delta*n.z};
    const double nk=component(n,k);
    div+=component(row,k);
    transpose.x+=nk*row.x; transpose.y+=nk*row.y; transpose.z+=nk*row.z;
  }
  const double trace=(2./3.)*div;
  return {viscosity*(slope[0]+transpose.x-trace*n.x),
          viscosity*(slope[1]+transpose.y-trace*n.y),
          viscosity*(slope[2]+transpose.z-trace*n.z)};
}

// Retain the same face coefficients for the stability estimate.
struct EddyTransport {
  double viscosity{},conductivity{};
};

// Per unit physical area from a to b. Only interior fluid faces are valid.
// Use the existing transport plan's composition and flux buffers per lane.
template<class Sample>
[[nodiscard]] Status add_viscous(const SupersonicGas& gas,const Face& face,double right,
                                 const ViscousCell& a,const ViscousCell& b,
                                 GasTransport& tr,GasFlux& flux,Sample sample,
                                 EddyTransport* eddy=nullptr) noexcept {
  constexpr Status failure{StatusCode::numerical_failure,870U};
  const double area=std::sqrt(dot(face.area,face.area));
  const auto& l=a.state;
  const auto& r=b.state;
  const auto ns=flux.species.size;
  if (!(right>=0. && right<=1. && area>0. && face.coefficient>0.) ||
      !std::isfinite(area) || ns!=gas.thermo().independent_species_count() ||
      l.fractions.size!=ns || r.fractions.size!=ns ||
      tr.composition.size()!=ns+1 || tr.mass_flux.size()!=ns+1 ||
      (ns && (!flux.species.data || !l.fractions.data || !r.fractions.data))) return failure;
  const NormalGradient d{face,a,b,right,1./area,area/face.coefficient};
  auto* y=tr.composition.data();
  if (!diffusion_composition(ns,l.fractions.data,r.fractions.data,right,y)) return failure;
  const double t=d.mean(l.temperature_k,r.temperature_k);
  const double p=d.mean(l.pressure_pa,r.pressure_pa);
  FaceMaterial m{};
  auto status=sample(p,t,Span<const double>{y,ns},m);
  if (!status) return status;
  const double mu=m.molecular.viscosity,mut=tr.les()?d.mean(a.eddy,b.eddy):0.;
  double turbulent_k{};
  if (mut>0.) {
    double h{},cp{},mix{};
    status=gas.thermo().mixture_enthalpy(t,{y,ns},h,cp,mix);
    if (!status) return status;
    turbulent_k=eddy_conductivity(cp,mut,tr.turbulence.turbulent_prandtl);
  }
  if (eddy) *eddy={mut,turbulent_k};
  const Real3 strain=traction(d,1.);
  const Real3 tau{(mu+mut)*strain.x,(mu+mut)*strain.y,(mu+mut)*strain.z};
  const double dt=d(0,r.temperature_k-l.temperature_k);
  double energy=-dot(d.mean(l.velocity,r.velocity),tau)-
      (m.molecular.conductivity+turbulent_k)*dt;
  if (tr.track_energy) {
    auto& k=tr.stage.kinetic;
    const double loss=area*dot(difference(r.velocity,l.velocity),strain);
    k.molecular+=mu*loss;
    k.subgrid+=mut*loss;
    k.viscosity=std::max(k.viscosity,mut);
    k.heat=std::max(k.heat,std::abs(turbulent_k*dt));
  }

  double* j=tr.mass_flux.data();
  const bool common=tr.molecular_schmidt.has_value();
  const bool mixture=!common && m.diffusivity.size;
  auto gradients=[&](Span<const Real3> g) { return g.data && g.size==ns; };
  if (ns && (!mixture || mut>0.) && (!gradients(a.mass) || !gradients(b.mass))) return failure;
  auto& peak=tr.stage.kinetic.species;
  double drift{},turbulent_sum{};
  if (!ns) j[0]=0.;
  else if (common) {
    const double gamma=schmidt_coefficient(mu,mut,*tr.molecular_schmidt,
                                            tr.turbulence.turbulent_schmidt);
    j[ns]=0.;
    for (std::size_t k=0;k<ns;++k) {
      const double dy=d.mass(k);
      j[k]=-gamma*dy;
      j[ns]-=j[k];
      if (mut>0.) {
        const double sgs=-mut*dy/tr.turbulence.turbulent_schmidt;
        peak=std::max(peak,std::abs(sgs));
        turbulent_sum+=sgs;
      }
    }
  } else if (mixture) {
    if (!gradients(a.mole) || !gradients(b.mole) || m.weights.size!=ns+1 ||
        m.diffusivity.size!=ns+1 || !m.weights.data || !m.diffusivity.data ||
        !(m.density>0.)) return failure;
    drift=mixture_diffusion_flux(ns,m.weights.data,m.diffusivity.data,
        {l.fractions.data,l.pressure_pa},{r.fractions.data,r.pressure_pa},d,
        m.density,right,y,j);
  } else {
    if (tr.inverse_sc.size()!=ns+1) return failure;
    double sum{};
    for (std::size_t k=0;k<=ns;++k) {
      const double dy=k==ns?-sum:d.mass(k);
      sum+=dy;
      j[k]=-mu*tr.inverse_sc[k]*dy;
      drift+=j[k];
    }
  }
  // Molecular drift includes the dependent species. SGS uses mass gradients,
  // even for a mole-gradient molecular law. Common Schmidt already includes it.
  if (mut>0. && !common) {
    for (std::size_t k=0;k<ns;++k) {
      const double sgs=-mut*d.mass(k)/tr.turbulence.turbulent_schmidt;
      j[k]+=sgs;
      j[ns]-=sgs;
      peak=std::max(peak,std::abs(sgs));
      turbulent_sum+=sgs;
    }
  }
  peak=std::max(peak,std::abs(turbulent_sum));
  j[ns]=barycentric_flux(j[ns],y[ns],drift);
  double residual=j[ns],enthalpy{};
  for (std::size_t k=0;k<ns;++k) {
    j[k]=barycentric_flux(j[k],y[k],drift);
    double dh{};
    status=gas.thermo().independent_species_enthalpy_difference(k,t,dh);
    if (!status) return status;
    residual+=j[k];
    enthalpy+=dh*j[k];
  }
  energy+=enthalpy;
  if (!finite(tau) || !std::isfinite(flux.energy+energy) || !std::isfinite(residual))
    return failure;
  auto& stage=tr.stage;
  stage.mass_defect=std::max(stage.mass_defect,std::abs(residual));
  stage.enthalpy_flux=std::max(stage.enthalpy_flux,std::abs(enthalpy));
  stage.correction=std::max(stage.correction,std::abs(drift));
  flux.momentum=difference(flux.momentum,tau);
  flux.energy+=energy;
  for (std::size_t k=0;k<ns;++k) flux.species.data[k]+=j[k];
  return {};
}

[[nodiscard]] inline Status add_viscous(const SupersonicGas& gas,const Face& face,double right,
                                        const ViscousCell& a,const ViscousCell& b,
                                        GasTransport& tr,GasFlux& flux) noexcept {
  return add_viscous(gas,face,right,a,b,tr,flux,
      [&](double p,double t,Span<const double> y,FaceMaterial& m) {
        return sample_face(tr,p,t,y,m);
      });
}

}  // namespace hundun::detail::metric
