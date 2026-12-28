// SPDX-License-Identifier: Apache-2.0
#include "flow_diffusion_detail.hpp"

#include "discrete_cartesian_detail.hpp"
#include "ibm.hpp"
#include "linsys_equation_detail.hpp"
#include "thermo_diffusion_detail.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace hundun::detail {
namespace {
constexpr Status kBinding{StatusCode::invalid_plan,1461U};
constexpr Status kSample{StatusCode::numerical_failure,1462U};

struct NormalJump {
  double spacing;
  bool mapped() const noexcept { return false; }
  double operator()(std::size_t, double jump) const noexcept { return jump/spacing; }
};

int coordinate(Int3 cell, unsigned a) noexcept {
  return a==0 ? cell.x : a==1 ? cell.y : cell.z;
}
Int3 shifted(Int3 cell, unsigned a, int step) noexcept {
  (a==0 ? cell.x : a==1 ? cell.y : cell.z)+=step;
  return cell;
}

// Widths, including wrapped periodic widths, have a single authority on
// both patches. Subtracting shifted centre positions can lose low bits.
struct NormalMetric {
  double right, spacing;
  double mean(double lo, double hi) const noexcept {
    return right==.5 ? .5*(lo+hi) : (1.-right)*lo+right*hi;
  }
};
NormalMetric normal_metric(const CartesianKernelPlan& kernels,
                           CartesianAxis axis, int j) noexcept {
  if (kernels.geometry_kind()==GeometryKind::uniform)
    return {.5,kernels.metric(static_cast<unsigned>(axis)).uniform_width};
  const double dl=cell_width(kernels,axis,j-1);
  const double dr=cell_width(kernels,axis,j);
  return {dl/(dl+dr),.5*(dl+dr)};
}
}

double GasDiffusion::temperature(CartesianAxis axis, int normal,
                                  double lo,double hi) const noexcept {
  return normal_metric(*kernels_,axis,normal).mean(lo,hi);
}

bool GasDiffusion::workspace_bytes(std::size_t faces, std::size_t ns,
                                    std::size_t& bytes) noexcept {
  if (!ns || ns>kTransportedScalarLimit) return false;
  // Bound the fluid index list by the complete face count, including
  // covered and external faces. Reserve once and reuse across all steps.
  const auto per_face=ns*sizeof(double)+sizeof(Int3);
  const auto scratch=ns*(3*sizeof(FaceFieldView)+sizeof(ConstFieldView))+
                     (8*ns+6)*sizeof(double);
  if (faces>(std::numeric_limits<std::size_t>::max()-scratch)/per_face) return false;
  bytes=faces*per_face+scratch;
  return true;
}

Status GasDiffusion::bind(GasPhaseView gas, const SpeciesEquationPlan& species,
    const CartesianKernelPlan& kernels, Int3 global, const std::array<bool,3>& periodic,
    const EBTopology* topology) {
  if (kernels_ || !gas || !kernels.fingerprint() || !species.fingerprint() ||
      species.size()!=gas.independent.size) return kBinding;
  const std::size_t ns=species.size(), n=ns+1;
  const auto& w=gas.identity->molecular_weights_kg_per_kmol;
  if (w.size()!=n) return kBinding;
  gas_=gas;
  kernels_=&kernels;
  weights_.resize(n);
  sc_t_=species.spec(0)->turbulent_schmidt;
  if (!(sc_t_>0.) || !std::isfinite(sc_t_)) return kBinding;
  std::vector<bool> seen(n);
  for (std::size_t k=0; k<n; ++k) {
    if (k<ns && species.spec(k)->turbulent_schmidt!=sc_t_) return kBinding;
    const auto i=k<ns ? gas.independent.data[k] : gas.closure;
    if (i>=n || seen[i] || !(w[i]>0.) || !std::isfinite(w[i])) return kBinding;
    seen[i]=true;
    weights_[k]=w[i];
  }
  composition_.resize(ns);
  left_.resize(ns); right_.resize(ns); mean_.resize(n); raw_.resize(n);
  diffusion_.resize(n); query_y_.resize(n); query_d_.resize(n);

  const auto start=kernels.patch_begin();
  for (unsigned a=0; a<3; ++a) {
    const auto axis=static_cast<CartesianAxis>(a);
    const auto size=shifted(kernels.cells(),a,1);
    const auto sy=std::size_t(size.x), sz=sy*size.y;
    if (!sz || std::size_t(size.z)>mass_[a].max_size()/ns/sz) return kBinding;
    const auto count=sz*size.z;
    mass_[a].assign(ns*count,0.);
    fluid_[a].reserve(count);
    view_[a].resize(ns);
    for (std::size_t k=0; k<ns; ++k) {
      auto* data=mass_[a].data()+k*count;
      view_[a][k]={data,size,sy,sz,axis,reinterpret_cast<std::uintptr_t>(data),
                   kernels.fingerprint()};
    }
    // Prebind an identical left/right stencil on each copy of an MPI face.
    // The outer supply and pressure ports carry advective species only.
    // Neither an exterior ghost nor a solid slot is an EOS sample.
    for (int z=0; z<size.z; ++z) for (int y=0; y<size.y; ++y)
      for (int x=0; x<size.x; ++x) {
        const Int3 face{x,y,z}, high{x+start.x,y+start.y,z+start.z};
        if (!periodic[a] && (coordinate(high,a)==0 ||
                             coordinate(high,a)==coordinate(global,a))) continue;
        if (topology && (!topology->is_fluid_global(high) ||
                         !topology->is_fluid_global(shifted(high,a,-1)))) continue;
        fluid_[a].push_back(face);
      }
  }
  return {};
}

Status GasDiffusion::update(const EquationStateView& state,
                            const EquationMaterialView& material) noexcept {
  if (!kernels_) return kBinding;
  ready_=false;
  summary_={};
  const auto cells=kernels_->cells();
  const auto valid=[&](ConstFieldView field) {
    return valid_cell_view(field,cells,0U,1U,1U);
  };
  if (!valid(state.temperature.trial) || !valid(state.pressure_perturbation.trial) ||
      !valid(material.molecular_viscosity) || !valid(material.effective_viscosity) ||
      !state.independent_species.data || state.independent_species.size!=composition_.size())
    return kBinding;
  for (std::size_t k=0; k<composition_.size(); ++k) {
    composition_[k]=state.independent_species.data[k].trial;
    if (!valid(composition_[k])) return kBinding;
  }
  for (unsigned a=0; a<3; ++a)
    for (const auto& face:fluid_[a]) {
      const auto status=evaluate(state,material,a,face);
      if (!status) return status;
    }
  ready_=true;
  return {};
}

Status GasDiffusion::evaluate(const EquationStateView& state,
    const EquationMaterialView& material, unsigned a, Int3 r) noexcept {
  const auto l=shifted(r,a,-1);
  const auto axis=static_cast<CartesianAxis>(a);
  const auto m=normal_metric(*kernels_,axis,coordinate(r,a));
  const auto mean=[&](double lo,double hi) { return m.mean(lo,hi); };
  const double area=face_area(*kernels_,axis,r);
  const auto pressure=[&](Int3 c) {
    return state.eos_pressure(state.pressure_reference,
                              state.pressure_perturbation.trial.unchecked(c,0));
  };
  const auto eddy=[&](Int3 c) {
    const double mu=material.molecular_viscosity.unchecked(c,0);
    const double mut=material.effective_viscosity.unchecked(c,0)-mu;
    return mut<0. && mut>-1.e-12*std::max(1.,mu) ? 0. : mut;
  };
  const double pl=pressure(l), pr=pressure(r);
  const double t=mean(state.temperature.trial.unchecked(l,0),
                      state.temperature.trial.unchecked(r,0));
  const double mut=mean(eddy(l),eddy(r));
  if (!(pl>0. && pr>0. && t>0. && mut>=0.) || !std::isfinite(mut)) return kSample;
  const auto ns=composition_.size();
  for (std::size_t k=0; k<ns; ++k) {
    left_[k]=composition_[k].unchecked(l,0);
    right_[k]=composition_[k].unchecked(r,0);
  }
  if (!diffusion_composition(ns,left_.data(),right_.data(),m.right,mean_.data()))
    return kSample;
  portable::GasSample sample;
  const auto status=gas_.sample_diffusion(mean(pl,pr),t,{mean_.data(),ns},
      {query_y_.data(),ns+1},{query_d_.data(),ns+1},{diffusion_.data(),ns+1},sample);
  if (!status) return status;
  const double drift=mixture_diffusion_flux(ns,weights_.data(),diffusion_.data(),
      {left_.data(),pl},{right_.data(),pr},NormalJump{m.spacing},
      sample.density_kg_per_m3,m.right,mean_.data(),raw_.data());
  double sum{}, sgs{};
  for (std::size_t k=0; k<ns; ++k) {
    const double jt=-mut*(right_[k]-left_[k])/(m.spacing*sc_t_);
    sgs+=jt;
    const double j=barycentric_flux(raw_[k]+jt,mean_[k],drift);
    if (!std::isfinite(j)) return kSample;
    sum+=j;
    view_[a][k].unchecked(r)=j*area;
    summary_.max_mass_flux=std::max(summary_.max_mass_flux,std::abs(j));
  }
  // Audit the independent expression for the closure before imposing
  // J_dep = -sum(J_ind) in the enthalpy and species balances.
  const double defect=sum+barycentric_flux(raw_[ns]-sgs,mean_[ns],drift);
  if (!std::isfinite(defect)) return kSample;
  summary_.max_defect=std::max(summary_.max_defect,std::abs(defect));
  summary_.max_raw_sum=std::max(summary_.max_raw_sum,std::abs(drift));
  ++summary_.faces;
  return {};
}

double GasDiffusion::source(std::size_t k, Int3 c) const noexcept {
  long double rate{};
  for (unsigned a=0; a<3; ++a) {
    const auto& q=view_[a][k];
    rate+=static_cast<long double>(q.unchecked(c))-q.unchecked(shifted(c,a,1));
  }
  return static_cast<double>(rate/cell_volume(*kernels_,c));
}

}  // namespace hundun::detail
