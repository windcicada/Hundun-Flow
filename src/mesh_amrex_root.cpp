// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_pdf_detail.hpp"
#include "pdf_mix_tcr_detail.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace hundun::detail {

// Moments transported with the carrier are only continuity evidence.
// Recompute the equation on the present, unmixed CV states every time.
bool GasHierarchy::pdf_root(const ax::Array4<double>& a,const PdfIndex& i,
                             double mass,double cd,double& kappa,double reserve) {
  namespace model=tcr::detail;
  const auto& p=input.amr.pdf;
  const int at=columns-4;
  const auto ns=std::size_t(width-5);
  const double rho=a(i,0);
  const double vote=a(i,at+1);
  const auto threshold=64.*std::numeric_limits<double>::epsilon()*rho;
  const bool known=a(i,at)>threshold && std::abs(vote)>threshold;
  const int sign=known?(vote>0.?1:-1):p.sign;
  auto& stats=pdf.roots;
  stats.cd+=mass*cd;
  stats.mass+=mass;
  stats.minimum=std::min(stats.minimum,cd);
  stats.maximum=std::max(stats.maximum,cd);
  for(int k=at;k<columns;++k) a(i,k)=0.;
  auto progress=[&](int f,double& value) {
    GasRecovery state{};
    auto& q=state.primitive;
    q.fractions={pdf.sample.data()+ns,ns};
    const Span<double> y{pdf.sample.data(),ns};
    auto u=f<0?cell(a,i,y):pdf_sample(a,i,sample_begin()+f*(width-4),y,reserve);
    if(f<0) u.energy_density-=reserve;
    if(!input.gas.recover(u,state)) return false;
    if(f<0) {
      double total{};
      for(std::size_t k=0;k<ns;++k) {
        pdf.mean[k]=q.fractions.data[k];
        total+=pdf.mean[k];
      }
      pdf.mean[ns]=1.-total;
    }
    value=0.;
    if(q.temperature_k<GasReaction::minimum_k || q.temperature_k>GasReaction::maximum_k)
      return true;
    if(!input.mechanism.production(q.pressure_pa,q.temperature_k,
                                    {q.fractions.data,ns},pdf.omega.data())) return false;
    value=pdf.omega[p.fuel];
    return std::isfinite(value);
  };
  double reference{};
  if(!progress(-1,reference)) return false;
  for(int f=0;f<p.fields;++f) if(!progress(f,pdf.rates[f])) return false;
  std::size_t indices[]{std::size_t(p.fuel),std::size_t(p.oxidizer)};
  model::ReactantMappingInput data{};
  data.revision=data.expected_revision={pdf.index-1,revision,1};
  data.composition_fingerprint=data.rate_composition_fingerprint=input.gas.thermo().fingerprint();
  data.mean_mass_fractions=pdf.mean.data();
  data.molecular_weights_kg_per_kmol=input.mechanism.weights().data();
  data.species_count=ns+1;
  data.reactant_indices=indices;
  data.reactant_count=2;
  data.field_progress_rates=pdf.rates.data();
  data.field_count=pdf.rates.size();
  data.psr_progress_rate=reference;
  data.weak_rate_absolute_threshold=p.weak;
  const auto mapped=model::ideal_gas_reactant_mole_fraction(data);
  // Weak and undefined states carry no sign into the following step.
  // Their ordinary IEM relaxation is reported separately from real roots.
  kappa=1.;
  if(mapped.status==model::Status::weak_denominator) ++stats.weak;
  else if(mapped.status!=model::Status::success) ++stats.unresolved;
  else {
    auto root=model::algebra(mapped.input);
    if(root.status==model::Status::branch_required) {
      root=model::algebra(mapped.input,sign);
      if(known) ++stats.continued;
      else ++stats.seeded;
    } else if(root.status==model::Status::success) {
      ++stats.single;
      if(known && root.selected_sign!=sign) ++stats.conflict;
    }
    if(root.status!=model::Status::success) ++stats.unresolved;
    else {
      kappa=root.control;
      const auto& x=mapped.input;
      const double error=std::abs((1.-x.eta)*kappa*kappa-kappa+x.eta*x.rate_ratio);
      if(!(error<1.e-11)) return false;
      stats.residual=std::max(stats.residual,error);
      a(i,at)=rho;
      a(i,at+1)=rho*root.selected_sign;
      a(i,at+2)=rho*root.signed_root;
      a(i,at+3)=rho*kappa;
    }
  }
  stats.kappa+=mass*kappa;
  return true;
}
}  // namespace hundun::detail
