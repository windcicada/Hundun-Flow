// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "combustion.hpp"
#include "supersonic_reaction_detail.hpp"
#include "supersonic_transport_detail.hpp"

#include <algorithm>
#include <cmath>

namespace hundun::detail {

// The source, transport and fractions have the same species order, with
// the closure last. Only the independent fractions are stored in the gas.
// Consume the diffusion view before any other property query can reuse it.
inline bool reacting_fraction(const ReactionSite& cell,const GasPrimitive& q,
                              const double* rates,double coefficient,double& fraction) noexcept {
  fraction=0.;
  if(!cell.transport || !(cell.volume>0.) || !(cell.density>0.)) return false;
  const auto& tr=*cell.transport;
  const auto ns=q.fractions.size;
  MolecularTransportState molecular;
  double rho{};
  if(!tr.properties(q.pressure_pa,q.temperature_k,{q.fractions.data,ns},molecular,rho))
    return false;
  const auto* coefficients=tr.mixture_diffusion()?&tr.mechanism->diffusivities():nullptr;
  if(coefficients?coefficients->size()!=ns+1:!tr.molecular_schmidt) return false;
  double diffusion{},consumed{},consumption{},sum{},balance{},scale{};
  for(std::size_t i=0;i<=ns;++i) {
    const double y=i<ns?q.fractions.data[i]:std::max(0.,1.-sum);
    if(!(y>=0.) || !std::isfinite(rates[i])) return false;
    sum+=y;
    scale+=std::abs(rates[i]);
    balance+=rates[i];
    if(coefficients) {
      const double value=(*coefficients)[i];
      if(!(value>=0. && std::isfinite(value))) return false;
      diffusion+=y*value;
    }
    if(rates[i]<0.) {
      consumed+=cell.density*y;
      consumption-=rates[i];
    }
  }
  if(std::abs(sum-1.)>2.e-12 || std::abs(balance)>1.e-12+1.e-10*scale) return false;
  if(!coefficients) diffusion=molecular.viscosity/(cell.density*(*tr.molecular_schmidt));
  if(consumption==0.) return scale==0.;
  const auto result=combustion::evaluate_pasr_reacting_fraction(
    {std::cbrt(cell.volume),diffusion,cell.eddy/cell.density,
     tr.turbulence.turbulent_schmidt,coefficient},consumed/consumption);
  fraction=result.kappa;
  return result.status==combustion::PasrReactingFractionStatus::success;
}

}  // namespace hundun::detail
