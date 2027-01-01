// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "chem_activation.hpp"
#include "chem_material_detail.hpp"
#include "chem_pasr_detail.hpp"
#include "supersonic_step.hpp"

#include <algorithm>
#include <cstring>
#include <functional>
#include <vector>

namespace hundun::detail {

// One instance lives on the stack of one chemical half-step. It never
// crosses a retry, a change of partition ownership or a restart. The
// original small, local table still serves repeated sites within a box.
class ReactionWindow {
 public:
  void bind(const SupersonicGas& gas,const GasMechanism& model,GasTolerances controls,
            double interval,std::size_t n,const GasTransport* transport,
            unsigned progress=0,ReactionRange range={}) {
    if(gas_==&gas && model_==&model && transport_==transport && dt_==interval && n_==n &&
       progress_==progress && (!progress || (range_.minimum_k==range.minimum_k &&
       range_.maximum_k==range.maximum_k && range_.upper_inclusive==range.upper_inclusive)) &&
       controls_.relative==controls.relative && controls_.absolute==controls.absolute &&
       controls_.steps==controls.steps) return;
    gas_=&gas;
    model_=&model;
    transport_=transport;
    progress_=progress;
    range_=range;
    controls_=controls;
    dt_=interval;
    n_=n;
    // Each slot owns rho, rho*E, kinetic energy per mass, n independent
    // densities, and all n+1 *unblended* endpoint fractions.
    // PaSR also stores the molecular diffusivity and chemical time.
    stride_=4+2*n+(transport?2:0);
    constexpr std::size_t kDoubles=(8*1024*1024)/sizeof(double);
    std::size_t groups=4096;
    while(groups && stride_>kDoubles/(groups*kWays)) groups/=2;
    next_.assign(groups,0);
    data_.assign(groups*kWays*stride_,0.);
  }

  // A match requires the complete key. The index can only change which
  // solutions survive eviction, never the identity of a reusable state.
  bool fetch(const GasConserved& in,double kinetic,std::vector<double>& endpoint,
             PasrGas& material) {
    if(next_.empty()) return false;
    const auto hash=std::hash<double>{};
    auto key=hash(in.energy_density);
    auto add=[&](double x) { key^=hash(x)+0x9e3779b9U+(key<<6)+(key>>2); };
    add(in.density);
    add(kinetic);
    for(std::size_t k=0;k<n_;++k) add(in.species_density.data[k]);
    group_=key&(next_.size()-1);
    const auto* p=data_.data()+group_*kWays*stride_;
    for(unsigned i=0;i<kWays;++i,p+=stride_) {
      if(!p[0]) break;  // valid, active gas has positive density
      if(p[0]==in.density && p[1]==in.energy_density && p[2]==kinetic &&
         std::memcmp(p+3,in.species_density.data,n_*sizeof(double))==0) {
        std::copy_n(p+3+n_,n_+1,endpoint.data());
        if(transport_) material={p[stride_-2],p[stride_-1]};
        return true;
      }
    }
    return false;
  }

  // A miss is followed by one serial solve on this rank. No lookup
  // happens inside CVODE, and a failed solve publishes nothing.
  void insert(const GasConserved& in,double kinetic,const std::vector<double>& endpoint,
              const PasrGas& material) {
    if(next_.empty() || (transport_ && !(material.chemical_s>0.))) return;
    auto& way=next_[group_];
    auto* p=data_.data()+(group_*kWays+way)*stride_;
    p[0]=in.density;
    p[1]=in.energy_density;
    p[2]=kinetic;
    std::copy_n(in.species_density.data,n_,p+3);
    std::copy_n(endpoint.data(),n_+1,p+3+n_);
    if(transport_) {
      p[stride_-2]=material.diffusion;
      p[stride_-1]=material.chemical_s;
    }
    way=(way+1)%kWays;
  }

 private:
  static constexpr unsigned kWays=8;
  const SupersonicGas* gas_{};
  const GasMechanism* model_{};
  const GasTransport* transport_{};
  GasTolerances controls_{};
  double dt_{};
  unsigned progress_{};
  ReactionRange range_{};
  std::size_t n_{},stride_{},group_{};
  std::vector<unsigned char> next_;
  std::vector<double> data_;
};

}  // namespace hundun::detail
