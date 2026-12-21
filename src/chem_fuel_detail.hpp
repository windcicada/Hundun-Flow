// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "data_feed_detail.hpp"
#include "portable.hpp"
#include <cstdio>
#include <numeric>

namespace hundun::detail {

// Gas rows are mass fractions. Convert each specific mole threshold once,
// before any cell is visited. A species in several feeds occurs only once.
struct FuelMap {
  struct Component {
    std::size_t index;
    double mass_limit;
  };
  std::vector<Component> components;
  std::vector<double> reference;
  const char* origin = "none";

  bool active(const double* y) const noexcept {
    for (const auto& c : components)
      if (y[c.index] > c.mass_limit) return true;
    return false;
  }
  bool contains(std::size_t k) const noexcept {
    for (const auto& c : components) if (c.index == k) return true;
    return false;
  }
  std::size_t bytes() const noexcept {
    return components.capacity()*sizeof(Component)+reference.capacity()*sizeof(double);
  }

  // Elemental oxygen demand for the CHO Bilger convention, kmol/kg.
  static double beta(const portable::GasIdentity& gas, std::size_t k) noexcept {
    const auto n=gas.element_names.size();
    double value=0;
    for (std::size_t j=0;j<n;++j) {
      const auto& e=gas.element_names[j];
      const double factor=e=="C" ? 2. : e=="H" ? .5 : e=="O" ? -1. : 0.;
      value+=factor*gas.element_counts[k*n+j]/gas.molecular_weights_kg_per_kmol[k];
    }
    return value;
  }
  // The oxidizer reference is supplied by the TCR model. The stream
  // includes all diluents, even when none of them activates a reactor.
  bool bilger(const portable::GasIdentity& gas, std::vector<double>& weights,
              double& offset) const {
    if (reference.empty() || reference.size()!=gas.species_names.size()) return false;
    weights.resize(reference.size());
    for (std::size_t k=0;k<weights.size();++k) weights[k]=beta(gas,k);
    const double scale=std::inner_product(weights.begin(),weights.end(),reference.begin(),0.)+offset;
    if (!std::isfinite(scale) || scale<=0.) return false;
    for (double& w:weights) w/=scale;
    offset/=scale;
    return true;
  }

  // The legacy two-stream patch protocol encodes a pure fuel endpoint
  // at Z=1 and an oxidizer endpoint at Z=0. Never infer from species order.
  static bool endpoints(const ValidatedModel& model, const portable::GasIdentity& gas,
                        std::size_t& fuel) {
    if (!model.patch_inlets) return false;
    bool oxidizer=false,marker=false;
    const auto& names=gas.species_names;
    std::vector<bool> transported(names.size());
    for (const auto& scalar:model.transported_scalars) {
      if (scalar.role==TransportedScalarRole::passive_scalar) {
        if (scalar.stable_name!="Z") return false;
        marker=true;
        continue;
      }
      auto it=std::find(names.begin(),names.end(),scalar.stable_name);
      if (it==names.end()) return false;
      transported[it-names.begin()]=true;
    }
    if (!marker || std::count(transported.begin(),transported.end(),false)!=1) return false;
    const auto closure=static_cast<std::size_t>(std::find(transported.begin(),transported.end(),false)-transported.begin());
    for (const auto& patch:model.patch_inlets->patches) {
      const auto& bc=patch.boundary;
      if (bc.flow_kind!=BoundaryKind::mass_flow_inlet && bc.flow_kind!=BoundaryKind::velocity_inlet)
        continue;
      std::size_t pure=SIZE_MAX, count=0;
      double z=-1., sum=0., demand=0.;
      for (const auto& scalar:bc.scalars) {
        if (scalar.kind!=ScalarBoundaryKind::dirichlet) return false;
        if (scalar.stable_name=="Z") { z=scalar.value; continue; }
        const auto it=std::find(names.begin(),names.end(),scalar.stable_name);
        if (it==names.end()) return false;
        const auto k=static_cast<std::size_t>(it-names.begin());
        ++count;
        if (scalar.value==1.) pure=k;
        sum+=scalar.value;
        demand+=scalar.value*beta(gas,k);
      }
      if (count+1!=names.size() || sum>1.) return false;
      demand+=(1.-sum)*beta(gas,closure);
      if (sum==0.) pure=closure;
      if (z==0. && demand<0.) { oxidizer=true; continue; }
      if (z!=1. || pure==SIZE_MAX || demand<=0. ||
          (fuel!=SIZE_MAX && fuel!=pure)) return false;
      fuel=pure;
    }
    return oxidizer && fuel!=SIZE_MAX;
  }

  // An unambiguous liquid asset may be the only source of vapor.
  // An explicit list must include that vapor when it is combustible.
  const char* bind(const ValidatedModel& model, const portable::GasIdentity& gas,
                   std::size_t vapor, bool required, bool dynamic) {
    *this={};
    const auto& names=gas.species_names;
    const auto& w=gas.molecular_weights_kg_per_kmol;
    const auto& feeds=model.reaction.fuels;
    if (w.size()!=names.size() || gas.element_counts.size()!=names.size()*gas.element_names.size())
      return "incomplete gas identity";
    if (vapor!=SIZE_MAX && vapor>=names.size()) return "invalid evaporation species";
    const bool liquid_fuel=vapor!=SIZE_MAX && beta(gas,vapor)>0.;
    if (feeds.empty()) {
      if (model.reaction.unscreened) {
        for (std::size_t i=0;i<names.size();++i)
          if (beta(gas,i)>0.) return "screen=none requires a non-fuel mechanism";
        return required ? "a fuel reference is required" : nullptr;
      }
      std::size_t k=SIZE_MAX;
      if (endpoints(model,gas,k)) {
        if (liquid_fuel && vapor!=k)
          return "declare both the gaseous pilot and evaporating fuel in reaction.fuels";
        origin=liquid_fuel ? "pure-Z-endpoint+evaporation" : "pure-Z-endpoint";
      } else if (liquid_fuel) {
        // A separate or mixed gas injection still needs an explicit list.
        if (model.patch_inlets)
          for (const auto& patch:model.patch_inlets->patches) {
            const auto& bc=patch.boundary;
            if (bc.flow_kind!=BoundaryKind::mass_flow_inlet && bc.flow_kind!=BoundaryKind::velocity_inlet)
              continue;
            for (const auto& scalar:bc.scalars)
              if (scalar.stable_name=="Z" && scalar.kind==ScalarBoundaryKind::dirichlet &&
                  scalar.value>0.) return "declare the gas and liquid streams in reaction.fuels";
          }
        k=vapor;
        origin="evaporation";
      } else {
        if (!required) return nullptr;
        return "supply reaction.fuels with basis, composition, combustibles and minimum_kmol_per_kg";
      }
      if (k>=names.size() || !(beta(gas,k)>0.)) return "invalid combustible endpoint";
      reference.assign(names.size(),0.);
      reference[k]=1.;
      components.push_back({k,dynamic ? 0. : 1e-16*w[k]});
      return nullptr;
    }
    origin="reaction.fuels";
    std::vector<double> mass;
    bool chosen=false, different=false;
    for (const auto& feed:feeds) {
      if (!feed_mass(feed,names,w,mass) || !feed.minimum_kmol_per_kg ||
          !std::isfinite(*feed.minimum_kmol_per_kg) || *feed.minimum_kmol_per_kg<0.)
        return "invalid feed composition, units or activation threshold";
      if (feed.bilger_reference && chosen) return "multiple Bilger references";
      if (reference.empty() || feed.bilger_reference) reference=mass;
      if (reference!=mass) different=true;
      chosen|=feed.bilger_reference;
      for (const auto& name:feed.combustibles) {
        const auto k=static_cast<std::size_t>(std::find(names.begin(),names.end(),name)-names.begin());
        const double limit=*feed.minimum_kmol_per_kg*w[k];
        if (!std::isfinite(limit) || limit>=1.) return "invalid mass threshold for fuel";
        if (!(beta(gas,k)>0.)) return "non-combustible component in reaction.fuels (CHO convention)";
        const auto it=std::find_if(components.begin(),components.end(),
            [k](const Component& c){return c.index==k;});
        if (it==components.end()) components.push_back({k,limit});
        else if (it->mass_limit!=limit) return "conflicting activation thresholds for one fuel";
      }
    }
    if (liquid_fuel) {
      if (!contains(vapor)) return "combustible vapor missing from reaction.fuels";
      std::size_t pilot=SIZE_MAX;
      if (endpoints(model,gas,pilot) && !contains(pilot))
        return "gaseous pilot missing from reaction.fuels";
    }
    if (different && !chosen) reference.clear();
    return nullptr;
  }

  void describe(const portable::GasIdentity& gas, bool screen) const {
    for (const auto& c:components)
      std::fprintf(stdout,"FUEL source=%s species=%s index=%zu min_kmol_per_kg=%.17g screen=%d\n",
          origin,gas.species_names[c.index].c_str(),c.index,
          c.mass_limit/gas.molecular_weights_kg_per_kmol[c.index],int(screen));
  }
};

} // namespace hundun::detail
