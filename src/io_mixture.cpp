// SPDX-License-Identifier: Apache-2.0
#include "io_combustor_detail.hpp"
#include "chem_stoich_detail.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace hundun::detail::combustor {
namespace {

// Assemble one vector in transported order, with the dependent species
// last. It is shared by all stream pairs and independent of the solver.
std::vector<double> oxygen_weights(const Setup& s,const portable::GasIdentity& gas) {
  for(const auto& e:gas.element_names)
    if(e!="C" && e!="H" && e!="O" && e!="N" && e!="Ar" && e!="AR" &&
       e!="He" && e!="HE" && e!="Ne" && e!="NE" && e!="Kr" && e!="KR" && e!="Xe" && e!="XE") {
      // Direct composition remains usable outside the C/H/O convention.
      if(s.premixes.empty()) return {};
      throw std::invalid_argument("unsupported element "+e+" for equivalence ratio; specify composition directly");
    }
  std::vector<double> weights;
  weights.reserve(s.names.size());
  const auto& names=gas.species_names;
  for(const auto& name:s.names) {
    const auto it=std::find(names.begin(),names.end(),name);
    if(it==names.end()) throw std::invalid_argument("missing species "+name);
    weights.push_back(oxygen_demand(gas,std::size_t(it-names.begin())));
  }
  return weights;
}

double demand(const Setup& s,const std::string& key,bool fuel) {
  const auto found=s.streams.find(key);
  if(found==s.streams.end() || s.premixes.count(key))
    throw std::invalid_argument("expected a direct stream for "+key);
  const auto& src=found->second;
  const auto& active=src.combustibles;
  if((fuel && active.empty()) || (!fuel && !active.empty()))
    throw std::invalid_argument("declare combustibles on the fuel stream only: "+key);
  double value=0.;
  for(std::size_t k=0;k<src.mass.size();++k) {
    if(src.mass[k]==0.) continue;
    const double beta=s.oxygen_demand[k];
    const bool declared=std::find(active.begin(),active.end(),s.names[k])!=active.end();
    // A neutral molecule can leave round-off when the terms cancel.
    if((beta>1.e-14)!=declared)
      throw std::invalid_argument("check combustible species "+s.names[k]+" in "+key);
    value+=beta*src.mass[k];
  }
  if(!std::isfinite(value) || (fuel ? value<=0. : value>=0.))
    throw std::invalid_argument("wrong sign of oxygen demand for "+key);
  return value;
}

}  // namespace

void prepare_fuels(Setup& s) {
  if (!s.gas.reacting()) return;
  auto& sources = s.fuels;
  const auto add = [&](const State& state, unsigned face, std::size_t patch) {
    const auto& active = s.streams.at(state.stream).combustibles;
    if (active.empty()) return;
    sources.inlets.push_back({state.stream, face, patch});
    sources.species.insert(sources.species.end(), active.begin(), active.end());
  };
  // Marker blocks use the same supply table but no Cartesian backgrounds.
  if (s.blocks) {
    for (std::size_t i=0;i<s.blocks->zones.size();++i) {
      const auto& z=s.blocks->zones[i];
      if (z.kind==Port::inlet) add(z.state,6,i+1);
    }
  } else {
    for (unsigned i=0; i<s.faces.size(); ++i)
      if (s.faces[i].kind==Port::inlet && s.faces[i].background_active) add(s.faces[i].state,i,0);
    for (std::size_t i=0; i<s.patches.size(); ++i)
      add(s.patches[i].state,s.patches[i].face,i+1);
  }
  auto& species = sources.species;
  if (s.spray && s.spray->combustible &&
      std::find(species.begin(),species.end(),s.spray->vapor)==species.end()) {
    sources.separate_vapor = true;
    species.push_back(s.spray->vapor);
  }
  std::sort(species.begin(),species.end());
  species.erase(std::unique(species.begin(),species.end()),species.end());
}

void prepare_mixtures(Setup& s,const portable::GasIdentity& gas) {
  s.oxygen_demand=oxygen_weights(s,gas);
  for(auto& [key,mix]:s.premixes) {
    const auto f=demand(s,mix.fuel,true);
    const auto o=demand(s,mix.oxidizer,false);
    mix.stoich_ratio=-f/o;
    const double total=mix.phi+mix.stoich_ratio;
    const double z=mix.phi/total, oxidizer_fraction=mix.stoich_ratio/total;
    if(!(z>0. && z<1. && oxidizer_fraction>0. && oxidizer_fraction<1.))
      throw std::invalid_argument("unrepresentable fuel and oxidizer fractions for "+key);
    mix.fuel_fraction=z;
    const auto& fuel=s.streams.at(mix.fuel);
    const auto& oxidizer=s.streams.at(mix.oxidizer);
    auto& stream=s.streams[key];
    stream.combustibles=fuel.combustibles;
    stream.mass.resize(s.names.size());
    for(std::size_t k=0;k<s.names.size();++k)
      stream.mass[k]=z*fuel.mass[k]+oxidizer_fraction*oxidizer.mass[k];
  }
}

}  // namespace hundun::detail::combustor
