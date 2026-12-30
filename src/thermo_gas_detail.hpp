// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "physics.hpp"
#include "portable.hpp"
#include "thermo_input_detail.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace hundun::detail {
// A PH inversion can land on either side of a NASA polynomial switch.
// h is continuous there, but the one-sided derivatives need not agree.
// Keep the native h/T checks and compare cp at the provider's actual T.
// The ordinary path never repeats a mixture evaluation.
template<class Close>
inline bool matches_heat_capacity(const ThermodynamicsPlan& gas, Span<const double> y,
    double temperature, double cp, const portable::GasSample& sample, Close close) noexcept {
  if (close(sample.cp_j_per_kg_k, cp)) return true;
  if (temperature == sample.temperature_k || !close(temperature, sample.temperature_k))
    return false;
  double h{}, at_sample{}, r{};
  return gas.mixture_enthalpy(sample.temperature_k, y, h, at_sample, r) &&
         close(sample.enthalpy_j_per_kg, h) && close(sample.cp_j_per_kg_k, at_sample);
}

// Cold compatibility check of model definitions, never a fit to sampled
// states. Allow only floating-point serialization roundoff in coefficients;
// an absolute floor would incorrectly admit altered tiny high-order terms.
inline bool native_nasa7_compatible(const ThermophysicalSpec& input,
    const portable::GasIdentity& gas, portable::IdealGasNasa7View provider) {
  if (!provider.species || provider.species_count!=input.species.size() ||
      provider.species_count!=gas.species_names.size() ||
      provider.species_count!=gas.molecular_weights_kg_per_kmol.size() ||
      !gas.composition_fingerprint ||
      provider.composition_fingerprint!=gas.composition_fingerprint ||
      provider.gas_constant_j_per_kmol_k!=kUniversalGasConstant ||
      !(provider.minimum_temperature_k>0) ||
      !std::isfinite(provider.minimum_temperature_k) ||
      !std::isfinite(provider.maximum_temperature_k) ||
      provider.minimum_temperature_k>input.minimum_temperature ||
      provider.maximum_temperature_k<input.maximum_temperature) return false;
  auto native=input;
  if(!canonicalize_thermophysical_spec(native))return false;
  const auto same=[](double a,double b) {
    return std::isfinite(a) && std::isfinite(b) &&
        (a==b || std::abs(a-b)<=64*std::numeric_limits<double>::epsilon()*
                                      std::max(std::abs(a),std::abs(b)));
  };
  for(std::size_t i=0;i<provider.species_count;++i) {
    for(std::size_t j=0;j<i;++j)
      if(gas.species_names[i]==gas.species_names[j])return false;
    const auto found=std::find_if(native.species.begin(),native.species.end(),
        [&](const auto& s){return s.stable_name==gas.species_names[i];});
    if(found==native.species.end() || found->transport_law==TransportLaw::nasa_air)return false;
    const auto& supplied=provider.species[i];
    if(!same(found->molecular_weight,supplied.molecular_weight_kg_per_kmol) ||
        !same(gas.molecular_weights_kg_per_kmol[i],supplied.molecular_weight_kg_per_kmol) ||
        found->temperature_switch!=supplied.temperature_switch_k)return false;
    for(std::size_t c=0;c<7;++c)
      if(!same(found->nasa7_low[c],supplied.low[c]) ||
          !same(found->nasa7_high[c],supplied.high[c]))return false;
  }
  return true;
}
} // namespace hundun::detail
