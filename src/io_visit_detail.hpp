// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <cctype>
#include <string>
#include <string_view>

namespace hundun::detail {

inline std::string gas_species_field(const std::string& name) {
  return "Y_"+name;
}

// Preserve legacy VTK names for archives and share the mapping with the
// input manifest. The original chemical names remain the lookup keys.
inline std::string visit_field_name(std::string_view name) {
  if(name=="U")return "Velocity";
  if(name=="pi")return "PressureGauge";
  if(name=="T")return "Temperature";
  if(name=="rho")return "Density";
  if(name=="h")return "Enthalpy";
  if(name=="rho_mean_eos")return "DensityMeanEOS";
  if(name=="rho_pdf_mean")return "DensityStatistical";
  if(name=="rho_field0")return "DensityField0";
  if(name=="T_field0")return "TemperatureField0";
  if(name=="h_field0")return "EnthalpyField0";
  if(name=="Y_field0")return "MassFractionsField0";
  std::string out(name);
  for(auto& c:out) if(!std::isalnum(static_cast<unsigned char>(c)) && c!='_')c='_';
  return out;
}

}  // namespace hundun::detail
