// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "io_combustor_detail.hpp"
#include "turb_model_detail.hpp"

#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>

namespace hundun::detail::combustor {

// Setup rejects control characters in text fields, so quoted() only
// needs to escape the two delimiters common to C++ and JSON.
inline auto quote(const std::string& text) { return std::quoted(text); }

inline std::ofstream file(const Path& path) {
  std::ofstream out;
  out.exceptions(std::ios::badbit|std::ios::failbit);
  out.imbue(std::locale::classic());
  out.open(path,std::ios::binary);
  out<<std::setprecision(std::numeric_limits<double>::max_digits10);
  return out;
}

template<class XYZ>
void triple(std::ostream& out,const XYZ& v) {
  out<<'['<<v.x<<','<<v.y<<','<<v.z<<']';
}

inline void axis_swirl(std::ostream& out,const AxisSwirl& law) {
  out<<R"({"type":"solid_body","center_m":)";
  triple(out,law.center_m);
  out<<R"(,"axis":)";
  triple(out,law.axis);
  out<<R"(,"radius_m":)"<<law.radius_m
     <<R"(,"tangential_to_normal":)"<<law.tangential_to_normal<<'}';
}

inline void inlet_rows(std::ostream& out,const InletRows& rows) {
  out<<R"(,"rows":[)";
  for(std::size_t k=0;k<rows.size();++k) {
    const auto& r=rows[k];
    out<<(k?",":"")<<'['<<r[0]<<','<<r[1]<<','<<r[2]<<']';
  }
  out<<']';
}

// The physical inlet profile travels with each disjoint metered region.
inline void inlet_profile(std::ostream& out,const State& state) {
  if(!state.supply || !state.supply->swirl) return;
  const auto& s=*state.supply->swirl;
  out<<R"(,"swirl":{"type":"solid_body","center_m":[)"<<s.center_m[0]<<','<<s.center_m[1]
     <<R"(],"radius_m":)"<<s.radius_m<<R"(,"tangential_to_normal":)"<<s.tangential_to_normal<<'}';
}

inline void chemistry_controls(std::ostream& out,const GasTolerances& t) {
  if(t.defaults()) {
    // Preserve existing prepared files, including the decimal spelling.
    out<<R"({"relative_tolerance":1e-9,"absolute_tolerance":1e-15,"maximum_internal_steps":5000})";
    return;
  }
  out<<R"({"relative_tolerance":)"<<t.relative
     <<R"(,"absolute_tolerance":)"<<t.absolute
     <<R"(,"maximum_internal_steps":)"<<t.steps<<'}';
}

inline void turbulence(std::ostream& out,const Setup& setup,bool ratios) {
  const auto& t=setup.gas.turbulence;
  out<<R"({"model":)"<<quote(turbulence_name(t.kind));
  if(t.kind==TurbulenceKind::smagorinsky)
    out<<R"(,"coefficient":)"<<t.smagorinsky_coefficient;
  if(t.kind!=TurbulenceKind::none) {
    // The pressure deck assigns Schmidt numbers to individual scalars.
    if(ratios) out<<R"(,"turbulent_schmidt":)"<<t.turbulent_schmidt;
    out<<R"(,"turbulent_prandtl":)"<<t.turbulent_prandtl;
  }
  out<<'}';
}

inline void fractions(std::ostream& out,const Setup& setup,const Stream& stream) {
  out<<'{';
  for(std::size_t i=0;i<setup.names.size();++i)
    out<<(i?",":"")<<quote(setup.names[i])<<':'<<stream.mass[i];
  out<<'}';
}

}  // namespace hundun::detail::combustor
