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

inline void turbulence(std::ostream& out,const Setup& setup,bool ratios) {
  const auto& t=setup.turbulence;
  out<<R"({"model":)"<<quote(turbulence_name(t.kind));
  if(t.kind==TurbulenceKind::smagorinsky)
    out<<R"(,"coefficient":)"<<t.smagorinsky_coefficient;
  if(ratios && t.kind!=TurbulenceKind::none)
    out<<R"(,"turbulent_schmidt":)"<<t.turbulent_schmidt
       <<R"(,"turbulent_prandtl":)"<<t.turbulent_prandtl;
  out<<'}';
}

inline void fractions(std::ostream& out,const Setup& setup,const Stream& stream) {
  out<<'{';
  for(std::size_t i=0;i<setup.names.size();++i)
    out<<(i?",":"")<<quote(setup.names[i])<<':'<<stream.mass[i];
  out<<'}';
}

}  // namespace hundun::detail::combustor
