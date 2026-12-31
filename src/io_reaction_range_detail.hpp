// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "supersonic_reaction_detail.hpp"

#include <iomanip>
#include <sstream>
#include <string>

namespace hundun::detail::reaction_io {

// The physically identical configuration must give the same record on
// continuous and resumed runs. Invocation-specific provenance goes to stdout.
inline std::string record(const GasReaction& gas) {
  const auto range=gas.range();
  std::ostringstream out;
  out<<std::setprecision(17)<<"reaction_K ["<<range.minimum_k<<','<<range.maximum_k;
  if(range.upper_inclusive) out<<"] legacy";
  else out<<") "<<(gas.min_explicit()?"input":"default")<<' '
          <<(gas.max_explicit()?"input":"default");
  return out.str();
}

// Untagged total-energy archives predate the two input keys and used
// both closed endpoints. Never reinterpret such a run as a new default.
inline bool restore(GasReaction& gas,const std::string& saved,bool untagged) {
  if(!untagged && saved==record(gas)) return gas.bind_restart_range(gas.range());
  if(gas.min_explicit() || gas.max_explicit()) return false;
  if(!gas.bind_restart_range({600.,3200.,true})) return false;
  return untagged?saved.empty():saved==record(gas);
}

}  // namespace hundun::detail::reaction_io
