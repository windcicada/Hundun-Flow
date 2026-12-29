// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <filesystem>
#include <string>
#include <vector>

namespace hundun::detail {

// The vertex files remain external. Their digests, the exact transfer
// table and the masking surface travel in the prepared deck.
struct BlockFiles {
  std::filesystem::path decomp,surface;
  std::string config,stl;
  std::vector<std::string> vertices;

  std::filesystem::path grid(int rank) const {
    return decomp/("grid_vv."+std::to_string(rank+1000).substr(1));
  }
};

}  // namespace hundun::detail
