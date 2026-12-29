// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <filesystem>
#include <iosfwd>
#include <string>
#include <vector>

struct yyjson_val;

namespace hundun::detail {

// Boundary of all dry neighbours after the active apertures are bound.
// Zero wall temperature denotes an insulating boundary, never 0 Kelvin.
struct BlockWall {
  bool no_slip{};
  double temperature_k{};
  bool read(yyjson_val* boundaries,double low,double high);
  void write(std::ostream& out) const;
};

// A new initial field on exactly the same wet cells. The input receipt
// identifies its source deck. The manifest binds every native shard.
struct BlockSeed {
  std::filesystem::path root,checkpoint;
  std::string inputs,manifest,roundoff;
};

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
