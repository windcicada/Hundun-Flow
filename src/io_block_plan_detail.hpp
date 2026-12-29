// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "bc_markers_detail.hpp"
#include "io_block_files_detail.hpp"

namespace hundun::detail {

struct BlockPlan {
  BlockFiles files;
  BlockWall wall;
  std::vector<metric::Zone> zones;
  // Called collectively before any partition-specific state is restored.
  bool matches(MPI_Comm comm) const;
};

}  // namespace hundun::detail
