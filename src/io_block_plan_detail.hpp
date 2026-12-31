// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "bc_markers_detail.hpp"
#include "data_profile_detail.hpp"
#include "io_block_files_detail.hpp"

#include <optional>

namespace hundun::detail {

struct BlockProfile : InitialProfile {
  double pressure_pa{},background_k{};
  Real3 velocity{};
  std::vector<double> base,feed;
};

struct BlockPlan {
  bool linear{};
  PressureTime time{};
  bool hybrid{};
  bool nested{};
  bool striped{};
  std::optional<BlockProfile> profile;
  std::optional<BlockSeed> seed;
  BlockFiles files;
  BlockWalls walls;
  std::vector<metric::Zone> zones;
  // Called collectively before any partition-specific state is restored.
  bool matches(MPI_Comm comm) const;
};

}  // namespace hundun::detail
