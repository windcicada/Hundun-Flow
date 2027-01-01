// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "bc_markers_detail.hpp"
#include "data_profile_detail.hpp"
#include "io_block_files_detail.hpp"
#include "io_physical_detail.hpp"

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
  bool receiver{};  // IMEX variant, also requires the nested work buffers
  bool local_opening_step{};
  bool passive_opening_step{};
  bool segmented{};
  bool acoustic_wall{};
  PressureTolerances tolerances{};
  bool striped{};
  std::optional<BlockProfile> profile;
  std::optional<BlockSeed> seed;
  std::optional<PhysicalInput> physical;
  BlockFiles files;
  BlockWalls walls;
  std::vector<metric::Zone> zones;
  // Called collectively before any partition-specific state is restored.
  // Initial sources require a caller that can load the physical state.
  bool matches(MPI_Comm comm,bool physical_initial=false) const;
};

}  // namespace hundun::detail
