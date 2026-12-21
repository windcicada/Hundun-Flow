// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include <array>
#include <filesystem>
#include <vector>

namespace hundun::detail {

struct CoastBlock;

struct CoastMesh {
  std::array<int, 3> global{}, first{};      // Global counts and zero-based owned origin
  std::array<std::vector<double>, 3> axes;   // Global vertex coordinates [m]
  std::vector<int> patch, opening;           // Cell indices match the two-halo state
  // ibs, ibn, ibw, ibe, ibl, ibr. Same padded face indices as block.i(...).
  std::array<std::vector<int>, 6> cad;
};

// Collective on block.comm. Expects matching, aligned blocks in x,z and
// runtime IBM markers with normal_mode=1. Call before case boundary setup.
// The masks initially distinguish physical walls (-5) from MPI faces (-100).
CoastMesh read_coast_mesh(CoastBlock& block, const std::filesystem::path& runtime,
                          const std::filesystem::path& decomp,
                          const std::filesystem::path& restart);

}  // namespace hundun::detail
