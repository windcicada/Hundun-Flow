// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "mpi_face_detail.hpp"
#include <filesystem>
#include <vector>

namespace hundun::detail::metric {

struct Mesh {
  Block grid;
  Interface join;
  // Retain native diagnostics apart from the active geometric volume.
  std::vector<float> jacobian;
  double max_closure{};
  explicit Mesh(Shape n) : grid(n), jacobian(grid.node.size()) {}
};

// One native grid_vv file per rank. A mesh uses a surface, explicit
// owned-cell masks or neither (all fluid). Never resample vertices.
Mesh read_blocks(MPI_Comm comm,const std::filesystem::path& decomp,
                 const std::filesystem::path& surface,const std::filesystem::path& masks={},
                 const std::filesystem::path& internal={});

}  // namespace hundun::detail::metric
