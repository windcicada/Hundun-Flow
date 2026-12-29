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

// One native grid_vv file per rank. An empty surface explicitly selects
// an all-fluid grid. No Cartesian reconstruction from the Globals line.
Mesh read_blocks(MPI_Comm comm,const std::filesystem::path& decomp,
                 const std::filesystem::path& surface);

}  // namespace hundun::detail::metric
