// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "mesh_hex_detail.hpp"
#include <mpi.h>

namespace hundun::detail::metric {

// Each link starts on this block. The other end is identified by its
// local padded cell number, independent of rank numbering or block shape.
struct Link {
  int cell, side, peer, other;
};

struct Interface {
  std::vector<Link> links;
  std::vector<int> counts, offsets;
  int rank{};

  // Collective handshake. One entry per face on each side. Populate
  // only remote cell data, never overwrite the physical boundary tags.
  void connect(MPI_Comm comm,Block& grid);

  // Same order as links on both sides. Field packets use native double
  // even when the original vertex file was in single precision.
  void exchange(MPI_Comm comm,int width,const std::vector<double>& send,
                std::vector<double>& receive) const;
};

}  // namespace hundun::detail::metric
