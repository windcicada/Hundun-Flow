// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "io_block_plan_detail.hpp"
#include "io_mesh_blocks_detail.hpp"
#include "supersonic_case_detail.hpp"
#include "supersonic_metric_detail.hpp"

#include <utility>

namespace hundun::detail {

// Keep local states dense, with the same species order and units as the
// Cartesian solver. Only reconstructed face data occupy the halo slots.
struct GasBuffer {
  std::vector<GasConserved> cells;
  std::vector<double> partial;

  void allocate(std::size_t size,std::size_t ns) {
    cells.resize(size);
    partial.resize(size*ns);
    for(std::size_t i=0;i<size;++i)
      cells[i].species_density={ns?partial.data()+i*ns:nullptr,ns};
  }
  void commit(GasRun& a) noexcept {
    cells.swap(a.states);
    partial.swap(a.densities);
  }
};

struct BlockRun {
  metric::Mesh mesh;
  metric::Selection ports;
  std::vector<int> wet,slot;
  std::vector<GasFace> face;
  std::vector<double> fractions,rates;
  std::vector<metric::Signal> signals;
  metric::GasWork work;
  GasBuffer stage,split;
  explicit BlockRun(metric::Mesh grid) : mesh(std::move(grid)) {}
};
}  // namespace hundun::detail
