// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "mesh.hpp"
#include "parallel.hpp"
#include "supersonic_step.hpp"

#include <array>
#include <vector>

namespace hundun::detail {

// One owner for the face at the high end of every distributed line.
// The packed halo stores scalars, never a pointer or a GasFace object.
class GasExchange {
 public:
  Status prepare(MPI_Comm comm, const MeshPatch& patch, const GasGrid& grid,
                 GasScheme scheme, std::size_t species);
  bool peer(unsigned side) const noexcept { return peers_[side] != MPI_PROC_NULL; }
  std::size_t storage() const noexcept { return total_; }
  std::size_t ghost(unsigned side, std::size_t row, unsigned layer) const noexcept {
    return offsets_[side] + row*depth_ + layer;
  }
  Status start(unsigned stage, const GasFace* faces, const unsigned char* marked) noexcept;
  Status finish(GasFace* faces, unsigned char* marked, double* fractions) noexcept;
  Status gradients(unsigned stage, std::array<double,9>* values) noexcept;
  Status labels(std::uint16_t* tags) noexcept;
  Status widths(Real3* spacing) noexcept;
  Status planes(unsigned axis,std::size_t rows,std::size_t width,double* fields) noexcept;
  Status transfer(unsigned axis, std::size_t count, double* send, double* receive) const noexcept;
  Status agree(Status state) const noexcept;
  Status maximum(double& value) const noexcept;
  Status maximum(double& first,double& second) const noexcept;
  Status sum(double& value) const noexcept;
 private:
  struct Slot { Int3 inner, outer; std::size_t cell, ghost; };
  MPI_Comm comm_{MPI_COMM_NULL};
  HaloEngine engine_;
  HaloTicket ticket_;
  FieldView view_;
  std::vector<double> data_;
  std::vector<Slot> slots_;
  std::size_t total_{}, species_{};
  unsigned depth_{};
  std::array<std::size_t,6> offsets_{};
  std::array<int,6> peers_{};
};

}  // namespace hundun::detail
