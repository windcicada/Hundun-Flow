// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "io_coast_restart_detail.hpp"

namespace hundun::detail {

// The physical spray and the momentum-source history are paired with the
// same rank's gas and PDF files. The two clocks can have different origins.
struct CoastSprayHistory {
  std::int32_t rank{}, step{}, spray_step{};
  bool fixed_injection{}, initialized{};
  float injection_kg_s{}, relaxation_s{};
  // DFDV is the parcel-weighted force derivative [kg/s]. Its native
  // lower:upper indexing includes TWO halos per side, like the gas.
  std::vector<float> dfdv;
};

struct CoastSprayState {
  // HDOT, MDOT and FORCE carry the native sign, before any conversion
  // to a gas-volume source. i varies fastest, with ONE halo per side.
  std::vector<float> heat_w, mass_kg_s;
  std::array<std::vector<float>, 3> force_n;
  std::int32_t injected{}, added{};
  float excess_kg{};
  // Preserve the native Fortran record order, including vacant slots,
  // pending daughter drops (xyz, uvw, diameter, count, T, real cell id)
  // and one-based indices. PART columns begin with uvw [m/s], diameter
  // [micrometres], multiplicity and T [K]. No history is reconstructed.
  std::vector<std::array<float, 10>> daughters;
  std::vector<std::int32_t> offsets;
  std::vector<std::array<float, 22>> part;
  std::vector<std::int32_t> index, cell;
  std::vector<std::array<float, 3>> position_m;
  std::vector<std::int32_t> removed;
  CoastSprayHistory history;
};

// Read both streams before publishing any state. The caller must compare
// the injection controls with the case and supply its stochastic state.
CoastSprayState read_coast_spray(const std::filesystem::path& directory, int rank,
                                 const CoastRestartLayout& layout, CoastRestartClock clock);

// Use the same unpublished staging directory as write_coast_restart.
// Neither stream overwrites an existing file.
void write_coast_spray(const std::filesystem::path& directory, int rank,
                       const CoastRestartLayout& layout, CoastRestartClock clock,
                       const CoastSprayState& state);

}  // namespace hundun::detail
