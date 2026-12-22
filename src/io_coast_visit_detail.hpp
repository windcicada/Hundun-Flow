// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include <array>
#include <filesystem>
#include <string>
#include <vector>

namespace hundun::detail {

struct CoastBlock;

struct CoastVisit {
  // The vector precedes its three components, rho, p, T, the IBM marker,
  // mass fractions in mechanism order and the signed heat release.
  // An empty name disables that channel. Ghost arrays are always present.
  std::vector<std::string> names;
};

// Read the explicit field selection before stepping, on every rank.
CoastVisit read_coast_visit(const std::filesystem::path& config,
                            const std::vector<std::string>& species, bool scheme_d=false);

// Collective on block.comm. Use the committed state and a shared output
// directory. Coordinates and ghost closure use scratch storage exclusively.
void write_coast_visit_block(const std::filesystem::path& directory, CoastBlock& block,
                             const CoastVisit& fields, int step, float reference_pressure_pa);

// Rank zero only, after every block has closed successfully. The original
// index describes one step. Its clock is recorded in the run log, not VTK.
void write_coast_visit_index(const std::filesystem::path& directory, int step, int ranks);

}  // namespace hundun::detail
