// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <string>
#include <vector>

namespace hundun::detail {

// One aligned block per rank. The grid reader supplies owned dimensions
// (without halos) and checks mesh identity and rank ownership separately.
struct CoastRestartLayout {
  std::array<int, 3> owned{};
  int fields{};                        // Physical fields only
  std::vector<std::string> species;     // Order in the solver's f array

  std::size_t cells() const;           // Includes two halo layers per side
  std::size_t slots() const;           // Six flow slots, auxiliary and physical PDF
};

struct CoastRestartFiles {
  std::filesystem::path flow;
  std::filesystem::path pdf;
};

struct CoastRestartClock {
  std::int32_t step{};
  float time_s{}, dt_s{};
};

struct CoastRestartOutput {
  bool flow{}, pdf{};
};

// Alternatively pass explicit flow and PDF paths in CoastRestartFiles.
CoastRestartFiles coast_restart_files(const std::filesystem::path& directory, int rank);

// Read into uncommitted buffers. On failure discard both buffers. Counts
// are numbers of floats. f is slot-major, p stores the solver pressure [Pa]
// (mechanical in fixed-EOS cases, absolute for compressible flow).
// Slots 0..5 hold u,v,w,dp,Z,h. Physical field i (one-based) starts at
// 6+i*(species.size()+1), with specific moles [kmol/kg] then h [J/kg].
// The auxiliary field and extra slots are untouched. No history is inferred.
CoastRestartClock read_coast_restart(const CoastRestartFiles& files,
                                     const CoastRestartLayout& layout,
                                     float* f, std::size_t f_count,
                                     float* p, std::size_t p_count);

// Write only the selected streams to an existing, unpublished staging
// directory. Never overwrite an input file. The caller commits the complete
// generation after all ranks, mesh records and any companion files succeed.
void write_coast_restart(const CoastRestartFiles& files,
                         const CoastRestartLayout& layout,
                         CoastRestartClock clock,
                         const float* f, std::size_t f_count,
                         const float* p, std::size_t p_count,
                         CoastRestartOutput output);

}  // namespace hundun::detail
