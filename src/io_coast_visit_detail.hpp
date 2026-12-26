// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include <array>
#include <filesystem>
#include <string>
#include <vector>

namespace hundun::detail {

struct CoastBlock;
struct CaseConfig;

struct CoastVisit {
  // The vector precedes its three components, rho, p, T, the IBM marker,
  // mass fractions in mechanism order and the signed heat release.
  // An empty name disables that channel. Ghost arrays are always present.
  std::vector<std::string> names;
  enum Source { kappa,root,eta,ratio,flow_time,chem_time,gauge,volume,ordinary,
                variance,favre,mass_variance,owned,rms,species_mean,species_rms,magnitude };
  struct Column { Source source; int channel{}; };
  std::vector<Column> extra;
};

CoastVisit shared_visit(const std::vector<std::string>& species);

// Read the explicit field selection before stepping, on every rank.
CoastVisit read_coast_visit(const std::filesystem::path& config,
                            const std::vector<std::string>& species, bool scheme_d=false,
                            int vapor=-1, bool stats=false, bool acoustic=false, bool prior=false);

// Store accepted snapshot metadata next to the original flat index.
void write_coast_visit_meta(const std::filesystem::path&,CoastBlock&,const CaseConfig&,
                            const CoastVisit&,const std::vector<int>&);

// Collective on block.comm. Use the committed state and a shared output
// directory. Coordinates and ghost closure use scratch storage exclusively.
void write_coast_visit_block(const std::filesystem::path& directory, CoastBlock& block,
                             const CoastVisit& fields, int step, float reference_pressure_pa);

// Rank zero only, after every block has closed successfully. The original
// index describes one step. Its clock is recorded in the run log, not VTK.
void write_coast_visit_index(const std::filesystem::path& directory, int step, int ranks);

}  // namespace hundun::detail
