// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "io_output_detail.hpp"

#include <cmath>
#include <iomanip>
#include <sstream>
#include <string>
#include <vector>

namespace hundun::detail {

// Extensive amounts in the gas, over exactly one accepted physical step.
// Positive values increase gas inventory. Do not infer reaction from storage.
struct GasExchangeMass {
  std::string_view species;
  double transport_kg{}, phase_kg{}, reaction_kg{};
};

// Run the producer on rank zero, after the backend has reduced its amounts.
// The pressure solver already has global values. A second MPI sum would
// duplicate that integral once per rank.
template<class Rows>
Status write_species_step(MPI_Comm comm, int rank, const std::filesystem::path& root,
    std::uint64_t step, double time, double dt, std::string_view sample,
    const std::string& digest, const std::string& phase, Rows rows, IoFailureContext& error) {
  return output_collective_stage(comm,[&]() -> Status {
    if(rank) return {};
    const auto path=root/"species_step.csv";
    std::ostringstream csv;
    if(!std::filesystem::exists(path))
      csv<<"step,time_s,dt_s,sample,mechanism_sha256,phase,species,"
             "net_transport_kg,phase_kg,reaction_kg\n";
    std::vector<GasExchangeMass> amounts;
    rows(amounts);
    if(amounts.size()<2 || !(dt>0.) || !std::isfinite(dt))
      return {StatusCode::invalid_plan,kOutputInput};
    csv<<std::setprecision(17);
    for(const auto& row:amounts) {
      if(row.species.empty() || !std::isfinite(row.transport_kg) ||
         !std::isfinite(row.phase_kg) || !std::isfinite(row.reaction_kg))
        return {StatusCode::numerical_failure,kOutputInput};
      csv<<step<<','<<time<<','<<dt<<','<<sample<<','<<digest<<','
         <<std::quoted(phase,'"','"')<<','<<std::quoted(row.species,'"','"')<<','
         <<row.transport_kg<<','<<row.phase_kg<<','<<row.reaction_kg<<'\n';
    }
    if(!output_write_file(path,csv.str(),true,&error)) return {StatusCode::io_failure,kOutputFile};
    return {};
  },&error);
}

}  // namespace hundun::detail
