// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "io_output_detail.hpp"
#include "supersonic_step.hpp"

#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>

namespace hundun::detail {
enum class PressureRecord { acoustic, projection, stages, hierarchy };

// Counts cover attempted work. Defects and CFL refer to the accepted
// candidate, except for the separately named transport rejection.
inline bool write_pressure_record(const std::filesystem::path& directory,
                                  std::uint64_t step,double time,const GasStepReport& s,
                                  PressureRecord mode,IoFailureContext& failure) {
  const bool cartesian=mode==PressureRecord::acoustic;
  const bool block=mode==PressureRecord::projection || mode==PressureRecord::stages;
  const bool stages=mode==PressureRecord::stages || mode==PressureRecord::hierarchy;
  const auto path=directory/"pressure.csv";
  std::string prefix="step,time_s,dt_s,updates,";
  prefix+=block?"bicgstab_iterations":"cg_iterations";
  prefix+=",eos_relative";
  if(!cartesian) prefix+=",velocity_over_sound";
  prefix+=",max_cell_continuity_kg_s";
  if(stages) prefix+=",conserved_relative";
  auto header=prefix+(block?",bicgstab_true_relative":",cg_true_relative")+",peak_cfl,halvings";
  if(cartesian) header+=",transport_cfl,rejected_transport_cfl";
  std::ostringstream line;
  bool legacy=false;
  if(!std::filesystem::exists(path)) line<<header<<'\n';
  else if(block) {
    // In-place continuation of an older block log retains its column count.
    std::ifstream existing(path);
    std::string first;
    if(!std::getline(existing,first)) return false;
    if(!first.empty() && first.back()=='\r') first.pop_back();
    legacy=first==prefix;
    if(!legacy && first!=header) return false;
  }
  line<<step<<','<<std::setprecision(17)<<time<<','<<s.dt<<','
      <<s.pressure_updates<<','<<s.pressure_iterations<<','<<s.pressure_error;
  if(!cartesian) line<<','<<s.predictor_error;
  line<<','<<s.continuity_kg_s;
  if(stages) line<<','<<s.conserved_error;
  if(!legacy) line<<','<<s.linear.relative<<','<<s.peak_cfl<<','<<s.halvings;
  if(cartesian) line<<','<<s.transport_cfl<<','<<s.rejected_transport_cfl;
  line<<'\n';
  return output_write_file(path,line.str(),true,&failure);
}
}  // namespace hundun::detail
