// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include <array>
#include <filesystem>
#include "data_species_detail.hpp"
#include "pdf_mix_iem_detail.hpp"

namespace hundun::detail {

// The linked JL4 kernels have a fixed order. All external names are checked
// against this order, including the transport and kinetic molecular weights.
struct JlSpecies {
  enum : int { ch4, o2, co2, co, h2o, h2, n2 };
  static constexpr std::array<const char*,7> names{"CH4","O2","CO2","CO","H2O","H2","N2"};
  static constexpr int count=int(names.size()), fields=4;
  static constexpr int components=count+1, groups=fields+1;
  static constexpr int slots=groups*components;
  static constexpr int patch=PdfPlan::flow+slots+3;
};

// Only the linked legacy kernel uses the four-field archive convention.
inline void bind_jl(PdfPlan& plan,int fields,const std::vector<std::string>& order={}) {
  plan.bind({JlSpecies::names.begin(),JlSpecies::names.end()},fields,order);
  if (plan.fields!=JlSpecies::fields || std::size_t(plan.species)!=JlSpecies::names.size())
    throw std::runtime_error("incompatible linked JL4 state and field layout");
}

struct CoastBlock;
struct ReactingModel;

// The mechanism directory contains chemistry.d, therm.d and linkfile.d.
// This local read does not synchronize ranks. Agree on success before recovery.
bool read_coast_chemistry(CoastBlock&, ReactingModel&,
                          const std::filesystem::path& fuel, float pressure, comb::PdfMath math);

// First import of a physical PDF checkpoint only. Collective on the block
// communicator. Seed the thermal properties and prepare scalar halos first.
bool recover_coast_chemistry(CoastBlock&, const ReactingModel&);

}  // namespace hundun::detail
