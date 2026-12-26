// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "chem_kerosene_detail.hpp"
#include "data_species_detail.hpp"
#include "pdf_recovery_detail.hpp"

#include <filesystem>

namespace hundun::detail {

// One interval per accepted reactor state. Keep coefficients through all
// Newton trials. Inputs and outputs use the solver's species order.
class CoastKeroseneRates {
 public:
  using Kernel = chemistry::detail::KeroseneFourStep;
  using Tuple = Kernel::Tuple;
  bool evaluate(const Tuple& kmol_kg, Tuple& kmol_kg_s) const noexcept;

 private:
  friend class CoastKerosene;
  std::array<int, 7> order_{};
  Kernel kernel_;
  double density_{};
};

// Native non-CHEMKIN four-step model. The operator is specialized, but
// checkpoint and equation slots are always bound by name at initialization.
class CoastKerosene {
 public:
  using Tuple = CoastKeroseneRates::Tuple;
  explicit CoastKerosene(const std::filesystem::path& directory, int fields,
                         const std::vector<std::string>& order = {});

  const PdfPlan& plan() const noexcept { return plan_; }
  int vapor() const noexcept { return vapor_; }
  const Tuple& weight() const noexcept { return weight_; }         // kg/kmol
  const Tuple& formation() const noexcept { return formation_; }   // J/kmol

  template<std::size_t Fields>
  PdfRecovery<7, Fields> recovery(bool acoustic=false) const {
    if (Fields != std::size_t(plan_.fields)) throw std::invalid_argument("PDF field count");
    // Legacy decks retain the original repair policy. The pressure-work
    // solve needs an invertible enthalpy on the actual shared NASA range.
    if (acoustic) return {table_, kGas, lower_, upper_, true};
    return {table_, kGas, 273.15f};
  }

  bool prepare(double temperature_k, double density_kg_m3, const Tuple& kmol_kg,
               CoastKeroseneRates& interval) const noexcept;

 private:
  static constexpr double kGas = 8314.3f;  // Native real literal, J/(kmol K)
  double lower_{}, upper_{};
  PdfPlan plan_;
  int vapor_{};
  std::array<PdfSpecies, 7> table_{};
  Tuple weight_{}, formation_{}, low_entropy_{}, high_entropy_{};
};

}  // namespace hundun::detail
