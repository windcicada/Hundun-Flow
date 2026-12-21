// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12
#pragma once
#include "case.hpp"
#include "pdf_ensemble_detail.hpp"
#include "pdf_mix_iem_detail.hpp"

#include <cmath>
#include <optional>
#include <string_view>

namespace hundun::comb {
struct Iem {
  double cd;

  static std::optional<Iem> build(double c_z) noexcept;
  PdfIem transport(PdfMath math = PdfMath::scalar) const noexcept;
  portable::Status source(double volume, double molecular, double turbulent,
                          double mean, esf::detail::IemSource& out) const noexcept;
};

// Bind once per solver. Only the typed model is needed inside a cell loop.
template<class Model> struct MixingEntry {
  unsigned id;
  const char* name;
  ReactionMode reaction;
  TcrMode control;
  const char* control_key;

  std::optional<Model> bind(const ReactionSpec& spec) const noexcept {
    if (spec.mode != reaction || !spec.esf || spec.esf->tcr.mode != control ||
        !esf::valid_field_count(spec.esf->fields)) return {};
    return Model::build(spec.mixing_c_z);
  }
};

extern const MixingEntry<Iem> kIem;

// The wire tag occupies bits 4 and 5 in the ensemble control byte. Root
// history uses the reactants form of the input, without an explicit model.
enum class MixingHistory { root, rates, window };
struct TcrEntry {
  TcrModel model;
  const char* name;
  std::uint8_t tag;
  MixingHistory history;
};
inline constexpr TcrEntry kTcr[] = {
    {TcrModel::reactant_root_v1, "reactant_root_v1", 0x00, MixingHistory::root},
    {TcrModel::cdphyso_dynamic_v1, "cdphyso_dynamic_v1", 0x10, MixingHistory::rates},
    {TcrModel::dyn711_v1, "dyn711_v1", 0x20, MixingHistory::window},
};

constexpr const TcrEntry* tcr_by_tag(unsigned tag) noexcept {
  for (const auto& entry : kTcr) if (entry.tag==tag) return &entry;
  return nullptr;
}
constexpr const TcrEntry* tcr_by_name(std::string_view name) noexcept {
  for (const auto& entry : kTcr) if (entry.name==name) return &entry;
  return nullptr;
}
constexpr const TcrEntry* tcr_entry(TcrModel model) noexcept {
  for (const auto& entry : kTcr) if (entry.model==model) return &entry;
  return nullptr;
}
} // namespace hundun::comb
