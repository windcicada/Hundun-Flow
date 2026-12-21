// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12
#pragma once
#include "case.hpp"
#include "pdf_ensemble_detail.hpp"
#include "pdf_mix_iem_detail.hpp"

#include <cmath>
#include <optional>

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
} // namespace hundun::comb
