// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12
#pragma once
#include "hundun/v04_case.hpp"
#include "models_esf_detail.hpp"
#include "comb_pdf_detail.hpp"

#include <cmath>
#include <optional>

namespace hundun::v04::comb {
struct Iem {
  double cd;

  static std::optional<Iem> build(double c_z) noexcept {
    if (!std::isfinite(c_z) || c_z <= 0) return {};
    const double cd = 2 / c_z;
    if (!std::isfinite(cd)) return {};
    return Iem{cd};
  }

  PdfIem transport(PdfMath math = PdfMath::scalar) const noexcept {
    return {static_cast<float>(cd),math};
  }

  portable::Status source(double volume, double molecular, double turbulent,
                          double mean, esf::detail::IemSource& out) const noexcept {
    return esf::detail::iem_source(volume, molecular, turbulent, cd, 1., mean, out);
  }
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

// The ID is diagnostic only. Existing cases and archives identify the model
// by the reaction, ensemble control and c_z.
inline constexpr MixingEntry<Iem> kIem{
    1U, "iem", ReactionMode::esf_tpdf, TcrMode::off, "off"};
} // namespace hundun::v04::comb
