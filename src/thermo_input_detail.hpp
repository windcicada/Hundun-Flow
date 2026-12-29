// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#pragma once

#include "case.hpp"
#include "turb_model_detail.hpp"

#include <cmath>

#include <string_view>

namespace hundun::detail {

inline bool resolved_gas_heat(const ValidatedModel& m) noexcept {
  const auto* les = turbulence_model(m.turbulence);
  return les && les->wall == WallTreatmentKind::resolved &&
         m.time.scheme == TimeScheme::cn_be && m.has_mechanism_file() &&
         !m.thermophysics.species.empty() &&
         m.thermophysics.species.front().source_cp_over_r &&
         (m.reaction.mode == ReactionMode::none ||
          m.reaction.mode == ReactionMode::finite_rate_mean);
}

inline bool valid_gas_prandtl(const ValidatedModel& m) noexcept {
  if (!m.turbulent_prandtl) return true;
  const double pr = *m.turbulent_prandtl;
  return pr > 0. && std::isfinite(pr) && std::isfinite(1. / pr) &&
         m.turbulence != TurbulenceKind::none && resolved_gas_heat(m);
}

// Validates only the typed thermophysical model. The source path belongs to
// CaseCompiler's file-identity contract and is intentionally not required here.
bool valid_thermophysical_spec(const ThermophysicalSpec& spec) noexcept;

// Replaces only the high-interval NASA enthalpy integration constant with the
// unique value implied by the accepted low interval at T_switch.  The
// operation is cold, deterministic, and idempotent; all other coefficients
// remain input authorities.
Status canonicalize_thermophysical_spec(
    ThermophysicalSpec& spec) noexcept;

// Hashes the complete typed payload, including its direct-root source path.
// Invalid models or empty source paths return zero.
PlanFingerprint thermophysical_spec_fingerprint(
    const ThermophysicalSpec& spec) noexcept;
// Compilation callers need to distinguish allocation failure from invalid
// input.
Status thermophysical_spec_fingerprint(const ThermophysicalSpec& spec,
                                       PlanFingerprint& out) noexcept;

Status parse_thermophysical_text(std::string_view text,
                                 ThermophysicalSpec& out) noexcept;

}  // namespace hundun::detail
