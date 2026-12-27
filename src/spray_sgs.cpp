// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "spray.hpp"
#include "breakup_sgs_detail.hpp"

namespace hundun::spray {

SgsBreakupReport evaluate_sgs_breakup(const SgsBreakupInput& input) noexcept {
  SgsBreakupReport report;
  const auto& old = input.history;
  const double positive[]{input.droplet_diameter_m,input.gas_density_kg_per_m3,
      input.liquid_density_kg_per_m3,input.surface_tension_n_per_m,
      input.duration_s,input.deterministic_time_coefficient};
  const double nonnegative_values[]{input.relative_speed_m_per_s,input.gas_dynamic_viscosity_pa_s,
      input.dissipation_m2_per_s3,input.stochastic_coefficient,old.mean_dissipation_m2_per_s3,
      old.dissipation_age_s,old.mean_rate_per_s,old.rate_age_s,input.daughter_uniform_01};
  for (double value:positive) if (!std::isfinite(value) || !(value > 0.0)) return report;
  for (double value:nonnegative_values) if (!detail::fragment::nonnegative(value)) return report;
  if (old.poisson_multiplier > 7U || input.daughter_uniform_01 > 1.0) return report;
  report.status = SgsBreakupStatus::numerical_failure;
  if (!detail::fragment::evolve(input,report)) return report;
  report.status = SgsBreakupStatus::success;
  return report;
}

}  // namespace hundun::spray
