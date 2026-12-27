// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#pragma once
#include <cmath>

#if defined(__CUDACC__)
#define HUNDUN_LAYER_FN __host__ __device__
#else
#define HUNDUN_LAYER_FN
#endif

namespace hundun::spray::detail::layer {
#if defined(__CUDA_ARCH__)
using ::isfinite;
using ::log;
using ::pow;
using ::sqrt;
#else
using std::isfinite;
using std::log;
using std::pow;
using std::sqrt;
#endif

HUNDUN_LAYER_FN inline double lesser(double a,double b) noexcept { return b<a ? b:a; }

// Per-drop thermal update for a positive duration. The caller validates the
// material state and initialises the candidate with the old parcel. Return
// liquid changes in kg and J before applying the parcel multiplicity.
template<class Input,class Output>
HUNDUN_LAYER_FN inline bool exchange(const Input& input,Output& out,double pi,
                                     double& mass_delta,double& enthalpy_delta) noexcept {
  const auto& old=input.parcel;
  const auto& liquid=input.liquid_properties;
  const double diameter = old.droplet_diameter_m, mass = old.droplet_mass_kg;
  const double delta_t = input.gas_temperature_k - old.temperature_k;
  const double bt =
      input.gas_cp_j_per_kg_k * delta_t / liquid.latent_heat_j_per_kg;
  const double tm = lesser(
      550.0, .5 * (input.boiling_temperature_k + input.gas_temperature_k));
  const double gas_lambda =
      -.0246663 + .00015589255 * tm - 8.22954822e-8 * tm * tm;
  const double lambda = .4 * .18 + .6 * gas_lambda;
  const double thermal_ratio = sqrt(
      (input.gas_temperature_k + old.temperature_k) / (2 * old.temperature_k));
  double nu = 2 * thermal_ratio, loss = 0;
  if (bt > 0) {
    const double logarithm_ratio =
        bt < 1e-6 ? 1 - bt / 2 + bt * bt / 3 : log(1 + bt) / bt;
    const double rayleigh =
        9.80665 * 1.10e-3 * delta_t * diameter * diameter * diameter /
        (lambda * input.gas_dynamic_viscosity_pa_s /
         (input.gas_cp_j_per_kg_k * liquid.density_kg_per_m3));
    constexpr double layer_delta = 6e-6;
    const double buoyancy = pow(rayleigh, 1.0 / 3.0) *
                            pow(input.prandtl_number, 1.0 / 3.0);
    nu = 2 * logarithm_ratio * thermal_ratio +
         (2 / (3 * layer_delta)) * bt * bt * buoyancy / (1 + bt);
    loss = 4 * nu * bt * lambda /
           (input.gas_cp_j_per_kg_k * liquid.density_kg_per_m3);
  }
  if (!isfinite(bt) || !isfinite(lambda) || lambda <= 0 ||
      !isfinite(nu) || nu <= 0 || !isfinite(loss) || loss < 0)
    return false;
  const double d2 = diameter * diameter;
  const double remaining_d2 = d2 - loss * input.duration_s;
  const double final_d2 = remaining_d2>0. ? remaining_d2 : 0.;
  auto& next = out.candidate_parcel;
  // The zero-transfer limit preserves the accepted geometry bit for bit.
  if (loss > 0) {
    next.droplet_diameter_m = sqrt(final_d2);
    const double ratio = next.droplet_diameter_m / diameter;
    next.droplet_mass_kg = mass * ratio * ratio * ratio;
  }
  mass_delta = next.droplet_mass_kg - mass;
  const double conductance = pi * diameter * nu * lambda;
  if (next.droplet_mass_kg > 0) {
    const double change = (conductance * delta_t * input.duration_s +
                           mass_delta * liquid.latent_heat_j_per_kg) /
                          (next.droplet_mass_kg * liquid.cp_j_per_kg_k +
                           conductance * input.duration_s);
    const double unrestricted = old.temperature_k + change;
    const double ceiling = .999 * input.boiling_temperature_k;
    out.temperature_limited = unrestricted > ceiling;
    next.temperature_k = lesser(unrestricted, ceiling);
    if (out.temperature_limited)
      out.temperature_limit_energy_one_droplet_j =
          conductance * (input.gas_temperature_k - next.temperature_k) *
              input.duration_s -
          (next.droplet_mass_kg * liquid.cp_j_per_kg_k *
               (next.temperature_k - old.temperature_k) -
           mass_delta * liquid.latent_heat_j_per_kg);
  }
  out.complete_evaporation = next.droplet_mass_kg == 0;
  if (out.complete_evaporation) out.event_time_s = d2 / loss;
  out.advanced_duration_s = out.complete_evaporation
                                ? lesser(input.duration_s, out.event_time_s)
                                : input.duration_s;
  next.age_s += out.advanced_duration_s;
  if (!isfinite(next.temperature_k) || next.temperature_k <= 0 ||
      !isfinite(next.age_s) || !isfinite(conductance) ||
      !isfinite(out.temperature_limit_energy_one_droplet_j))
    return false;
  const double vapor_h = input.vapor_absolute_thermochemical_enthalpy_j_per_kg;
  // This model defines its thermal source from the same backward-Euler
  // endpoint enthalpy increment as the liquid update, including its T limit.
  enthalpy_delta =
      next.droplet_mass_kg * liquid.cp_j_per_kg_k *
          (next.temperature_k - old.temperature_k) +
      mass_delta * (vapor_h - liquid.latent_heat_j_per_kg);
  out.spalding_heat_number = bt;
  out.layer_conductivity_w_per_m_k = lambda;
  out.nusselt_number = nu;
  out.diameter_squared_loss_rate_m2_per_s = loss;
  out.convective_heat_transfer_w_per_k = conductance;
  out.mean_evaporation_rate_one_droplet_kg_per_s =
      -mass_delta / input.duration_s;
  out.mean_liquid_enthalpy_rate_one_droplet_w =
      enthalpy_delta / input.duration_s;
  return true;
}
} // namespace hundun::spray::detail::layer
#undef HUNDUN_LAYER_FN
