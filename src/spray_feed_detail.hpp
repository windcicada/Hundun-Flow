// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "case.hpp"
#include "spray_parcel_detail.hpp"

#include <cmath>

namespace hundun::detail {
inline std::vector<spray::detail::RingSample> spray_sites(const SprayInjectionSpec& j) {
  if (!j.ring) return {};
  const auto& r = *j.ring;
  const spray::detail::SprayRing nozzle{
      {j.origin_m.x,j.origin_m.y,j.origin_m.z}, {j.axis.x,j.axis.y,j.axis.z},
      r.radius_m,j.cone_half_angle_rad,j.speed_m_per_s};
  if (r.sites.empty())
    return spray::detail::uniform_ring(nozzle,
        {r.reference.x,r.reference.y,r.reference.z},r.count);
  std::vector<spray::detail::RingSite> sites;
  sites.reserve(r.sites.size());
  for (const auto& s : r.sites)
    sites.push_back({s.id,{s.position_m.x,s.position_m.y,s.position_m.z}});
  return spray::detail::ring_samples(nozzle,sites,r.position_tolerance_m);
}


// Parcel identity and the mass quantum are properties of the injector.
// Mesh ownership is supplied by the caller, never used as a random address.
inline spray::detail::InjectorSpec make_injector(
    const SprayInjectionSpec& input, std::uint64_t seed, double density,
    std::uint64_t material, std::uint64_t cell) {
  spray::detail::InjectorSpec injection{};
  injection.seed = seed;
  injection.injector_id = input.id;
  injection.shape = input.cone_half_angle_rad == 0
                        ? spray::detail::InjectorShape::point
                        : spray::detail::InjectorShape::cone;
  injection.origin_m = {input.origin_m.x, input.origin_m.y, input.origin_m.z};
  injection.axis = {input.axis.x, input.axis.y, input.axis.z};
  injection.cone_half_angle_rad = input.cone_half_angle_rad;
  injection.injection_speed_m_per_s = input.speed_m_per_s;
  injection.mass_flow_rate_kg_per_s = input.mass_flow_rate_kg_per_s;
  injection.represented_mass_per_parcel_kg =
      input.represented_mass_per_parcel_kg;
  injection.droplet_diameter_m = input.droplet_diameter_m;
  injection.droplet_mass_kg = density *
                              std::acos(-1.) / 6 * input.droplet_diameter_m *
                              input.droplet_diameter_m *
                              input.droplet_diameter_m;
  injection.temperature_k = input.temperature_k;
  injection.by_number = input.number_distribution.has_value();
  injection.liquid_material_fingerprint = material;
  injection.owner_global_cell = cell;
  return injection;
}

}  // namespace hundun::detail
