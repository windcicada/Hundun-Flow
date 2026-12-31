// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "data_case_ids.hpp"
#include "app_case_detail.hpp"
#include "case.hpp"
#include <cmath>
#include <limits>

namespace hundun::detail {
inline bool marker_spray_supported(const ValidatedModel &m) {
  return !m.spray || !m.immersed_boundary || !m.immersed_boundary->marker_file ||
         (m.immersed_boundary->stl_file.empty() &&
          m.time.scheme == TimeScheme::cn_be &&
          m.spray->breakup == SprayBreakupModel::none &&
          m.spray->evaporation == spray::EvaporationModel::abramzon_sirignano);
}
inline bool valid_spray_spec(const SpraySpec &s, bool blocks = false) {
  if (s.reversible && (!blocks || s.evaporation != spray::EvaporationModel::abramzon_sirignano))
    return false;
  const auto finite = [](Real3 p) {
    return std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z);
  };
  const auto positive = [](double x) { return std::isfinite(x) && x > 0; };
  if (!case_id::known(s.breakup) || !case_id::known(s.evaporation) ||
      s.liquid_file.empty() || s.liquid_file.has_parent_path() ||
      s.liquid_file.extension() != ".asset" ||
      s.liquid_file.native().size() > 255 ||
      s.liquid_file.native().find(std::filesystem::path::value_type{}) != std::filesystem::path::string_type::npos ||
      !s.liquid_fingerprint || !s.maximum_local_parcels ||
      s.maximum_local_parcels >
          std::uint32_t(std::numeric_limits<int>::max() / 18) ||
      !s.maximum_local_segments ||
      s.maximum_local_segments >
          std::uint32_t(std::numeric_limits<int>::max() / 32) ||
      !positive(s.maximum_substep_s) || !positive(s.minimum_substep_s) ||
      s.minimum_substep_s > s.maximum_substep_s ||
      !positive(s.relative_tolerance) || s.relative_tolerance >= 1 ||
      s.injectors.empty() || s.injectors.size() > 64)
    return false;
  std::size_t remaining = kMaxReferencedFileBytes / sizeof(SprayInjectionSite);
  for (std::size_t i = 0; i < s.injectors.size(); ++i) {
    const auto &v = s.injectors[i];
    const double axis_norm = std::hypot(v.axis.x, v.axis.y, v.axis.z);
    if (!v.id || !finite(v.origin_m) || !finite(v.axis) ||
        !positive(axis_norm) || !std::isfinite(v.cone_half_angle_rad) ||
        v.cone_half_angle_rad < 0 ||
        v.cone_half_angle_rad >= 1.5707963267948966 ||
        !std::isfinite(v.speed_m_per_s) || v.speed_m_per_s < 0 ||
        !std::isfinite(v.mass_flow_rate_kg_per_s) ||
        v.mass_flow_rate_kg_per_s < 0 || !positive(v.temperature_k)) return false;
    if (v.number_distribution) {
      const auto &d=*v.number_distribution;
      if (v.represented_mass_per_parcel_kg != 0. || v.droplet_diameter_m != 0. ||
          !positive(d.multiplicity) || (!v.ring && (d.nearest || d.last_at_site)) ||
          d.knots.size()<2 || d.knots.size()>remaining ||
          d.knots.front().cdf!=0. || d.knots.back().cdf!=1. ||
          !(d.knots.front().diameter_m>=0.)) return false;
      remaining -= d.knots.size();
      for (std::size_t k=1; k<d.knots.size(); ++k)
        if (!(d.knots[k-1].cdf<d.knots[k].cdf &&
              d.knots[k-1].diameter_m<d.knots[k].diameter_m &&
              std::isfinite(d.knots[k].diameter_m))) return false;
    } else if (!positive(v.represented_mass_per_parcel_kg) ||
               !positive(v.droplet_diameter_m)) return false;
    if (v.ring) {
      const auto &r = *v.ring;
      if (!positive(r.radius_m)) return false;
      const auto n = r.sites.empty() ? r.count : r.sites.size();
      if (!n || n > remaining) return false;
      remaining -= n;
      if (r.sites.empty()) {
        if (!finite(r.reference) || r.position_tolerance_m != 0) return false;
      } else {
        if (r.count || r.reference.x || r.reference.y || r.reference.z ||
            !(r.position_tolerance_m >= 0 && r.position_tolerance_m < r.radius_m))
          return false;
        for (std::size_t k = 0; k < n; ++k)
          if (!finite(r.sites[k].position_m) || (k && r.sites[k-1].id >= r.sites[k].id)) return false;
      }
    }
    for (std::size_t j = 0; j < i; ++j)
      if (s.injectors[j].id == v.id)
        return false;
  }
  return true;
}

template <class Writer> bool write_spray(Writer &w, const SpraySpec &s) {
  if (!w.text(s.liquid_file.generic_string()))
    return false;
  w.u64(s.liquid_fingerprint);
  w.u64(s.seed);
  w.u32(s.maximum_local_parcels);
  w.u32(s.maximum_local_segments);
  w.real(s.maximum_substep_s);
  w.real(s.minimum_substep_s);
  w.real(s.relative_tolerance);
  w.choice(s.breakup);
  // Zero was never a valid injector count. Prefix only the extended
  // payload, leaving point and filled-cone models byte compatible.
  bool extended = false, numbered = false;
  for (const auto &v : s.injectors) {
    numbered |= v.number_distribution.has_value();
    extended |= v.ring.has_value() || numbered;
  }
  if (extended) w.u32(0);
  if (numbered) w.u32(0); // a second sentinel adds number tables before site data
  w.u32(static_cast<std::uint32_t>(s.injectors.size()));
  for (const auto &v : s.injectors) {
    w.u64(v.id);
    w.real3(v.origin_m);
    w.real3(v.axis);
    w.real(v.cone_half_angle_rad);
    w.real(v.speed_m_per_s);
    w.real(v.mass_flow_rate_kg_per_s);
    w.real(v.represented_mass_per_parcel_kg);
    w.real(v.droplet_diameter_m);
    w.real(v.temperature_k);
    if (!extended) continue;
    if (numbered) {
      if (v.number_distribution) {
        const auto &d=*v.number_distribution;
        w.u32(static_cast<std::uint32_t>(d.knots.size()));
        w.real(d.multiplicity);
        w.u32((d.nearest?1U:0U) | (d.last_at_site?2U:0U));
        for (const auto &p:d.knots) { w.real(p.diameter_m); w.real(p.cdf); }
      } else w.u32(0);
    }
    if (!v.ring) { w.u32(0); continue; }
    const auto &r = *v.ring;
    w.u32(r.sites.empty() ? 1 : 2);
    w.real(r.radius_m);
    if (r.sites.empty()) {
      w.u32(r.count);
      w.real3(r.reference);
    } else {
      w.u32(static_cast<std::uint32_t>(r.sites.size()));
      w.real(r.position_tolerance_m);
      for (const auto &site : r.sites) {
        w.u64(site.id);
        w.real3(site.position_m);
      }
    }
  }
  return true;
}

template <class Reader> bool read_spray(Reader &r, SpraySpec &s) {
  std::string file;
  std::uint32_t count{};
  if (!r.text(file) || !r.u64(s.liquid_fingerprint) || !r.u64(s.seed) ||
      !r.u32(s.maximum_local_parcels) || !r.u32(s.maximum_local_segments) ||
      !r.real(s.maximum_substep_s) || !r.real(s.minimum_substep_s) ||
      !r.real(s.relative_tolerance) || !r.choice(s.breakup) ||
      !r.u32(count)) return false;
  const bool extended = !count;
  if (extended && !r.u32(count)) return false;
  const bool numbered = !count;
  if ((numbered && !r.u32(count)) || !count || count > 64)
    return false;
  s.liquid_file = std::move(file);
  s.injectors.resize(count);
  for (auto &v : s.injectors) {
    v.ring.reset();
    v.number_distribution.reset();
    if (!r.u64(v.id) || !r.real3(v.origin_m) || !r.real3(v.axis) ||
        !r.real(v.cone_half_angle_rad) || !r.real(v.speed_m_per_s) ||
        !r.real(v.mass_flow_rate_kg_per_s) ||
        !r.real(v.represented_mass_per_parcel_kg) ||
        !r.real(v.droplet_diameter_m) || !r.real(v.temperature_k))
      return false;
    if (!extended) continue;
    std::uint32_t kind{}, n{};
    if (numbered) {
      if (!r.u32(n) || n > kMaxWireBytes/16) return false;
      if (n) {
        auto &d=v.number_distribution.emplace();
        std::uint32_t flags{};
        if (!r.real(d.multiplicity) || !r.u32(flags) || flags>3U) return false;
        d.nearest = (flags & 1U) != 0;
        d.last_at_site = (flags & 2U) != 0;
        d.knots.resize(n);
        for (auto &p:d.knots) if (!r.real(p.diameter_m) || !r.real(p.cdf)) return false;
      }
    }
    if (!r.u32(kind) || kind > 2) return false;
    if (!kind) continue;
    auto &ring = v.ring.emplace();
    if (!r.real(ring.radius_m) || !r.u32(n) || !n) return false;
    if (kind == 1) {
      ring.count = n;
      if (!r.real3(ring.reference)) return false;
    } else {
      if (n > kMaxWireBytes / 32 || !r.real(ring.position_tolerance_m)) return false;
      ring.sites.resize(n);
      for (auto &site : ring.sites)
        if (!r.u64(site.id) || !r.real3(site.position_m)) return false;
    }
  }
  return valid_spray_spec(s);
}

template <class Hash> void hash_spray(Hash &h, const SpraySpec &s) {
  // Preserve the established identity of A-S inputs and native Restarts.
  if (s.evaporation != spray::EvaporationModel::abramzon_sirignano) {
    h.text("spray-evaporation-v1");
    h.integer(case_id::encode(s.evaporation));
  }
  h.text("spray-case-v1");
  h.text(s.liquid_file.generic_string());
  h.integer(s.liquid_fingerprint);
  h.integer(s.seed);
  h.integer(s.maximum_local_parcels);
  h.integer(s.maximum_local_segments);
  h.real(s.maximum_substep_s);
  h.real(s.minimum_substep_s);
  h.real(s.relative_tolerance);
  h.integer(case_id::encode(s.breakup));
  h.integer(s.injectors.size());
  for (const auto &v : s.injectors) {
    h.integer(v.id);
    for (double x :
         {v.origin_m.x, v.origin_m.y, v.origin_m.z, v.axis.x, v.axis.y,
          v.axis.z, v.cone_half_angle_rad, v.speed_m_per_s,
          v.mass_flow_rate_kg_per_s, v.represented_mass_per_parcel_kg,
          v.droplet_diameter_m, v.temperature_k})
      h.real(x);
    if (v.number_distribution) {
      const auto &d=*v.number_distribution;
      h.text("number_cdf_injector_v1");
      h.real(d.multiplicity);
      h.integer(d.nearest?1U:0U); h.integer(d.last_at_site?1U:0U);
      h.integer(d.knots.size());
      for (const auto &p:d.knots) { h.real(p.diameter_m); h.real(p.cdf); }
    }
    if (v.ring) {
      const auto &r = *v.ring;
      h.text("spray-ring");
      h.real(r.radius_m);
      h.integer(r.count);
      h.real(r.reference.x); h.real(r.reference.y); h.real(r.reference.z);
      h.real(r.position_tolerance_m);
      h.integer(r.sites.size());
      for (const auto &site : r.sites) {
        h.integer(site.id);
        h.real(site.position_m.x); h.real(site.position_m.y); h.real(site.position_m.z);
      }
    }
  }
}
} // namespace hundun::detail
