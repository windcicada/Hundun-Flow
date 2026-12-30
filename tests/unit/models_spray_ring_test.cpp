// SPDX-License-Identifier: Apache-2.0
#include "spray_parcel_detail.hpp"
#include "spray_ring_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace {
using namespace hundun::spray;
using namespace hundun::spray::detail;

double dot(Vector3 a, Vector3 b) {
  return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

bool near(double a, double b) {
  return std::abs(a - b) < 2.e-13;
}

bool check_ring() {
  const SprayRing ring{{.031, -.078, .15}, {2., -3., 6.}, .0023, .31, 19.};
  const Vector3 n{2./7., -3./7., 6./7.};
  constexpr std::size_t count = 37;
  const auto points = uniform_ring(ring, {3., 2., 0.}, count);
  if (points.size() != count) return false;
  if (!uniform_ring(ring, {.2, -.3, .6}, count).empty()) {
    std::fputs("parallel reference cannot define an azimuth\n", stderr);
    return false;
  }

  // One meter for the entire physical injector, irrespective of the site count.
  InjectorSpec spec{};
  spec.injector_id = 8;
  spec.origin_m = ring.center_m;
  spec.axis = ring.axis;
  spec.injection_speed_m_per_s = ring.speed_m_per_s;
  spec.mass_flow_rate_kg_per_s = .0025;
  spec.represented_mass_per_parcel_kg = 1.e-9;
  spec.droplet_mass_kg = 1.e-10;
  spec.droplet_diameter_m = 6.e-5;
  spec.temperature_k = 380.;
  spec.liquid_material_fingerprint = 42;
  const auto feed = injection_interval(spec, {4.e-10, 13}, 7, 5.e-6, 32);
  if (!feed.succeeded() || feed.parcel_count != 12 || feed.next_ordinal != 25 ||
      std::abs(feed.injected_mass_kg - 12.e-9) > 1.e-22 ||
      std::abs(feed.residual_mass_after_kg - 9.e-10) > 1.e-22) return false;

  std::vector<RingSite> sites;
  Vector3 sum{};
  for (std::size_t i = 0; i < count; ++i) {
    const auto& p = points[i];
    const double a = 2.*std::acos(-1.)*i/count;
    const Vector3 u{3./std::sqrt(13.), 2./std::sqrt(13.), 0.};
    const Vector3 v{-12./(7.*std::sqrt(13.)), 18./(7.*std::sqrt(13.)), 13./(7.*std::sqrt(13.))};
    if (p.id != i + 1) return false;
    for (int k = 0; k < 3; ++k) {
      const double radial = u[k]*std::cos(a) + v[k]*std::sin(a);
      if (!near(p.position_m[k], ring.center_m[k] + ring.radius_m*radial) ||
          !near(p.velocity_m_per_s[k], 19.*(std::cos(.31)*n[k] + std::sin(.31)*radial)))
        return false;
      sum[k] += p.velocity_m_per_s[k];
    }
    if (!near(std::sqrt(dot(p.velocity_m_per_s, p.velocity_m_per_s)), 19.) ||
        !near(dot(p.velocity_m_per_s, n), 19.*std::cos(.31))) return false;
    sites.push_back({5*p.id + 3, p.position_m});
  }
  for (int k = 0; k < 3; ++k)
    if (!near(sum[k]/count, 19.*std::cos(.31)*n[k])) return false;

  // Point IDs survive reshuffling, and rounded input coordinates are preserved.
  sites.front().position_m[0] += 3.e-9;
  std::reverse(sites.begin(), sites.end());
  const auto table = ring_samples(ring, sites, 1.e-8);
  if (table.size() != count) return false;
  for (std::size_t i = 0; i < count; ++i) {
    const auto& p = table[i];
    const auto& site = sites[count - 1 - i];
    if (p.id != site.id || p.position_m != site.position_m ||
        !near(std::sqrt(dot(p.velocity_m_per_s, p.velocity_m_per_s)), 19.) ||
        !near(dot(p.velocity_m_per_s, n), 19.*std::cos(.31))) return false;
  }
  sites.back().id = sites.front().id;
  return ring_samples(ring, sites, 1.e-8).empty();
}
}  // namespace

int main() {
  if (!check_ring()) {
    std::fputs("inclined ring or single-injector budget mismatch\n", stderr);
    return 1;
  }
  std::puts("inclined ring: 37 sites, 1 injector, 12 parcels, 9e-10 kg remaining");
  return 0;
}
