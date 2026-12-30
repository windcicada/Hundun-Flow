// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "spray.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

namespace hundun::spray::detail {

// One physical nozzle. The cone half angle is measured from the downstream
// axis (the full included angle is twice this value). Speed is |v| in m/s.
// Mass, parcel ordinals and random draws remain with the single injector.
struct SprayRing {
  Vector3 center_m{};
  Vector3 axis{};
  double radius_m{};
  double cone_half_angle_rad{};
  double speed_m_per_s{};
};

struct RingSite {
  std::uint64_t id{};
  Vector3 position_m{};
};

struct RingSample {
  std::uint64_t id{};
  Vector3 position_m{};
  Vector3 velocity_m_per_s{};
};

namespace ring {
inline double dot(const Vector3& a, const Vector3& b) {
  return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

inline Vector3 cross(const Vector3& a, const Vector3& b) {
  return {a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]};
}

inline bool normalize(Vector3& v, double minimum = 0.) {
  const double d = std::hypot(v[0], v[1], v[2]);
  if (!(d > minimum) || !std::isfinite(d)) return false;
  for (auto& x : v) x /= d;
  return true;
}

struct Frame {
  Vector3 normal;
  double axial;
  double radial;

  bool set(const SprayRing& nozzle) {
    normal = nozzle.axis;
    const double a = nozzle.cone_half_angle_rad;
    if (!normalize(normal) || !(a >= 0. && a < .5*std::acos(-1.)) ||
        !(nozzle.radius_m > 0.) || !std::isfinite(nozzle.radius_m) ||
        !(nozzle.speed_m_per_s >= 0.) || !std::isfinite(nozzle.speed_m_per_s))
      return false;
    for (double x : nozzle.center_m)
      if (!std::isfinite(x)) return false;
    axial = nozzle.speed_m_per_s*std::cos(a);
    radial = nozzle.speed_m_per_s*std::sin(a);
    return true;
  }

  Vector3 velocity(const Vector3& outward) const {
    Vector3 v{};
    for (int k = 0; k < 3; ++k) v[k] = axial*normal[k] + radial*outward[k];
    return v;
  }
};
}  // namespace ring

// Keep measured positions for mesh location. Only the direction is projected
// onto the nozzle plane, so rounding cannot change axial speed or speed norm.
// Return an empty batch for invalid geometry. IDs need not be contiguous.
inline std::vector<RingSample> ring_samples(const SprayRing& nozzle,
                                             const std::vector<RingSite>& sites,
                                             double position_tolerance_m) {
  ring::Frame frame;
  if (!frame.set(nozzle) ||
      !(position_tolerance_m >= 0. && position_tolerance_m < nozzle.radius_m))
    return {};
  std::vector<RingSample> out;
  out.reserve(sites.size());
  for (const auto& s : sites) {
    Vector3 radial{};
    for (int k = 0; k < 3; ++k) radial[k] = s.position_m[k] - nozzle.center_m[k];
    const double offset = ring::dot(radial, frame.normal);
    if (std::abs(offset) > position_tolerance_m) return {};
    for (int k = 0; k < 3; ++k) radial[k] -= offset*frame.normal[k];
    const double radius = std::hypot(radial[0], radial[1], radial[2]);
    if (!(radius > 0.) || std::abs(radius - nozzle.radius_m) > position_tolerance_m)
      return {};
    for (double& x : radial) x /= radius;
    out.push_back({s.id, s.position_m, frame.velocity(radial)});
  }
  std::sort(out.begin(), out.end(), [](const auto& a, const auto& b) { return a.id < b.id; });
  for (std::size_t i = 1; i < out.size(); ++i)
    if (out[i - 1].id == out[i].id) return {};
  return out;
}

// Point 1 follows the projected reference. Increasing IDs follow the right
// hand rule around the axis. Neither rank nor local cell order enters the frame.
inline std::vector<RingSample> uniform_ring(const SprayRing& nozzle,
                                            Vector3 reference, std::size_t count) {
  ring::Frame frame;
  if (!count || !frame.set(nozzle) || !ring::normalize(reference)) return {};
  const auto& n = frame.normal;
  Vector3 tangent = ring::cross(n, reference);
  // Normalizing proportional vectors independently can leave a few ulps.
  if (!ring::normalize(tangent, 8.*std::numeric_limits<double>::epsilon())) return {};
  auto first = ring::cross(tangent, n);
  if (!ring::normalize(first)) return {};
  tangent = ring::cross(n, first);
  const double step = 2.*std::acos(-1.)/static_cast<double>(count);
  std::vector<RingSample> out;
  out.reserve(count);
  for (std::size_t i = 0; i < count; ++i) {
    const double a = step*static_cast<double>(i);
    const double c = std::cos(a), s = std::sin(a);
    Vector3 position{}, radial{};
    for (int k = 0; k < 3; ++k) {
      radial[k] = c*first[k] + s*tangent[k];
      position[k] = nozzle.center_m[k] + nozzle.radius_m*radial[k];
      if (!std::isfinite(position[k])) return {};
    }
    out.push_back({i + 1, position, frame.velocity(radial)});
  }
  return out;
}
}  // namespace hundun::spray::detail
