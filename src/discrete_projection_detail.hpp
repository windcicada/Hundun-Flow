// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "flow_pressure_face_detail.hpp"
#include "types.hpp"

namespace hundun::detail::projection {

// Private stationary internal-face experiment, SI. Centre-to-centre vector
// and face area both point P -> N. Require S.d > 0 and 0 <= weight <= 1.
// Use the same geometry and donor on both sides of a partition.
struct Face {
  Real3 area, centres;
  double weight;  // interpolation weight of N
};
struct Cell {
  double density;      // positive, at the current stage
  Real3 net_gradient;  // grad(p) minus the body force per unit volume
};
struct Metric {
  double density;    // harmonic interpolation
  double geometric;  // |S|^2 / (S.d)
  double gradient;   // secant defect times geometry, N/m
  double jump;       // secant defect, Pa
  double area;
};

// The source integral is along the same segment as the pressure jump.
// A resolved affine pressure and a balanced piecewise source must produce
// no extra face impulse. The oblique component is retained through d.
inline Metric metric(Face f, Cell l, Cell r, double pressure_jump,
                     double source_integral) noexcept {
  const auto s = f.area;
  const auto d = f.centres;
  const double ss = s.x*s.x + s.y*s.y + s.z*s.z;
  const double sd = s.x*d.x + s.y*d.y + s.z*d.z;
  const double a = (1. - f.weight) / l.density;
  const double b = f.weight / r.density;
  const double rho = 1. / (a+b);
  const auto along = [&](Real3 g) { return g.x*d.x + g.y*d.y + g.z*d.z; };
  const double line = rho * (a*along(l.net_gradient) + b*along(r.net_gradient));
  const double gap = (pressure_jump - source_integral) - line;
  return {rho, ss/sd, (ss/sd)*gap, gap, std::sqrt(ss)};
}

// Optional acoustic initialization on a fresh mesh only. A restart with a
// recorded history must use that history, even at a zero diagonal stage.
inline double initial_history(Metric m, double sound) noexcept {
  return -.5 * m.area * m.jump / sound;
}

struct Trace {
  double flow;      // m^3/s, pressure is already present in cell_flow
  double history;   // kg/s, rho_f * (flow - cell_flow)
  double rate;      // kg/s^2, implicit time derivative of that history
  double mobility;  // m^3/(s Pa), frozen compact part of dQ/d(pP-pN)
};

// B is the known stage history including all preceding stage rates.
// The momentum diagonal excludes the time term, in kg/(m^3 s), >= 0.
// cell_flow is the skew-corrected interpolated *physical* cell velocity
// dotted with S. Do not also apply this correction to a free predictor.
inline Trace project(Metric m, double cell_flow, double base, double h,
                     double diagonal) noexcept {
  const double inverse = 1. / (m.density + h*diagonal);
  const double offset = (base - h*m.gradient) * inverse;
  return {cell_flow + offset, m.density*offset,
          -m.gradient - diagonal*offset, h*m.geometric*inverse};
}

// Stage pressure as unknown, full isentropic donor response. Apertures,
// nonorthogonal gradients, limiters and sign changes use the true residual.
inline PressureResponse mass_response(Trace face, double donor_density,
                                      double donor_sound) noexcept {
  const double acoustic = donor_density * face.mobility;
  const double advective = face.flow / (donor_sound*donor_sound);
  return {acoustic + std::max(0.,advective), acoustic - std::min(0.,advective)};
}

struct Storage {
  double volume;  // m^3/Pa
  double mass;    // kg/(s Pa)
};

// Positive implicit h only. The volume equation adds h * mobility on
// each edge. The mass equation instead uses mass_response directly.
inline Storage storage(double volume, double density, double sound, double h) noexcept {
  const double v = volume / (sound*sound);
  return {v/density, v/h};
}

}  // namespace hundun::detail::projection
