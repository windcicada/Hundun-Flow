// SPDX-License-Identifier: Apache-2.0
#include "supersonic_flux.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace hundun {
namespace {

double dot(Real3 x, Real3 y) noexcept {
  return x.x * y.x + x.y * y.y + x.z * y.z;
}

Real3 combine(double a, Real3 x, double b, Real3 y) noexcept {
  return {a*x.x + b*y.x, a*x.y + b*y.y, a*x.z + b*y.z};
}

bool admissible(const GasFace& s, std::size_t count) noexcept {
  return s.fractions.size == count && (!count || s.fractions.data) &&
         s.density > 0 && s.pressure_pa > 0 && s.sound_speed > 0 && s.gamma > 1 &&
         std::isfinite(s.density) && std::isfinite(s.pressure_pa) &&
         std::isfinite(s.energy_density) && std::isfinite(s.sound_speed) &&
         std::isfinite(s.gamma) && std::isfinite(dot(s.velocity, s.velocity));
}

void advect(const GasFace& s, Real3 normal, double speed, GasFlux& f) noexcept {
  f.mass = speed * s.density;
  f.momentum = combine(f.mass, s.velocity, s.pressure_pa, normal);
  f.energy = speed * (s.energy_density + s.pressure_pa);
  for (std::size_t k = 0; k < f.species.size; ++k)
    f.species.data[k] = f.mass * s.fractions.data[k];
}

// In a straddling fan, distribute the two contributions once, including
// tangential momentum and the same mass coefficients for every species.
void hlle(const GasFace& l, const GasFace& r, Real3 n,
          double ul, double ur, GasFlux& f) noexcept {
  const double sl = f.left_speed, sr = f.right_speed;
  const double wl = sr / (sr - sl), wr = -sl / (sr - sl);
  const double vl = wl * (ul - sl), vr = wr * (ur - sr);
  const double ml = vl * l.density, mr = vr * r.density;
  f.mass = ml + mr;
  f.momentum = combine(1., combine(ml, l.velocity, mr, r.velocity),
                       wl*l.pressure_pa + wr*r.pressure_pa, n);
  f.energy = vl*l.energy_density + vr*r.energy_density +
             wl*ul*l.pressure_pa + wr*ur*r.pressure_pa;
  for (std::size_t k = 0; k < f.species.size; ++k)
    f.species.data[k] = ml*l.fractions.data[k] + mr*r.fractions.data[k];
}

// The star has the same composition as its incident state. Check both
// energy brackets without assuming that absolute internal energy is positive.
bool valid_star(const ThermodynamicsPlan& plan, const GasFace& s,
                double u, double contact, double impedance) noexcept {
  const double du = contact - u;
  const double e = s.energy_density / s.density - 0.5 * dot(s.velocity, s.velocity)
                   + du * (0.5 * du + s.pressure_pa / impedance);
  double h{}, cp{}, r{};
  const double lo = plan.minimum_temperature(), hi = plan.maximum_temperature();
  if (!plan.mixture_enthalpy(lo, s.fractions, h, cp, r)) return false;
  const double lower = h - r*lo;
  if (!plan.mixture_enthalpy(hi, s.fractions, h, cp, r)) return false;
  const double tol = 16. * std::numeric_limits<double>::epsilon() *
                     std::max(std::abs(s.energy_density / s.density), r*hi);
  return std::isfinite(e) && e >= lower - tol && e <= h - r*hi + tol;
}

GasFallback contact_flux(const ThermodynamicsPlan& plan, const GasFace& l,
                         const GasFace& r, Real3 n, double ul, double ur,
                         GasFlux& f, bool all_speed) noexcept {
  const double sl = f.left_speed, sr = f.right_speed;
  const double zl = l.density * (sl - ul), zr = r.density * (sr - ur);
  if (!(zl < 0. && zr > 0.)) return GasFallback::wave;
  const double sm = (r.pressure_pa - l.pressure_pa + zl*ul - zr*ur) / (zl - zr);
  const double margin = 32. * std::numeric_limits<double>::epsilon() * (sr - sl);
  if (!(sm - sl > margin && sr - sm > margin)) return GasFallback::wave;
  const double pl = l.pressure_pa + zl * (sm - ul);
  const double pr = r.pressure_pa + zr * (sm - ur);
  if (!(pl > 0. && pr > 0.)) return GasFallback::pressure;
  if (!valid_star(plan, l, ul, sm, zl) || !valid_star(plan, r, ur, sm, zr))
    return GasFallback::energy;

  const auto& s = sm >= 0. ? l : r;
  const double wave = sm >= 0. ? sl : sr;
  const double u = sm >= 0. ? ul : ur;
  const double p = sm >= 0. ? pl : pr;
  const double ratio = (wave - u) / (wave - sm);
  const double rho = s.density * ratio;
  const auto velocity = combine(1., s.velocity, sm - u, n);
  const double energy = ratio * s.energy_density +
                        (sm*p - u*s.pressure_pa) / (wave - sm);
  if (!(rho > 0.) || !std::isfinite(energy)) return GasFallback::energy;
  f.mass = sm * rho;
  f.momentum = combine(f.mass, velocity, p, n);
  f.energy = sm * (energy + p);
  if (all_speed) {
    // p* = weighted pressure + K (ul - ur). Keep the acoustic part of
    // the velocity jump and scale only the excess. A one-way wave has
    // |dp| ~ 2 K |du|. Use the same face velocity for pressure work.
    const double mach2 = std::max(dot(l.velocity,l.velocity)/(l.sound_speed*l.sound_speed),
                                  dot(r.velocity,r.velocity)/(r.sound_speed*r.sound_speed));
    if (mach2 < 1.) {
      const double jump = (-zl/(zr-zl))*zr*(ul-ur);
      const double excess = std::max(0., std::abs(jump)-0.5*std::abs(r.pressure_pa-l.pressure_pa));
      const double sub = 1.-std::sqrt(mach2);
      const double correction = -std::copysign(sub*sub*excess, jump);
      f.momentum = combine(1., f.momentum, correction, n);
      f.energy += sm * correction;
    }
  }
  for (std::size_t k = 0; k < f.species.size; ++k)
    f.species.data[k] = f.mass * s.fractions.data[k];
  return GasFallback::none;
}

}  // namespace

GasFace gas_face(const GasConserved& state, const GasRecovery& recovered) noexcept {
  const auto& q = recovered.primitive;
  return {state.density, q.pressure_pa, q.temperature_k, q.velocity,
          state.energy_density, recovered.sound_speed, recovered.gamma,
          {q.fractions.data, q.fractions.size}};
}

Status gas_flux(const SupersonicGas& gas, GasWave wave, Real3 n, const GasFace& l,
                const GasFace& r, GasFlux& f) noexcept {
  const auto count = gas.thermo().independent_species_count();
  if (!gas.thermo().fingerprint() || !admissible(l, count) || !admissible(r, count) ||
      !std::isfinite(dot(n,n)) || std::abs(dot(n,n) - 1.) > 1e-12 ||
      f.species.size != count || (count && !f.species.data))
    return {StatusCode::invalid_plan, 851U};
  const double ul = dot(l.velocity, n), ur = dot(r.velocity, n);
  // Bound the endpoint signals and the density-weighted acoustic fan.
  // The velocity jump term is the perfect-gas Roe correction. In mixtures
  // the local gamma average is an estimate, never a replacement EOS.
  const double rl = std::sqrt(l.density), rr = std::sqrt(r.density);
  const double a = rl / (rl + rr), b = rr / (rl + rr);
  const auto du = combine(1., r.velocity, -1., l.velocity);
  const double c = std::sqrt(a*l.sound_speed*l.sound_speed + b*r.sound_speed*r.sound_speed +
      0.5*a*b*(a*l.gamma + b*r.gamma - 1.)*dot(du,du));
  const double u = a*ul + b*ur;
  f.left_speed = std::min({ul - l.sound_speed, ur - r.sound_speed, u - c});
  f.right_speed = std::max({ul + l.sound_speed, ur + r.sound_speed, u + c});
  f.fallback = GasFallback::none;
  if (f.left_speed >= 0.) advect(l, n, ul, f);
  else if (f.right_speed <= 0.) advect(r, n, ur, f);
  else {
    if (wave != GasWave::hlle)
      f.fallback = contact_flux(gas.thermo(), l, r, n, ul, ur, f, wave == GasWave::all_speed);
    if (wave == GasWave::hlle || f.fallback != GasFallback::none) hlle(l, r, n, ul, ur, f);
  }
  if (!std::isfinite(f.mass) || !std::isfinite(f.energy) ||
      !std::isfinite(dot(f.momentum, f.momentum))) return {StatusCode::numerical_failure, 852U};
  for (std::size_t k = 0; k < count; ++k)
    if (!std::isfinite(f.species.data[k])) return {StatusCode::numerical_failure, 852U};
  return {};
}

}  // namespace hundun
