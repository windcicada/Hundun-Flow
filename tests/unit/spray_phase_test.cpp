// SPDX-License-Identifier: Apache-2.0
#include "spray_events_detail.hpp"
#include "spray_exchange_batch_detail.hpp"
#include "spray_vapor_detail.hpp"
#include <cmath>

namespace {
using namespace hundun::spray;
using namespace hundun::spray::detail;
namespace port = hundun::portable;

bool close(double a, double b, double rel = 1.e-9) {
  return std::abs(a-b) <= rel*(std::abs(a)+std::abs(b));
}

int rates() {
  LiquidPropertyPack pack;
  pack.material_fingerprint = 91;
  pack.minimum_temperature_k = 250.;
  pack.maximum_temperature_k = 650.;
  const auto constant = [](double value) {
    TemperatureCorrelation q;
    q.kind = TemperatureCorrelationKind::constant;
    q.c[0] = value;
    return q;
  };
  pack.density_kg_per_m3 = constant(750.);
  pack.cp_j_per_kg_k = constant(2200.);
  pack.latent_heat_j_per_kg = constant(2.5e5);
  pack.surface_tension_n_per_m = constant(.025);
  pack.viscosity_pa_s = constant(.0008);
  pack.saturation_pressure.antoine_a = 4.;
  pack.saturation_pressure.pressure_scale_pa = 1.;
  const LiquidPropertyService liquid(&pack, 1);
  FixedExchangeInput in;
  in.liquid_properties = &liquid;
  in.duration_s = 2.e-6;
  auto& p = in.committed_parcel;
  p.id = {1,2};
  p.liquid_material_fingerprint = 91;
  p.temperature_k = 350.;
  p.velocity_m_per_s[0] = 1.;
  p.droplet_diameter_m = 1.e-4;
  p.droplet_mass_kg = 750.*std::acos(-1.)/6.*std::pow(p.droplet_diameter_m,3);
  p.multiplicity = 4.;
  auto& a = in.predictor_environment;
  auto& b = in.corrector_environment;
  a.gas_temperature_k = p.temperature_k;
  a.gas_velocity_m_per_s = p.velocity_m_per_s;
  a.thermodynamic_pressure_pa = 1.e5;
  a.carrier_molecular_weight_kg_per_kmol = a.vapor_molecular_weight_kg_per_kmol = 100.;
  a.film_density_kg_per_m3 = .8;
  a.film_dynamic_viscosity_pa_s = 2.e-5;
  a.film_thermal_conductivity_w_per_m_k = .05;
  a.film_vapor_diffusivity_m2_per_s = 2.e-5;
  a.film_cp_j_per_kg_k = 1100.;
  a.vapor_absolute_thermochemical_enthalpy_j_per_kg = 1.1e6;
  a.gas_vapor_mass_fraction = .08;
  b = a;
  b.gas_vapor_mass_fraction = .12;
  b.gas_velocity_m_per_s[0] = 4.;
  b.vapor_absolute_thermochemical_enthalpy_j_per_kg -= 10.;
  if (integrate_fixed_exchange(in).succeeded()) return 1;
  a.reversible = b.reversible = true;
  const auto mixed = integrate_fixed_exchange(in);
  const auto& e = mixed.exchange;
  // Zero predictor slip, Sh*=2, Y_s=0.1. The incoming vapor has a
  // different velocity and specific enthalpy than the outgoing vapor.
  const double factor = 2.*std::acos(-1.)*a.film_density_kg_per_m3 *
      a.film_vapor_diffusivity_m2_per_s * p.droplet_diameter_m *
      p.multiplicity * in.duration_s;
  const double emitted = .5*factor*std::log1p((.1-.08)/.9);
  const double taken = e.vapor_withdrawal_kg;
  if (!mixed.succeeded() || !(taken > 0.) ||
      !close(taken+e.gas_mass_delta_kg, emitted) ||
      !close(e.vapor_momentum_to_gas_kg_m_per_s[0], emitted-4.*taken) ||
      !close(e.vapor_absolute_thermochemical_enthalpy_to_gas_j,
             emitted*a.vapor_absolute_thermochemical_enthalpy_j_per_kg -
             taken*b.vapor_absolute_thermochemical_enthalpy_j_per_kg) ||
      e.mass_closure_residual_kg != 0. ||
      std::abs(e.momentum_closure_residual_kg_m_per_s[0]) > 1.e-22) return 2;
  const auto at = [&](double y) {
    a.gas_vapor_mass_fraction = y;
    b = a;
    return integrate_fixed_exchange(in);
  };
  constexpr double eps = 1.e-4;
  const auto left = at(.1-eps), zero = at(.1), right = at(.1+eps);
  if (!left.succeeded() || !zero.succeeded() || !right.succeeded() ||
      zero.exchange.vapor_withdrawal_kg != 0. || zero.exchange.gas_mass_delta_kg != 0. ||
      !(left.exchange.gas_mass_delta_kg > 0. && right.exchange.gas_mass_delta_kg < 0.) ||
      !close((right.exchange.gas_mass_delta_kg-left.exchange.gas_mass_delta_kg)/(2.*eps),
             -factor/.9, 1.e-6)) return 3;
  return 0;
}

// The coarse step has zero net change. Only the first accepted half
// takes gas. The second emits the same mass into the same cell.
struct Turn final : ParcelIntervalProvider, ParcelEventGeometryProvider {
  ParcelIntervalReport advance(const SprayParcelState& p, double t, double dt,
                               ParcelPass, port::Revision rev) const noexcept override {
    ParcelIntervalReport r;
    r.revision = rev;
    r.available = r.exchange.available = true;
    r.elapsed_duration_s = dt;
    r.parcel = p;
    r.parcel.age_s += dt;
    const auto gain = .125*(std::abs(t-.25)-std::abs(t+dt-.25));
    r.parcel.droplet_mass_kg += gain;
    r.parcel.droplet_diameter_m *= std::cbrt(r.parcel.droplet_mass_kg/p.droplet_mass_kg);
    auto& e = r.exchange;
    e.parcel_liquid_mass_delta_kg = gain*p.multiplicity;
    e.gas_mass_delta_kg = e.vapor_mass_to_gas_kg = -e.parcel_liquid_mass_delta_kg;
    if (gain > 0.) e.vapor_withdrawal_kg = e.parcel_liquid_mass_delta_kg;
    return r;
  }
  ParcelEventQueryReport query(const SprayParcelState&, const SprayParcelState&,
                               double, double, ParcelPass, port::Revision rev) const noexcept override {
    ParcelEventQueryReport r;
    r.revision = rev;
    r.available = true;
    return r;
  }
};

int inventory() {
  Turn turn;
  ParcelEventsInput in;
  in.interval = &turn;
  in.geometry = &turn;
  in.duration_s = in.initial_substep_s = .5;
  auto& p = in.accepted_parcel;
  p.id = {1,2};
  p.liquid_material_fingerprint = 1;
  p.temperature_k = 300.;
  p.droplet_mass_kg = p.droplet_diameter_m = 1.;
  p.multiplicity = 4.;
  const auto r = integrate_parcel_events(in);
  if (!r.available || r.segment_count != 1 || r.exchange.gas_mass_delta_kg != 0. ||
      r.exchange.vapor_withdrawal_kg != .125 ||
      r.segments[0].exchange.vapor_withdrawal_kg != .125) return 4;
  // Empty first species in sample 0, empty closure in sample 1.
  // The four trailing root moments have no share in the inventory.
  double y[]{.25, .5};
  hundun::GasConserved u{1., {}, 0., {y,2}};
  double offsets[]{-.25,0.,0., .25,0.,0., 0.,0.,0., 0.,0.,0., 4.,3.,2.,1.};
  hundun::detail::metric::VaporInventory source{{&u,1},{offsets,16},4,16};
  double cap{};
  if (!source.valid(1,2) || !source.available(0,2,0,cap) || cap != 0. ||
      !source.available(0,2,2,cap) || cap != 0.) return 5;
  port::ExchangeCell cell{7,1.,1.,{}};
  cell.vapor_species = 1;
  cell.vapor_mass_kg = cap;
  port::ExchangeSegment row;
  row.global_cell = 7;
  row.parcel_id = p.id;
  row.vapor_species_index = cell.vapor_species;
  row.vapor_withdrawal_kg = r.segments[0].exchange.vapor_withdrawal_kg;
  port::ExchangeWorkspace workspace(1,2,3);
  auto result = workspace.evaluate({}, &cell,1,&row,1,0.,0.);
  if (result.available || result.cells || result.status != port::Status::unavailable) return 6;
  // Rebuild the same scratch on retry. The common field weight cancels.
  offsets[0] = -.125;
  offsets[3] = .125;
  if (!source.available(0,2,2,cap) || cap != .125) return 7;
  cell.vapor_mass_kg = cap;
  result = workspace.evaluate({}, &cell,1,&row,1,0.,0.);
  if (!result.available || result.cells[0].gas.gas_mass_delta_kg != 0.) return 8;
  port::ExchangeSegment pair[]{row,row};
  pair[1].parcel_id.low++;
  pair[1].delta.mass_delta_kg = -.25;
  const auto denied = workspace.evaluate({}, &cell,1,pair,2,0.,0.);
  if (denied.available || denied.status != port::Status::unavailable ||
      workspace.current(result)) return 9;
  const auto retry = workspace.evaluate({}, &cell,1,pair,1,0.,0.);
  if (!retry.available || !workspace.current(retry)) return 10;
  return 0;
}
}  // namespace

int main() {
  if (const auto code = rates()) return code;
  return inventory();
}
