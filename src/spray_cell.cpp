// SPDX-License-Identifier: Apache-2.0
#include "supersonic_case_detail.hpp"
#include "spray_film_bridge_detail.hpp"
#include "case.hpp"

#include <algorithm>
#include <cmath>

namespace hundun::detail {
namespace {
using namespace spray::detail;

// One immutable carrier per flight. The mesh supplies the finest gas at
// departure, then handles wall, periodic and outlet crossings in land().
// This sampler does not gather neighbours or apply any gas source.
struct CellSample final : ParcelGasStateProvider, ParcelEventGeometryProvider {
  ParcelGasSample gas;
  std::vector<double> mass;

  explicit CellSample(std::size_t n) : mass(n) {}

  ParcelGasSample sample(const spray::SprayParcelState&, double, ParcelPass,
                         portable::Revision rev, double* y, std::size_t size) const noexcept override {
    if (!y || size != mass.size() || rev != gas.revision) return {};
    std::copy(mass.begin(), mass.end(), y);
    return gas;
  }

  ParcelEventQueryReport query(const spray::SprayParcelState&, const spray::SprayParcelState&,
                               double, double, ParcelPass, portable::Revision rev) const noexcept override {
    return {rev == gas.revision, rev};
  }
};
}  // namespace

// The provider, integration workspace and asset live for the whole case.
// Film queries and adaptive parcel substeps are shared with the pressure solver.
class FilmCell {
 public:
  FilmCell(portable::GasQueryProvider& gas, const SpraySpec& controls,
           const spray::detail::LiquidAsset& source)
      : liquid(source), sample(source.gas_identity.species_names.size()),
        film(liquid, gas, sample, {0,1,1}), interval(film),
        maximum(controls.maximum_substep_s), minimum(controls.minimum_substep_s),
        tolerance(controls.relative_tolerance) {}

  const spray::detail::LiquidAsset liquid;
  CellSample sample;
  spray::detail::FilmEnvironmentBridge film;
  spray::detail::FixedAsParcelIntervalProvider interval;
  double maximum, minimum, tolerance;
};

void bind_cell_film(GasCase& c, const SpraySpec& spec, const spray::detail::LiquidAsset& source) {
  c.amr.spray.film = std::make_shared<FilmCell>(*c.mechanism.provider(), spec, source);
}

bool advance_cell_film(FilmCell& lane, const GasCase& c, const GasDrop& drop,
                       const GasRecovery& state, double dt, std::uint64_t step,
                       DropResult& out) noexcept {
  if (!step || !(dt > 0.)) return false;
  auto& sample = lane.sample;
  const auto& q = state.primitive;
  const auto& u = q.velocity;
  if (!c.mechanism.composition({q.fractions.data,q.fractions.size},
                               {sample.mass.data(),sample.mass.size()})) return false;
  const portable::Revision rev{step-1,c.identity,1};
  sample.gas = {portable::Status::success, rev, lane.liquid.gas_identity.composition_fingerprint,
                q.pressure_pa, state.enthalpy, {u.x,u.y,u.z}, sample.mass.size()};
  if (lane.film.bind_revision(rev) != portable::Status::success) return false;

  spray::detail::ParcelEventsInput input;
  input.accepted_parcel = drop.state;
  input.revision = rev;
  input.interval = &lane.interval;
  input.geometry = &sample;
  input.duration_s = dt;
  input.initial_substep_s = std::min(lane.maximum, dt);
  input.minimum_substep_s = lane.minimum;
  input.relative_tolerance = lane.tolerance;
  const auto result = spray::detail::integrate_parcel_events(input);
  if (!result.available || result.breakup_requested || result.physical_outlet ||
      result.parent_removed != result.complete_evaporation) return false;
  for (int d=0; d<3; ++d) {
    out.reach[d] = result.parcel.position_m[d] - drop.state.position_m[d];
    if (!std::isfinite(out.reach[d])) return false;
  }
  if (!result.parent_removed) {
    out.active[0] = drop;
    out.active[0].state = result.parcel;
    out.count = 1;
  }
  return true;
}
}  // namespace hundun::detail
