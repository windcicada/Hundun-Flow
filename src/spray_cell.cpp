// SPDX-License-Identifier: Apache-2.0
#include "supersonic_case_detail.hpp"
#include "spray_film_bridge_detail.hpp"
#include "spray_work_detail.hpp"
#include "case.hpp"

#include <algorithm>
#include <cmath>

namespace hundun::detail {
namespace {
using namespace spray::detail;

// One immutable carrier per flight. The mesh supplies the finest gas at
// departure, and can supply its physical boundary to the event driver.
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
        tab(film), breakup(film, 2), segments(controls.maximum_local_segments),
        maximum(controls.maximum_substep_s), minimum(controls.minimum_substep_s),
        tolerance(controls.relative_tolerance) {}

  const spray::detail::LiquidAsset liquid;
  CellSample sample;
  spray::detail::FilmEnvironmentBridge film;
  spray::detail::FixedAsParcelIntervalProvider interval;
  spray::detail::FixedTabEvolutionProvider tab;
  spray::detail::FixedTabEventBreakupProvider breakup;
  struct Flight { GasDrop value; double start, duration; std::array<double,3> path{}; };
  std::vector<Flight> jobs;
  std::size_t segments;
  double maximum, minimum, tolerance;
};

void bind_cell_film(GasCase& c, const SpraySpec& spec, const spray::detail::LiquidAsset& source) {
  c.amr.spray.film = std::make_shared<FilmCell>(*c.mechanism.provider(), spec, source);
}

bool advance_cell_film(FilmCell& lane, const GasCase& c, const GasDrop& drop,
                       const GasRecovery& state, double dt, std::uint64_t step,
                       DropResult& out) {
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

  // The parent and its descendants sample the same departure leaf. Each
  // child starts at the physical trigger time, even after a second split.
  const auto& plan = c.amr.spray;
  auto& pending = lane.jobs;
  pending.clear();
  pending.push_back({drop, 0., dt});
  for (auto& x : out.reach) x = 0.;
  spray::detail::ParcelEventsInput input;
  input.revision = rev;
  input.interval = &lane.interval;
  input.geometry = out.geometry ? out.geometry : &sample;
  input.minimum_substep_s = lane.minimum;
  input.relative_tolerance = lane.tolerance;
  if (plan.tab) {
    input.tab_evolution = &lane.tab;
    input.breakup = &lane.breakup;
  }
  while (!pending.empty()) {
    const auto job = pending.back();
    pending.pop_back();
    input.accepted_parcel = job.value.state;
    // A newly generated ID starts its own breakup sequence. Generation
    // records ancestry only and is not the ordinal of the current parcel.
    input.accepted_auxiliary = {job.value.deformation, job.value.rate, 0, {}};
    input.elapsed_offset_s = job.start;
    input.duration_s = job.duration;
    input.initial_substep_s = std::min(lane.maximum, job.duration);
    const auto result = spray::detail::integrate_parcel_events(input);
    if (!result.available ||
        result.parent_removed != (result.complete_evaporation || result.breakup_requested ||
                                  result.physical_outlet))
      return false;
    if (plan.tab) {
      if (result.segment_count > lane.segments - out.segments) return false;
      out.segments += result.segment_count;
    }
    // A reflection can bring the endpoint arbitrarily close to its start.
    // Retain the travel to the wall in the flight CFL, including ancestors.
    auto path=job.path;
    for (int d=0; d<3; ++d) {
      double x=out.geometry ? job.value.state.position_m[d] : drop.state.position_m[d];
      for(std::size_t j=0;out.geometry && j<result.event_count;++j) {
        const auto& e=result.events[j];
        if(!e.applied || e.kind!=spray::detail::ParcelEventKind::wall_collision) continue;
        path[d]+=std::abs(e.contact_position_m[d]-x);
        x=e.contact_position_m[d];
      }
      path[d]+=std::abs(result.parcel.position_m[d]-x);
      if (!std::isfinite(path[d])) return false;
      out.reach[d]=std::max(out.reach[d],path[d]);
      out.wall[d+1]-=result.wall_exchange.momentum_kg_m_per_s[d];
    }
    if (result.physical_outlet) {
      const auto exit=plan.totals({result.parcel,result.auxiliary.tab_deformation,
                                   result.auxiliary.tab_deformation_rate_per_s,job.value.generation});
      for(int j=0;j<5;++j) out.escaped[j]+=exit[j];
      ++out.departed;
    } else if (result.breakup_requested) {
      const auto& family = result.children;
      if (!plan.tab || !family.available || family.child_count != 2 ||
          pending.size() + out.active.size() + family.child_count > plan.capacity ||
          !record_breakup(result.breakup_budget, input.energy_absolute_tolerance_j,
                          input.relative_tolerance, out.conversion))
        return false;
      for (std::size_t j=0; j<family.child_count; ++j) {
        const GasDrop child{family.children[j], 0., 0., job.value.generation+1};
        if (result.children_remaining_duration_s > 0.)
          pending.push_back({child, job.start + result.advanced_duration_s,
                             result.children_remaining_duration_s, out.geometry ? path : job.path});
        else
          out.active.push_back(child);
      }
    } else if (result.complete_evaporation) {
      ++out.evaporated;
    } else {
      out.active.push_back({result.parcel, result.auxiliary.tab_deformation,
                            result.auxiliary.tab_deformation_rate_per_s, job.value.generation});
    }
  }
  return true;
}
}  // namespace hundun::detail
