// SPDX-License-Identifier: Apache-2.0
#include "mesh_focus_detail.hpp"
#include "spray_history_detail.hpp"
#include "spray_ring_dispatch_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <vector>

namespace {
using namespace hundun;
using namespace hundun::spray;
using namespace hundun::spray::detail;
using History = hundun::detail::ProductSprayHistory;
constexpr Int3 kCells{32, 8, 8};
constexpr int kCapacity = 128;
constexpr SprayRing kRing{{.016, .004, .004}, {2., -3., 6.}, .0023, .31, 19.};

void check(bool ok, const char* message) {
  if (ok) return;
  std::fprintf(stderr, "ring feed: %s\n", message);
  MPI_Abort(MPI_COMM_WORLD, 1);
}

// Before the mask is sealed every point is visible. During transfer each
// receiving rank can inspect only its own cells.
struct Grid final : ParcelLocationProvider {
  int rank{}, ranks{};
  bool local_only{};
  mutable int checks{};
  Status locate(const Vector3& x, portable::Revision rev,
                ParcelLocation& cell) const noexcept override {
    CartesianParcelLocationProvider grid({rev, {}, {.001, .001, .001}, kCells, ranks});
    const auto ok = grid.locate(x, rev, cell);
    if (ok && local_only && cell.owner_rank != rank) return {StatusCode::invalid_plan, 1};
    if (ok && local_only) ++checks;
    return ok;
  }
};

struct Run {
  Grid grid;
  RingDispatch dispatch;
  DeterministicInjector source;
  ParcelMigrationPlan migration;
  History history;
  InjectorSpec spec{};
  std::vector<RingSample> points;
  int anchor{};

  Run(int rank, int ranks) : dispatch(grid, rank, ranks) {
    grid.rank = rank;
    grid.ranks = ranks;
    points = uniform_ring(kRing, {3., 2., 0.}, 37);
    spec.seed = 5;
    spec.injector_id = 42;
    spec.origin_m = kRing.center_m;
    spec.axis = kRing.axis;
    spec.injection_speed_m_per_s = kRing.speed_m_per_s;
    spec.mass_flow_rate_kg_per_s = .0025;
    spec.represented_mass_per_parcel_kg = 1.e-9;
    spec.droplet_mass_kg = 1.e-10;
    spec.droplet_diameter_m = 6.e-5;
    spec.temperature_k = 380.;
    spec.liquid_material_fingerprint = 13;
    MeshPatch patch;
    check(bool(hundun::detail::make_mesh_patch(rank, ranks, kCells, patch)), "partition");
    ParcelLocation first;
    check(bool(grid.locate(points.front().position_m, {0, 1, 1}, first)), "anchor");
    anchor = first.owner_rank;
    check(bool(dispatch.bind(source, spec, points, {0, 1, 1})), "bind");
    check(source.configured() == (rank == anchor), "single meter");
    grid.local_only = true;
    check(bool(dispatch.seal({0, 1, 1})), "local mask");
    int checked{};
    MPI_Allreduce(&grid.checks, &checked, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    check(checked == int(points.size()), "check every site once");
    auto* meter = &source;
    if (source.configured()) {
      check(source.configured_spec().owner_global_cell == first.global_cell, "history cell");
      check(bool(source.reserve(kCapacity)), "reserve");
    }
    check(bool(history.configure(19, patch, kCells, kCapacity, spec.liquid_material_fingerprint,
                                 {&meter, source.configured() ? 1U : 0U}, {}, 1U << 24)), "history");
    check(bool(migration.configure(MPI_COMM_WORLD, kCells, patch, kCapacity, kCapacity)), "route");
  }

  void attempt(unsigned step, unsigned epoch, double dt, unsigned first, unsigned limit,
               bool reject) {
    const auto before = source.committed_state();
    std::vector<History::Parcel> trial;
    const auto old = history.accepted_parcels();
    for (std::size_t i = 0; i < old.size; ++i) trial.push_back(old.data[i]);
    if (source.configured()) {
      const auto batch = source.begin_trial(step, dt);
      check(batch.succeeded() && batch.first_ordinal == first &&
            batch.next_ordinal == limit && batch.parcel_count == limit-first, "batch");
      for (std::size_t i = 0; i < batch.parcel_count; ++i) {
        History::Parcel p{};
        check(source.candidate_at(i, p.parcel), "candidate");
        trial.push_back(p);
      }
    }
    ParcelMigrationReport report;
    check(bool(migration.prepare_checked({trial.data(), trial.size()}, dispatch,
                                         {step, epoch, 1}, report)), "checked dispatch");
    check(report.global_parcels == limit, "global count");
    const auto local = migration.candidates();
    check(local.size > 0, "empty receiver");
    check(bool(history.stage_next(local, step, {})) && bool(history.preflight_commit()), "stage");
    const int vote = reject && grid.rank == 0;
    int rejected{};
    MPI_Allreduce(&vote, &rejected, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (rejected) {
      history.discard();
      check(!source.trial_active() && source.committed_state() == before &&
            history.accepted_parcels().size == old.size, "reject");
    } else {
      history.commit();
    }
    migration.discard();
    if (!grid.rank) std::printf("step=%u rejected=%d total=%u rank0=%zu\n",
                                step, rejected, limit, local.size);
  }

  void verify() const {
    // Independent reference by global ordinal. The set union has already
    // been audited by migration for duplicate full IDs and exact count.
    std::map<ParcelId, std::size_t> expected;
    for (unsigned i = 0; i < 76; ++i) {
      const ParcelRandomAddress address{spec.seed, i < 50 ? 0U : 1U, spec.injector_id,
                                        i, ParcelRandomPurpose::injection_direction};
      expected[make_stable_parcel_id(address)] =
          std::size_t(parcel_uniform_01(address, 0) * double(points.size()));
    }
    const auto received = history.accepted_parcels();
    double kg = 0.;
    for (std::size_t i = 0; i < received.size; ++i) {
      const auto& p = received.data[i].parcel;
      const auto found = expected.find(p.id);
      check(found != expected.end(), "unexpected ID");
      const auto& s = points[found->second];
      check(p.position_m == s.position_m && p.velocity_m_per_s == s.velocity_m_per_s,
            "site or velocity");
      kg += p.multiplicity * p.droplet_mass_kg;
    }
    double total{};
    MPI_Allreduce(&kg, &total, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    check(std::abs(total - 76.e-9) < 1.e-21, "inventory");
    if (source.configured()) {
      const auto state = source.committed_state();
      check(state.next_ordinal == 76 &&
            std::abs(total + state.residual_mass_kg - .0025*30.5e-6) < 1.e-21, "supply");
      std::printf("owner=%d issued=%.12g residual=%.12g\n", anchor, total, state.residual_mass_kg);
    }
  }
};

bool same(RestartCellRecordsView a, RestartCellRecordsView b) {
  return a.identity == b.identity && a.values.size == b.values.size &&
         a.variable_cell_bytes.size == b.variable_cell_bytes.size &&
         std::equal(a.values.data, a.values.data+a.values.size, b.values.data) &&
         std::equal(a.variable_cell_bytes.data, a.variable_cell_bytes.data+a.variable_cell_bytes.size,
                    b.variable_cell_bytes.data);
}
}  // namespace

int main(int argc, char** argv) {
  MPI_Init(&argc, &argv);
  int rank{}, ranks{};
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &ranks);
  check(ranks == 1 || ranks == 2, "use one or two ranks");
  {
    Run live(rank, ranks), resumed(rank, ranks);
    live.attempt(0, 1, 20.25e-6, 0, 50, false);
    check(bool(resumed.history.stage_records(1, live.history.snapshot())) &&
          bool(resumed.history.preflight_commit()), "recover");
    resumed.history.commit();
    resumed.attempt(1, 2, 10.25e-6, 50, 76, true);
    check(same(live.history.snapshot(), resumed.history.snapshot()), "rejected checkpoint");
    live.attempt(1, 2, 10.25e-6, 50, 76, false);
    resumed.attempt(1, 3, 10.25e-6, 50, 76, false);
    check(same(live.history.snapshot(), resumed.history.snapshot()), "retry or recovery");
    resumed.verify();
    if (!rank)
      std::puts("37 sites checked at startup, IDs and positions verified, retry and restart records identical");
  }
  MPI_Finalize();
  return 0;
}
