// SPDX-License-Identifier: Apache-2.0
#include "spray_meter_detail.hpp"
#include "spray_history_detail.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace hundun::spray::detail::meter;

void require(bool ok, const char* message) {
  if (!ok) throw std::runtime_error(message);
}

bool near(double a, double b) {
  return a == b || std::abs(a-b) <= 8.e-15*std::max(std::abs(a), std::abs(b));
}

void check_meter() {
  const NumberTable table({{0.,0.}, {10.e-6,.125}, {20.e-6,.5},
                           {30.e-6,.875}, {40.e-6,1.}});
  require(table.diameter_m(0.) == 10.e-6 && table.diameter_m(.0625) == 10.e-6 &&
          table.diameter_m(.5) == 20.e-6 && near(table.diameter_m(.9375),35.e-6) &&
          table.diameter_m(1.) == 40.e-6, "number CDF ends and inverse");
  const double mass = 800.*std::acos(-1.)/6.*1.e-15;
  const double weight = 3.*mass;
  Spec spec{3,3.,800.};
  Workspace work(4,3);
  const Draw draws[] = {{.29,.125}, {.8,.5}, {.29,.875}};
  auto draw = [&](std::size_t i) {
    require(i < 3, "unexpected draw");
    return draws[i];
  };
  auto r = plan(table,spec,0.,10.*weight,draw,work);
  const auto& p = work.samples;
  require(r.status == Status::ok && r.count == 3 &&
          p[0].site == 0 && p[1].site == 2 && p[2].site == 0 &&
          p[0].diameter_m == 10.e-6 && p[2].diameter_m == 30.e-6 &&
          near(p[0].droplet_mass_kg,mass) && near(p[1].droplet_mass_kg,8.*mass) &&
          near(r.injected_mass_kg,36.*weight) && near(r.excess_mass_kg,26.*weight),
          "equal sites, independent diameters and fixed multiplicity");

  spec.sites = SiteLaw::nearest;
  spec.repeats = RepeatLaw::last_at_site;
  r = plan(table,spec,2.*weight,12.*weight,draw,work);
  require(r.status == Status::ok && r.count == 3 &&
          p[0].site == 1 && p[1].site == 2 && p[2].site == 1 &&
          p[0].diameter_m == 30.e-6 && p[1].diameter_m == 20.e-6 &&
          p[0].droplet_mass_kg == p[2].droplet_mass_kg &&
          near(p[0].droplet_mass_kg,27.*mass) &&
          near(r.injected_mass_kg,62.*weight) && near(r.excess_mass_kg,52.*weight),
          "A/B/A must emit three parcels at the final diameters");

  const auto unused = [](std::size_t) -> Draw {
    throw std::runtime_error("covered demand consumed a draw");
  };
  r = plan(table,spec,r.excess_mass_kg,4.*weight,unused,work);
  require(r.status == Status::ok && !r.count && r.injected_mass_kg == 0. &&
          near(r.excess_mass_kg,48.*weight), "carry to the next step");
  r = plan(table,spec,r.excess_mass_kg,r.excess_mass_kg,unused,work);
  require(r.status == Status::ok && !r.count && r.excess_mass_kg == 0.,
          "exactly covered demand");

  // A smaller replacement can lower the sum from 28 weights to 3.
  const Draw smaller[] = {{0.,.875}, {1./2.,.125}, {0.,.125}, {.9,.875}};
  auto replace = [&](std::size_t i) { return smaller[i]; };
  r = plan(table,spec,0.,29.*weight,replace,work);
  require(r.status == Status::ok && r.count == 4 &&
          near(r.injected_mass_kg,30.*weight) && near(r.excess_mass_kg,weight) &&
          p[0].diameter_m == 10.e-6 && p[3].diameter_m == 30.e-6,
          "a smaller repeated draw must remove old mass");
}
void check_transaction() {
  using namespace hundun::spray::detail;
  using hundun::detail::ProductSprayHistory;
  InjectorSpec spec;
  spec.injector_id = 41;
  spec.seed = 8;
  spec.mass_flow_rate_kg_per_s = 2.e-5;
  spec.temperature_k = 300.;
  spec.liquid_material_fingerprint = 5;
  spec.by_number = true;
  auto configure = [&](DeterministicInjector& nozzle, ProductSprayHistory& history) {
    require(nozzle.configure(spec) && nozzle.reserve(128) &&
            nozzle.configure_number({1,2.,800.}, {{10.e-6,0.},{20.e-6,1.}}),
            "configure number CDF");
    hundun::MeshPatch box{};
    box.cells={1,1,1};
    auto* view = &nozzle;
    require(bool(history.configure(13,box,box.cells,128,5,{&view,1},{},1u<<20)),
            "history");
  };
  DeterministicInjector src,dst;
  ProductSprayHistory a,b;
  configure(src,a);
  configure(dst,b);
  auto parcels = [&](double duration) {
    const auto report = src.begin_trial(0,duration);
    require(report.succeeded() && report.parcel_count > 1, "sample");
    std::vector<ParcelMigrationValue> result(report.parcel_count);
    double mass = 0.;
    for (std::size_t i=0; i<result.size(); ++i) {
      auto& p = result[i].parcel;
      require(src.candidate_at(i,p) && p.multiplicity==2., "fixed number");
      const double d = p.droplet_diameter_m;
      require(near(p.droplet_mass_kg,800.*std::acos(-1.)/6.*d*d*d), "individual mass");
      mass += p.multiplicity*p.droplet_mass_kg;
    }
    require(near(mass,report.injected_mass_kg) &&
            near(mass+report.residual_mass_after_kg,report.requested_mass_kg),
            "actual delivery with signed residual");
    require(bool(a.stage_next({result.data(),result.size()},0,{})), "stage");
    return result;
  };
  const auto rejected = parcels(2.e-6);
  a.discard();
  require(src.committed_state()==InjectorCommittedState{}, "rollback");
  const auto accepted = parcels(1.e-6);
  require(accepted.size() < rejected.size() && bool(a.preflight_commit()), "retry");
  for (std::size_t i=0; i<accepted.size(); ++i)
    require(accepted[i].parcel.id == rejected[i].parcel.id &&
            accepted[i].parcel.droplet_diameter_m == rejected[i].parcel.droplet_diameter_m,
            "deterministic prefix on retry");
  a.commit();
  const auto total = src.committed_state();
  require(total.next_ordinal==accepted.size() && total.residual_mass_kg < 0. &&
          near(total.delivered_kg+total.residual_mass_kg,2.e-11), "cumulative mass");
  require(b.stage_records(1,a.snapshot()) && b.preflight_commit(), "restore");
  b.commit();
  require(dst.committed_state()==total && b.accepted_parcels().size==accepted.size(),
          "restored count, excess and actual delivery");
  for (auto* p : {&src,&dst}) {
    auto trial = p->begin_trial(1,-.5*total.residual_mass_kg/spec.mass_flow_rate_kg_per_s);
    require(trial.succeeded() && trial.parcel_count==0 && p->commit_trial(),
            "no release out of prepaid mass");
    auto state = p->committed_state();
    require(state.next_ordinal==total.next_ordinal &&
            state.delivered_kg==total.delivered_kg &&
            near(state.residual_mass_kg,.5*total.residual_mass_kg), "no extra draws");
  }
  require(src.committed_state()==dst.committed_state(), "same next state");
}
}  // namespace

int main() {
  check_meter();
  check_transaction();
  std::cout << "number CDF, distinct and repeated sites, mass carry OK\n";
}
