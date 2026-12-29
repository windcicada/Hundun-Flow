// SPDX-License-Identifier: Apache-2.0
// mpiexec -n 3 parcel_cells. The middle rank is dry but remains a participant.
#include "spray_exchange_owner_detail.hpp"
#include "spray_history_detail.hpp"

#include <array>
#include <cstdio>
#include <cstdlib>

namespace {
using namespace hundun;
using namespace hundun::spray::detail;
using hundun::detail::ProductSprayHistory;
void check(bool value, int line) {
  if (!value) {
    std::fprintf(stderr, "parcel ownership failed at %d\n", line);
    MPI_Abort(MPI_COMM_WORLD, 1);
    std::abort();
  }
}
#define REQUIRE(expr) check(bool(expr),__LINE__)

void test(MPI_Comm comm,int rank) {
  const std::size_t count = rank == 0 ? 3 : rank == 2 ? 2 : 0;
  ParcelCells grid;
  REQUIRE(grid.bind_wet(comm, count));
  REQUIRE(grid.local_size() == count && grid.size() == 5);
  REQUIRE(grid.first() == (rank ? 3U : 0U));
  for (unsigned id=0; id<5; ++id) {
    std::size_t slot{};
    const int owner = id<3 ? 0 : 2;
    REQUIRE(grid.owner(id) == owner);
    REQUIRE(grid.local(id,slot) == (rank == owner));
    if (owner == rank) REQUIRE(grid.first()+slot == id);
  }
  REQUIRE(grid.owner(5) == -1);

  const std::uint64_t target = rank == 2 ? 1 : 4;
  const std::uint64_t incoming = rank == 2 ? 4 : 1;
  const std::size_t number = rank == 1 ? 0 : 1;
  ParcelMigrationValue send;
  send.parcel = {{9,target},{.1,.2,.3},{1.,2.,3.},.001,.01,10.,320.,42,target,.005};
  ParcelMigrationPlan plan;
  REQUIRE(plan.configure(comm,grid,4,8));
  ParcelMigrationReport moved;
  // A crossing carries the unfinished time and next step. Neither may
  // appear in an accepted checkpoint, even when the receiving rank owns it.
  send.remaining_s = 1.e-7*target;
  send.next_step_s = 1.e-8*target;
  REQUIRE(plan.prepare({&send,number},moved));
  if (number) {
    const auto transit=plan.candidates();
    REQUIRE(transit.size==1 && transit.data[0].remaining_s==1.e-7*incoming);
    REQUIRE(transit.data[0].next_step_s==1.e-8*incoming);
    ProductSprayHistory pending;
    REQUIRE(pending.configure(5,grid,4,42,{},{},1u<<20));
    REQUIRE(!pending.stage_next(transit,0,{}));
  }
  send.remaining_s = send.next_step_s = 0.;
  REQUIRE(plan.prepare({&send,number},moved));
  const auto got = plan.candidates();
  REQUIRE(got.size == number);
  if (number) REQUIRE(got.data[0].parcel.owner_global_cell == incoming);

  // The contribution follows the physical cell, independent of its sender.
  portable::OwnerExchangeRoutingPlan route;
  REQUIRE(route.configure(comm,grid,4,8,2,1u<<20));
  portable::ExchangeSegment row;
  row.revision = {0,1,1};
  row.parcel_id = send.parcel.id;
  row.global_cell = target;
  row.vapor_species_index = 1;
  row.delta.mass_delta_kg = -1.e-8*target;
  REQUIRE(route.prepare(row.revision,&row,number) == portable::Status::success);
  std::array<portable::ExchangeCell,3> cells{};
  for (std::size_t i=0;i<count;++i) cells[i]={grid.first()+i,.001,.002,{}};
  portable::ExchangeWorkspace work(count,4,2);
  auto report=work.evaluate_routed(row.revision,cells.data(),count,route.candidates(),1.e-16,1.e-10);
  REQUIRE(report.available && report.cell_count == count);
  REQUIRE(report.gas.mass_kg == (number ? 1.e-8*incoming : 0.));
  for (std::size_t i=0;i<count;++i) {
    const auto& r=report.cells[i];
    REQUIRE(r.gas_species_mass_delta_kg[1] == (r.global_cell==incoming?1.e-8*incoming:0.));
  }
  ProductSprayHistory before,after;
  for (auto* history : {&before,&after})
    REQUIRE(history->configure(5,grid,4,42,{},{},1u<<20));
  REQUIRE(before.stage_next(got,0,{}));
  before.discard();
  REQUIRE(before.accepted_parcels().size == 0);
  REQUIRE(before.stage_next(got,0,{}) && before.preflight_commit());
  before.commit();
  REQUIRE(before.snapshot().variable_cell_bytes.size == count);
  REQUIRE(after.stage_records(1,before.snapshot()) && after.preflight_commit());
  after.commit();
  const auto saved = after.accepted_parcels();
  REQUIRE(saved.size == number);
  if (number) {
    REQUIRE(saved.data[0].parcel.id == got.data[0].parcel.id);
    REQUIRE(saved.data[0].parcel.owner_global_cell == incoming);
    REQUIRE(saved.data[0].parcel.age_s == send.parcel.age_s);
  }
  if (!rank) std::puts("PASS remaining time, checkpoint barrier, wet cells 3/0/2, bidirectional migration, vapor, discard and restore");
}
}  // namespace

int main(int argc,char** argv) {
  MPI_Init(&argc,&argv);
  int rank=0,size=0;
  MPI_Comm_rank(MPI_COMM_WORLD,&rank);
  MPI_Comm_size(MPI_COMM_WORLD,&size);
  if (size==3) test(MPI_COMM_WORLD,rank);
  MPI_Finalize();
  return size==3 ? 0 : 2;
}
