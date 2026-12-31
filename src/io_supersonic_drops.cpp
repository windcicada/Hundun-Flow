// SPDX-License-Identifier: Apache-2.0
#include "supersonic_drops_detail.hpp"
#include "supersonic_blocks_detail.hpp"
#include "app_identity_detail.hpp"
#include "io_physical_detail.hpp"
#include "io_spray_rows_detail.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <limits>
#include <system_error>

namespace hundun::detail {
namespace {
constexpr Status kPhysicalDrops{StatusCode::invalid_case,10405};
using MeterOwners = std::array<int,64>;
using Inventory = std::array<double,4>; // mass and three momentum components

Status stage_parcels(GasRun& a,const PhysicalManifest& source,MeterOwners& owners,
                     Inventory& stock) {
  static_assert(sizeof(double)==8 && std::numeric_limits<double>::is_iec559);
  const auto invalid=[&](const char* why) {
    std::fprintf(stderr,"PHYSICAL rank=%d drops %s\n",a.rank,why);
    return kPhysicalDrops;
  };
  if(!a.drops || !a.input.drops || a.drops->step ||
     source.parts.size()!=std::size_t(a.size) || source.meters.size()>owners.size() ||
     source.meters.size()!=a.input.drops->injectors.size())
    return invalid("layout or injector count mismatch");
  auto& d=*a.drops;
  const auto& part=source.parts[a.rank];
  const auto& cells=d.blocks.sites.cells();
  if(!cells.mapped() || cells.local_size()!=a.states.size() ||
     part.wet!=a.states.size() || part.parcels>a.input.drops->maximum_local_parcels)
    return invalid("wet count or parcel capacity mismatch");

  // Headerless little-endian records: wet slot, two ID lanes, eleven doubles.
  constexpr std::size_t width=14*8;
  std::error_code ec;
  if(part.parcels>std::numeric_limits<std::uintmax_t>::max()/width ||
     std::filesystem::file_size(part.drops,ec)!=part.parcels*width || ec)
    return invalid("unexpected shard length");
  RuntimeSha256Digest hash{};
  if(!runtime_sha256_file(part.drops,hash,true) || part.drops_sha256!=hash.data())
    return invalid("shard digest mismatch");
  std::ifstream in(part.drops,std::ios::binary);
  if(!in) return invalid("cannot open shard");
  const auto read=[&](spray::SprayParcelState& p) {
    std::array<unsigned char,width> bytes;
    if(!in.read(reinterpret_cast<char*>(bytes.data()),width)) return false;
    const auto* cursor=bytes.data();
    const auto integer=[&] {
      std::uint64_t bits{};
      for(unsigned b=0;b<8;++b) bits|=std::uint64_t(*cursor++)<<(8*b);
      return bits;
    };
    const auto real=[&] {
      const auto bits=integer();
      double value;
      std::memcpy(&value,&bits,sizeof(value));
      return value;
    };
    const auto row=integer();
    p.id={integer(),integer()};
    // Import IDs use a reserved namespace, independent of the new injector
    // and child ID streams. Global uniqueness is audited before publication.
    if(row>=part.wet || p.id.high || !p.id.low || p.id.low>=(UINT64_C(1)<<48))
      return false;
    p.owner_global_cell=cells.first()+row;
    for(auto& x:p.position_m) x=real();
    for(auto& v:p.velocity_m_per_s) v=real();
    p.temperature_k=real();
    p.multiplicity=real();
    p.age_s=real();
    p.droplet_mass_kg=real();
    p.droplet_diameter_m=real();
    const double mass=p.multiplicity*p.droplet_mass_kg;
    stock[0]+=mass;
    for(int i=0;i<3;++i) stock[1+i]+=mass*p.velocity_m_per_s[i];
    return true;
  };
  const auto meter=[&](const auto& spec,auto& state) {
    for(std::size_t i=0;i<source.meters.size();++i) {
      const auto& m=source.meters[i];
      if(m.id!=spec.injector_id) continue;
      if(!spec.by_number && (m.ordinal || m.residual_kg!=0.)) {
        std::fprintf(stderr,"PHYSICAL rank=%d fixed-mass injectors require a fresh meter\n",a.rank);
        return false;
      }
      state.next_ordinal=state.initial_ordinal=m.ordinal;
      state.residual_mass_kg=state.initial_residual_kg=m.residual_kg;
      return ++owners[i]==1;
    }
    return false;
  };
  if(!d.parcels.history.stage_initial(std::size_t(part.parcels),read,meter) ||
     in.peek()!=std::char_traits<char>::eof() || in.bad())
    return invalid("invalid record or injector state");
  return {};
}

Status write_breakup(const std::filesystem::path& root, int rank,
                     ApplicationRunReport& report, const TabWork& work) {
  std::ostringstream row;
  row.exceptions(std::ios::badbit | std::ios::failbit);
  row.imbue(std::locale::classic());
  row << std::setprecision(17)
      << "step,time_s,rank,events,begin_surface_j,begin_deformation_j,"
         "end_surface_j,end_deformation_j,injection_surface_j,injection_deformation_j,"
         "outlet_surface_j,outlet_deformation_j,flight_j,converted_j,surface_gain_j,"
         "kinetic_gain_j,residual_j\n";
  const auto& c = work.conversion;
  row << report.accepted_steps << ',' << report.final_time << ',' << rank << ',' << c.event_count;
  for (const auto& e : {work.initial, work.final, work.injection, work.outlet})
    row << ',' << e.surface_j << ',' << e.deformation_j;
  row << ',' << work.flight_j << ',' << c.deformation_consumed_j << ',' << c.surface_increase_j
      << ',' << c.bulk_kinetic_increase_j << ',' << c.residual_j << '\n';
  const auto suffix = std::to_string(report.accepted_steps) + "_" + std::to_string(rank) + ".csv";
  if (!output_write_file(root/("breakup"+suffix), row.str(), false, &report.io_failure))
    return {StatusCode::io_failure, kOutputFile};
  return {};
}
} // namespace
Status write_gas_drops(GasRun &a, const std::filesystem::path &root,
                       ApplicationRunReport &report) {
  return output_collective_stage(a.comm, [&]() -> Status {
    if (a.drops->step != report.accepted_steps)
      return {StatusCode::invalid_plan, 10404};
    const auto& work = a.drops->parcels.tab_work();
    SprayTables rows(a.rank, report.accepted_steps, report.final_time, work.active);
    auto status = a.drops->parcels.observe(rows);
    if (status) status = rows.write(root, report.io_failure);
    if (status && work.active) status = write_breakup(root, a.rank, report, work);
    return status;
  }, &report.io_failure);
}

RestartCellRecordsView gas_drops_snapshot(const GasRun &a) {
  return a.drops->parcels.history.snapshot();
}

std::size_t gas_drops_capacity(const GasRun &a) {
  return a.drops->parcels.history.maximum_payload_bytes();
}

namespace {
Status finish_drops(GasRun& a,std::uint64_t step,Status status) {
  if(!a.drops) return kPhysicalDrops;
  auto &d = *a.drops;
  if (status) status = d.parcels.validate_restored_positions();
  if (status) status = output_collective_stage(a.comm, [&]() {
    return d.parcels.preflight_commit();
  });
  if (!status) {
    d.discard();
    return status;
  }
  d.parcels.commit();
  d.step = step;
  return {};
}
} // namespace

Status restore_gas_drops(GasRun &a, std::uint64_t step, RestartCellRecordsView records) {
  return finish_drops(a,step,a.drops->parcels.stage_records(step,records));
}

Status load_block_parcels(GasRun& a,const PhysicalManifest& source) {
  MeterOwners owners{};
  Inventory stock{};
  auto status=output_collective_stage(a.comm,[&] {
    return stage_parcels(a,source,owners,stock);
  });
  if(status) {
    const int counts=MPI_Allreduce(MPI_IN_PLACE,owners.data(),int(owners.size()),MPI_INT,
                                   MPI_SUM,a.comm);
    const int totals=MPI_Allreduce(MPI_IN_PLACE,stock.data(),int(stock.size()),MPI_DOUBLE,
                                   MPI_SUM,a.comm);
    status=output_collective_stage(a.comm,[&]() -> Status {
      if(counts!=MPI_SUCCESS || totals!=MPI_SUCCESS) return {StatusCode::mpi_failure,10405};
      for(std::size_t i=0;i<source.meters.size();++i)
        if(owners[i]!=1) return kPhysicalDrops;
      for(double x:stock) if(!std::isfinite(x)) return kPhysicalDrops;
      return {};
    });
  }
  status=finish_drops(a,0,status);
  if(status && !a.rank) {
    std::uint64_t count{};
    for(const auto& part:source.parts) count+=part.parcels;
    std::fprintf(stdout,"GAS physical drops=%llu mass_kg=%.17g momentum_kg_m_s=%.17g,%.17g,%.17g\n",
                 static_cast<unsigned long long>(count),stock[0],stock[1],stock[2],stock[3]);
    for(const auto& m:source.meters)
      std::fprintf(stdout,"GAS physical injector=%llu initial_ordinal=%llu "
                   "initial_residual_kg=%.17g injected_kg=0\n",
                   static_cast<unsigned long long>(m.id),
                   static_cast<unsigned long long>(m.ordinal),m.residual_kg);
  }
  return status;
}
} // namespace hundun::detail
