// SPDX-License-Identifier: Apache-2.0
#include "supersonic_drops_detail.hpp"
#include "io_spray_rows_detail.hpp"

namespace hundun::detail {
namespace {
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

Status restore_gas_drops(GasRun &a, std::uint64_t step, RestartCellRecordsView records) {
  auto &d = *a.drops;
  auto status = d.parcels.stage_records(step, records);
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
} // namespace hundun::detail
