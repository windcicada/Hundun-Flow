// SPDX-License-Identifier: Apache-2.0
#include "supersonic_drops_detail.hpp"
#include "io_spray_rows_detail.hpp"

namespace hundun::detail {
Status write_gas_drops(GasRun &a, const std::filesystem::path &root,
                       ApplicationRunReport &report) {
  return output_collective_stage(a.comm, [&]() -> Status {
    if (a.drops->step != report.accepted_steps)
      return {StatusCode::invalid_plan, 10404};
    SprayTables rows(a.rank, report.accepted_steps, report.final_time);
    auto status = a.drops->parcels.observe(rows);
    if (status) status = rows.write(root, report.io_failure);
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
