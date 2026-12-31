// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include <fcntl.h>
#include <sys/resource.h>
#include <unistd.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <cstdio>
#include <filesystem>
#include <iomanip>
#include <locale>
#include <sstream>
#include <string_view>
#include <utility>
#include <vector>

#include "app_driver_detail.hpp"
#include "chem_control_detail.hpp"
#include "io_combustor_detail.hpp"
#include "io_coast_case_detail.hpp"
#include "app_control_detail.hpp"
#include "pdf_trace_detail.hpp"
#include "app_evidence_detail.hpp"
#include "app_identity_detail.hpp"
#include "app.hpp"
#include "case.hpp"
#include "io_output_detail.hpp"
#include "io_spray_rows_detail.hpp"
#include "io_ports_detail.hpp"
#include "io_exchange_detail.hpp"
#include "app_timing_detail.hpp"

namespace hundun {
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
namespace detail {
namespace {
thread_local ApplicationFailurePhase failure_phase =
    ApplicationFailurePhase::none;
thread_local int failure_rank = -1;
}  // namespace
void arm_application_local_allocation_failure_for_test(
    ApplicationFailurePhase phase, int rank) noexcept {
  failure_phase = phase;
  failure_rank = rank;
}
}  // namespace detail
#endif
namespace {

namespace fs = std::filesystem;

constexpr std::uint32_t kApplicationInput = 10501U;
constexpr std::uint32_t kApplicationPath = 10502U;
constexpr std::uint32_t kApplicationTemplate = 10503U;
constexpr std::uint32_t kApplicationAmbiguousInitialState = 10505U;
constexpr std::uint32_t kApplicationControlMismatch = 10506U;
constexpr std::uint32_t kApplicationDiagnostics = 10508U;

void local_allocation_checkpoint(ApplicationFailurePhase phase, int rank) {
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  if (detail::failure_phase == phase && detail::failure_rank == rank) {
    detail::failure_phase = ApplicationFailurePhase::none;
    throw std::bad_alloc{};
  }
#else
  (void)phase;
  (void)rank;
#endif
}

static_assert(kRuntimePressureEnergyRefinementCapacity ==
              kPressureEnergyRefinementCapacity);

RuntimePressureEnergyRefinementTermination
runtime_pressure_energy_refinement_termination(
    PressureEnergyRefinementTermination termination) noexcept {
  switch (termination) {
    case PressureEnergyRefinementTermination::component_residuals_converged:
      return RuntimePressureEnergyRefinementTermination::
          component_residuals_converged;
    case PressureEnergyRefinementTermination::iteration_capacity_exhausted:
      return RuntimePressureEnergyRefinementTermination::
          iteration_capacity_exhausted;
    case PressureEnergyRefinementTermination::rejected_candidate:
      return RuntimePressureEnergyRefinementTermination::rejected_candidate;
    case PressureEnergyRefinementTermination::none:
      return RuntimePressureEnergyRefinementTermination::none;
  }
  return RuntimePressureEnergyRefinementTermination::none;
}

Status collect_evidence_resources(
    MPI_Comm communicator, const DriverResourceReport& local,
    DriverResourceReport& global) noexcept {
  // Job-wide traffic is a sum.  Logical solver work and elapsed reduction
  // time are reported at the slowest rank so every rank emits one identical
  // committed-step record without hiding load imbalance.
  std::array<std::uint64_t, 18U> maxima{{
      local.structured_messages,
      local.structured_bytes,
      local.ibm_messages,
      local.ibm_bytes,
      local.reduction_collectives,
      local.reduction_nanoseconds,
      local.linear_iterations,
      local.exact_numeric_refills,
      local.hierarchy_rebuilds,
      local.preconditioner_applications,
      local.structured_exchanges,
      local.ibm_exchanges,
      local.reduction_logical_bytes,
      local.mg_blocking_collectives,
      local.mg_collective_logical_bytes,
      local.predictor_blocking_collectives,
      local.structured_control_collectives,
      local.ibm_control_collectives,
  }};
  if (MPI_Allreduce(MPI_IN_PLACE, maxima.data(),
                    static_cast<int>(maxima.size()), MPI_UINT64_T, MPI_MAX,
                    communicator) != MPI_SUCCESS)
    return {StatusCode::mpi_failure, kApplicationInput};
  int ranks = 0;
  if (MPI_Comm_size(communicator, &ranks) != MPI_SUCCESS || ranks <= 0)
    return {StatusCode::mpi_failure, kApplicationInput};
  for (std::size_t index = 0U; index < 4U; ++index)
    if (maxima[index] >
        UINT64_MAX / static_cast<std::uint64_t>(ranks))
      return {StatusCode::invalid_plan, kApplicationInput};
  std::array<std::uint64_t, 4U> sums{{
      local.structured_messages,
      local.structured_bytes,
      local.ibm_messages,
      local.ibm_bytes,
  }};
  if (MPI_Allreduce(MPI_IN_PLACE, sums.data(), static_cast<int>(sums.size()),
                    MPI_UINT64_T, MPI_SUM, communicator) != MPI_SUCCESS)
    return {StatusCode::mpi_failure, kApplicationInput};
  global = local;
  global.structured_messages = sums[0U];
  global.structured_bytes = sums[1U];
  global.ibm_messages = sums[2U];
  global.ibm_bytes = sums[3U];
  global.reduction_collectives = maxima[4U];
  global.reduction_nanoseconds = maxima[5U];
  global.linear_iterations = maxima[6U];
  global.exact_numeric_refills = maxima[7U];
  global.hierarchy_rebuilds = maxima[8U];
  global.preconditioner_applications = maxima[9U];
  global.structured_exchanges = maxima[10U];
  global.ibm_exchanges = maxima[11U];
  global.reduction_logical_bytes = maxima[12U];
  global.mg_blocking_collectives = maxima[13U];
  global.mg_collective_logical_bytes = maxima[14U];
  global.predictor_blocking_collectives = maxima[15U];
  global.structured_control_collectives = maxima[16U];
  global.ibm_control_collectives = maxima[17U];
  return {};
}

// One shared communicator per application run, including early writer exits.
// It must not be static: successive runs may use different communicator groups.
struct SharedResourceCommunicator {
  MPI_Comm value{MPI_COMM_NULL};
  SharedResourceCommunicator() = default;
  SharedResourceCommunicator(const SharedResourceCommunicator&) = delete;
  SharedResourceCommunicator& operator=(const SharedResourceCommunicator&) =
      delete;
  ~SharedResourceCommunicator() {
    if (value != MPI_COMM_NULL) MPI_Comm_free(&value);
  }
  Status close() noexcept {
    if (value != MPI_COMM_NULL && MPI_Comm_free(&value) != MPI_SUCCESS)
      return {StatusCode::mpi_failure, kApplicationInput};
    return {};
  }
};

Status collect_peak_rss(MPI_Comm communicator, MPI_Comm shared,
                        std::uint64_t& maximum_rank,
                        std::uint64_t& maximum_node) noexcept {
  rusage usage{};
  Status status;
  if (::getrusage(RUSAGE_SELF, &usage) != 0 || usage.ru_maxrss < 0)
    status = {StatusCode::io_failure, kApplicationInput};
  const auto kib = static_cast<std::uint64_t>(usage.ru_maxrss);
  if (status && kib > UINT64_MAX / 1024U)
    status = {StatusCode::invalid_plan, kApplicationInput};
  status = detail::output_collective_status(communicator, status);
  if (!status) return status;
  const std::uint64_t local = kib * 1024U;
  if (MPI_Allreduce(&local, &maximum_rank, 1, MPI_UINT64_T, MPI_MAX,
                    communicator) != MPI_SUCCESS)
    return {StatusCode::mpi_failure, kApplicationInput};

  std::uint64_t node = 0U;
  const int node_sum = MPI_Allreduce(&local, &node, 1, MPI_UINT64_T, MPI_SUM,
                                     shared);
  if (node_sum != MPI_SUCCESS)
    return {StatusCode::mpi_failure, kApplicationInput};
  if (MPI_Allreduce(&node, &maximum_node, 1, MPI_UINT64_T, MPI_MAX,
                    communicator) != MPI_SUCCESS)
    return {StatusCode::mpi_failure, kApplicationInput};
  return {};
}

Status collect_stage_timings(
    MPI_Comm communicator, const DriverStepReport& step,
    std::array<StageTimingRecord, kDriverTimedStageCapacity>& stages) noexcept {
  constexpr std::array<StageId, kDriverTimedStageCapacity> kStages{
      10U, 12U, 15U, 20U, 30U, 40U, 45U, 50U, 60U, 70U};
  std::array<std::uint64_t, kDriverTimedStageCapacity> local{};
  for (std::size_t index = 0U; index < step.stage_timing_count; ++index) {
    const DriverStageTiming timing = step.stage_timings[index];
    const auto found = std::find(kStages.begin(), kStages.end(), timing.stage);
    if (timing.stage == 0U || found == kStages.end())
      return {StatusCode::invalid_plan, kApplicationInput};
    const std::size_t target =
        static_cast<std::size_t>(found - kStages.begin());
    if (local[target] != 0U)
      return {StatusCode::invalid_plan, kApplicationInput};
    local[target] = timing.nanoseconds;
  }
  auto minimum = local;
  auto maximum = local;
  auto sum = local;
  if (MPI_Allreduce(MPI_IN_PLACE, minimum.data(),
                    static_cast<int>(minimum.size()), MPI_UINT64_T, MPI_MIN,
                    communicator) != MPI_SUCCESS ||
      MPI_Allreduce(MPI_IN_PLACE, maximum.data(),
                    static_cast<int>(maximum.size()), MPI_UINT64_T, MPI_MAX,
                    communicator) != MPI_SUCCESS)
    return {StatusCode::mpi_failure, kApplicationInput};
  int ranks = 0;
  if (MPI_Comm_size(communicator, &ranks) != MPI_SUCCESS || ranks <= 0)
    return {StatusCode::mpi_failure, kApplicationInput};
  for (std::uint64_t value : maximum)
    if (value > UINT64_MAX / static_cast<std::uint64_t>(ranks))
      return {StatusCode::invalid_plan, kApplicationInput};
  if (MPI_Allreduce(MPI_IN_PLACE, sum.data(), static_cast<int>(sum.size()),
                    MPI_UINT64_T, MPI_SUM, communicator) != MPI_SUCCESS)
    return {StatusCode::mpi_failure, kApplicationInput};
  for (std::size_t index = 0U; index < stages.size(); ++index) {
    stages[index] = {kStages[index], minimum[index],
                     sum[index] / static_cast<std::uint64_t>(ranks),
                     maximum[index]};
  }
  return {};
}

constexpr std::string_view kCaseJson = R"json({
  "schema_version": 1,
  "units": "SI",
  "mesh": {
    "kind": "uniform",
    "domain": {"lower": [0, 0, 0], "upper": [1, 1, 1]},
    "exact_cells": [8, 8, 8],
    "base_spacing": null,
    "minimum_spacing": [0.125, 0.125, 0.125],
    "max_growth_ratio": 1.0,
    "focus_regions": [],
    "limits": {"max_global_cells": 512,
               "max_memory_bytes_per_rank": 268435456},
    "data_files": [],
    "immersed_boundary": null
  },
  "flow": {"model": "single_phase_low_mach_compressible",
           "pressure_reference": "boundary_absolute", "reacting": false},
  "solver": {
    "coupling": "outer_corrected",
    "pressure_correctors": 2,
    "pressure_linear": {
      "absolute_tolerance": 1e-13,
      "relative_tolerance": 1e-13,
      "maximum_iterations": 400,
      "true_residual_interval": 4,
      "krylov_restart": 12
    },
    "terminal_tolerances": {
      "eos": 1e-10,
      "continuity": 1e-10,
      "closed_mass": 1e-10,
      "gauge": 1e-10
    }
  },
  "turbulence": {"model": "vreman_wall_function"},
  "thermophysics": {"data_file": "thermophysics.d"},
  "transported_scalars": [],
  "boundaries": {
    "x_min": {"flow_kind":"velocity_inlet","thermal_kind":"none","velocity":[1,0,0],"direction":[1,0,0],"backflow_velocity":[0,0,0],"mass_flow_rate":0,"pressure":101325,"temperature":300,"total_pressure":101325,"total_temperature":300,"backflow_temperature":300,"heat_flux":0,"relaxation":1,"mach_limit":0.95,"allow_backflow":false,"scalars":[]},
    "x_max": {"flow_kind":"pressure_outlet","thermal_kind":"none","velocity":[0,0,0],"direction":[1,0,0],"backflow_velocity":[0,0,0],"mass_flow_rate":0,"pressure":101325,"temperature":300,"total_pressure":101325,"total_temperature":300,"backflow_temperature":300,"heat_flux":0,"relaxation":1,"mach_limit":0.95,"allow_backflow":false,"scalars":[]},
    "y_min": {"flow_kind":"periodic","thermal_kind":"none","velocity":[0,0,0],"direction":[0,1,0],"backflow_velocity":[0,0,0],"mass_flow_rate":0,"pressure":101325,"temperature":300,"total_pressure":101325,"total_temperature":300,"backflow_temperature":300,"heat_flux":0,"relaxation":1,"mach_limit":0.95,"allow_backflow":false,"scalars":[]},
    "y_max": {"flow_kind":"periodic","thermal_kind":"none","velocity":[0,0,0],"direction":[0,1,0],"backflow_velocity":[0,0,0],"mass_flow_rate":0,"pressure":101325,"temperature":300,"total_pressure":101325,"total_temperature":300,"backflow_temperature":300,"heat_flux":0,"relaxation":1,"mach_limit":0.95,"allow_backflow":false,"scalars":[]},
    "z_min": {"flow_kind":"periodic","thermal_kind":"none","velocity":[0,0,0],"direction":[0,0,1],"backflow_velocity":[0,0,0],"mass_flow_rate":0,"pressure":101325,"temperature":300,"total_pressure":101325,"total_temperature":300,"backflow_temperature":300,"heat_flux":0,"relaxation":1,"mach_limit":0.95,"allow_backflow":false,"scalars":[]},
    "z_max": {"flow_kind":"periodic","thermal_kind":"none","velocity":[0,0,0],"direction":[0,0,1],"backflow_velocity":[0,0,0],"mass_flow_rate":0,"pressure":101325,"temperature":300,"total_pressure":101325,"total_temperature":300,"backflow_temperature":300,"heat_flux":0,"relaxation":1,"mach_limit":0.95,"allow_backflow":false,"scalars":[]}
  },
  "schemes": {"momentum":"central2","enthalpy":"limited_central2","species":"tvd2","passive_scalar":"tvd2","diffusion":"central2","limiter":1.0},
  "time": {"control":"adaptive_flow","scheme":"cn_be","initial_dt":0.001,"minimum_dt":1e-8,"maximum_dt":0.1,"convective_cfl":0.3,"convective_cfl_margin":0.05,"viscous_cfl":0.5,"thermal_cfl":0.5,"species_cfl":0.5,"acoustic_cfl":0.8,"maximum_growth":1.2,"retry_factor":0.5,"maximum_retries":6,"minimum_bdf_ratio":0.25,"maximum_bdf_ratio":4.0}
})json";

constexpr std::string_view kThermophysics = R"data(HUNDUN_THERMOPHYSICS_V1
temperature_bounds 200 2000
temperature_inversion 1e-12 64
closed_mass_newton 1e-12 32 0.2
species_count 1
species air
molecular_weight 28.96546
temperature_switch 1000
nasa7_low 3.5 0 0 0 0 0 0
nasa7_high 3.5 0 0 0 0 0 0
transport_constant 1.8e-5 0.026
end_species
end
)data";

bool write_exclusive(const fs::path& path, std::string_view bytes) noexcept {
  const int descriptor =
      ::open(path.c_str(), O_WRONLY | O_CREAT | O_EXCL | O_CLOEXEC, 0644);
  if (descriptor < 0) return false;
  std::size_t cursor = 0U;
  bool okay = true;
  while (cursor < bytes.size()) {
    const ssize_t count =
        ::write(descriptor, bytes.data() + cursor, bytes.size() - cursor);
    if (count <= 0) {
      okay = false;
      break;
    }
    cursor += static_cast<std::size_t>(count);
  }
  if (okay && ::fsync(descriptor) != 0) okay = false;
  if (::close(descriptor) != 0) okay = false;
  return okay;
}

bool sync_directory(const fs::path& path) noexcept {
  const int descriptor = ::open(path.c_str(), O_RDONLY | O_DIRECTORY | O_CLOEXEC);
  if (descriptor < 0) return false;
  const bool okay = ::fsync(descriptor) == 0;
  return ::close(descriptor) == 0 && okay;
}

bool within(const fs::path& candidate, const fs::path& parent) noexcept {
  // Both operands have already been made absolute and canonical.  Comparing
  // native strings at a separator boundary avoids allocating path components
  // (some libc++ path iterators terminate on component-allocation failure).
  const auto& value = candidate.native();
  const auto& base = parent.native();
  std::size_t length = base.size();
  while (length > 1U && base[length - 1U] == fs::path::preferred_separator)
    --length;
  return length != 0U && value.size() >= length &&
         value.compare(0U, length, base, 0U, length) == 0 &&
         (value.size() == length ||
          base[length - 1U] == fs::path::preferred_separator ||
          value[length] == fs::path::preferred_separator);
}

bool absolute_normalized(const fs::path& path, fs::path& out) {
  std::error_code error;
  out = fs::weakly_canonical(path, error);
  if (!error) return true;
  error.clear();
  out = fs::absolute(path, error).lexically_normal();
  return !error;
}

}  // namespace

std::vector<double> initial_scalar_values(const ValidatedModel& model) {
  std::vector<double> values(model.transported_scalars.size(), 0.0);
  for (std::size_t i = 0; i < values.size(); ++i) {
    std::optional<double> inlet_value;
    bool uniform = true;
    for (const auto& face : model.boundaries) {
      if (face.flow_kind != BoundaryKind::velocity_inlet &&
          face.flow_kind != BoundaryKind::mass_flow_inlet &&
          face.flow_kind != BoundaryKind::static_state_inlet &&
          face.flow_kind != BoundaryKind::total_state_inlet) continue;
      for (const auto& scalar : face.scalars) {
        if (scalar.stable_name != model.transported_scalars[i].stable_name ||
            scalar.kind != ScalarBoundaryKind::dirichlet) continue;
        if (inlet_value && *inlet_value != scalar.value) uniform = false;
        inlet_value = scalar.value;
      }
    }
    if (uniform && inlet_value) values[i] = *inlet_value;
  }
  return values;
}

Status ApplicationService::validate(MPI_Comm communicator,
                                    const std::filesystem::path& case_root,
                                    CaseValidationReport& out) noexcept try {
  if (communicator == MPI_COMM_NULL || case_root.empty())
    return {StatusCode::invalid_case, kApplicationInput};
  ValidatedModel model;
  Status status = CaseCompiler::load_and_compile(communicator, case_root, model);
  if (!status) return status;
  CompiledCasePlan product;
  status = ProductCompiler::compile(communicator, model, case_root, product);
  if (!status) return status;
  const CaseValidationReport candidate{model.fingerprint, product.fingerprint(),
                                       product.summary()};
  out = candidate;
  return {};
} catch (...) {
  return {StatusCode::allocation_failure, kApplicationInput};
}

Status ApplicationService::initialize_case_directory(
    const std::filesystem::path& output_directory) noexcept try {
  if (output_directory.empty())
    return {StatusCode::invalid_case, kApplicationTemplate};
  std::error_code error;
  if (fs::exists(output_directory, error) || error)
    return {StatusCode::invalid_case, kApplicationTemplate};
  if (!fs::create_directories(output_directory, error) || error)
    return {StatusCode::io_failure, kApplicationTemplate};
  if (!write_exclusive(output_directory / "case.json", kCaseJson) ||
      !write_exclusive(output_directory / "run.json",
          "{\"mode\":\"new\",\"steps\":10,\"output\":\"../out\","
          "\"monitor_interval\":1,\"output_interval\":10,\"restart_interval\":10}\n") ||
      !write_exclusive(output_directory / "thermophysics.d",
                       kThermophysics) ||
      !sync_directory(output_directory)) {
    return {StatusCode::io_failure, kApplicationTemplate};
  }
  return {};
} catch (...) {
  return {StatusCode::io_failure, kApplicationTemplate};
}

Status ApplicationService::validate_run_directories(
    const std::filesystem::path& case_root,
    const std::filesystem::path& run_directory,
    const std::filesystem::path& source_root) noexcept try {
  fs::path canonical_case;
  fs::path canonical_run;
  fs::path canonical_source;
  if (case_root.empty() || run_directory.empty() || source_root.empty() ||
      !absolute_normalized(case_root, canonical_case) ||
      !absolute_normalized(run_directory, canonical_run) ||
      !absolute_normalized(source_root, canonical_source) ||
      canonical_case == canonical_run || within(canonical_run, canonical_case) ||
      within(canonical_run, canonical_source)) {
    return {StatusCode::invalid_case, kApplicationPath};
  }
  return {};
} catch (const std::bad_alloc&) {
  return {StatusCode::allocation_failure, kApplicationPath};
} catch (...) {
  return {StatusCode::invalid_case, kApplicationPath};
}

static void trace_restart(const RestartImage& image) noexcept {
  std::fprintf(stdout,
      "STAGE restart rank=0 accepted=%llu time_s=%.17g dt_prev_s=%.17g format=%u "
      "history_missing=%d fields=%zu,%zu rates=%zu,%zu p_ref_Pa=%.17g,%.17g "
      "flux_values=%zu,%zu,%zu previous_flux_values=%zu,%zu,%zu\n",
      static_cast<unsigned long long>(image.step), image.time, image.dt,
      image.source_format_version, int(image.backward_euler_recovery),
      image.fields.size(), image.previous_fields.size(), image.accepted_rate_fields.size(),
      image.previous_rate_fields.size(), image.pressure_reference, image.previous_pressure_reference,
      image.final_mass_flux[0].size(), image.final_mass_flux[1].size(), image.final_mass_flux[2].size(),
      image.previous_mass_flux[0].size(), image.previous_mass_flux[1].size(),
      image.previous_mass_flux[2].size());
}

static void trace_step(const DriverStepReport& step, Status status) noexcept {
  const auto& flow = step.piso.cold;
  std::fprintf(stdout,
      "STAGE decision rank=0 accepted=%d step=%llu time_s=%.17g attempts=%u "
      "effective_order=%u stop=%u driver_error=%u run_error=%u\n",
      int(step.accepted), static_cast<unsigned long long>(step.accepted_step),
      step.accepted_time, step.attempts, unsigned(step.effective_bdf.order),
      step.completion.stop_reason.detail, step.completion.outcome.detail, status.detail);
  if (flow.active)
    std::fprintf(stdout,
        "STAGE coupling rank=0 scope=last_attempt outer=%u momentum=%u pressure=%u "
        "enthalpy=%u pressure_norm=%s pressure_metric=%.17g pressure_limit=%.17g\n",
        flow.outer_iterations, flow.momentum_solve_calls, flow.pressure_solve_calls,
        flow.enthalpy_solve_calls, flow.pressure_stop_maximum ? "linf" : "l2",
        flow.pressure_original_l2, flow.pressure_original_l2_limit);
  for (std::size_t i = 0; i < step.stage_timing_count; ++i) {
    const auto& sample = step.stage_timings[i];
    std::fprintf(stdout, "STAGE timing rank=0 scope=advance stage=%u local_ns=%llu\n",
        unsigned(sample.stage), static_cast<unsigned long long>(sample.nanoseconds));
  }
}

static Status run_application(MPI_Comm communicator,
                              const detail::RunPlan& run,
                              const ApplicationRunOptions& options,
                              ApplicationRunReport& report,
                              detail::LocalPhaseTimer<9U>& timing) noexcept
    try {
  if (communicator == MPI_COMM_NULL)
    return {StatusCode::invalid_case, kApplicationInput};
  int rank = 0;
  if (MPI_Comm_rank(communicator, &rank) != MPI_SUCCESS)
    return {StatusCode::mpi_failure, kApplicationInput};
  Status status = detail::output_collective_status(
      communicator,
      options.case_root.empty() || options.run_directory.empty() ||
              options.source_root.empty() || options.steps == 0U ||
              !std::isfinite(options.end_time) || options.end_time < 0 ||
              options.visit_format > VisitFormat::xml ||
              (!options.restart_source_case.empty() &&
               (options.restart_directory.empty() ||
                (options.restart_history_policy != RestartHistoryPolicy::rebuild_method_history &&
                 options.restart_history_policy != RestartHistoryPolicy::refine_chemistry) ||
                options.restart_storage_compatibility != RestartStorageCompatibility::strict)) ||
              (options.initial_state.has_value() &&
               (!options.restart_directory.empty() || options.initial_state->start_time != 0.0)) ||
              (options.restart_storage_compatibility !=
                   RestartStorageCompatibility::strict &&
               (options.restart_storage_compatibility !=
                    RestartStorageCompatibility::mg_bundle_ghost_v1 ||
                options.restart_directory.empty())) ||
              (options.restart_history_policy != RestartHistoryPolicy::require_compatible &&
               ((options.restart_history_policy != RestartHistoryPolicy::rebuild_method_history &&
                 options.restart_history_policy != RestartHistoryPolicy::refine_chemistry) ||
                options.restart_directory.empty())) ||
              (options.restart_history_policy == RestartHistoryPolicy::refine_chemistry &&
               options.restart_source_case.empty())
          ? Status{StatusCode::invalid_case, kApplicationInput}
          : Status{});
  if (!status) return status;
  // These controls determine collective order, not local storage identity.
  // Check once before filesystem/product work; do not add hot halo checks.
  std::uint64_t end_time_bits{};
  std::memcpy(&end_time_bits,&options.end_time,sizeof(end_time_bits));
  const std::array<std::uint64_t, 27U> control{{
      options.steps, options.output_interval, options.restart_interval,
      options.restart_directory.empty() ? 0U : 1U,
      static_cast<std::uint64_t>(options.restart_storage_compatibility),
      static_cast<std::uint64_t>(options.restart_history_policy),
      options.initial_state.has_value() ? 1U : 0U,
      options.diagnostics_interval, options.restart_source_case.empty() ? 0U : 1U,
      options.observe_mg_cost ? 1U : 0U, options.monitor_interval, end_time_bits, static_cast<std::uint64_t>(options.visit_format),
      static_cast<std::uint64_t>(run.mode), run.trace_stages ? 1U : 0U,
      options.spray_prefix ? 1U : 0U, options.spray_volume_control ? 1U : 0U, options.acoustic ? 1U : 0U,
      options.radiation_outlet ? 1U : 0U, options.mean_outlet ? 1U : 0U, options.reuse_amg ? 1U : 0U, options.use_cuda ? 1U : 0U,
      options.resident_cuda ? 1U : 0U, options.isentropic_outlet ? 1U : 0U,
      options.conservative_pdf ? 1U : 0U, options.initial_field.empty() ? 0U : 1U,
      static_cast<std::uint64_t>(run.chemistry_distribution)}};
  auto minimum = control, maximum = control;
  const int min_status = MPI_Allreduce(MPI_IN_PLACE, minimum.data(),
      static_cast<int>(minimum.size()), MPI_UINT64_T, MPI_MIN, communicator);
  const int max_status = MPI_Allreduce(MPI_IN_PLACE, maximum.data(),
      static_cast<int>(maximum.size()), MPI_UINT64_T, MPI_MAX, communicator);
  if (min_status != MPI_SUCCESS || max_status != MPI_SUCCESS)
    return {StatusCode::mpi_failure, kApplicationControlMismatch};
  if (minimum != maximum)
    return {StatusCode::invalid_case, kApplicationControlMismatch};
  if (run.chemistry_distribution != detail::ChemistryDistribution::configured &&
      (run.mode != detail::SolverMode::supersonic ||
       (run.chemistry_distribution != detail::ChemistryDistribution::native &&
        run.chemistry_distribution != detail::ChemistryDistribution::striped))) {
    if (!rank) std::fprintf(stderr,"--chemistry-distribution requires reacting fixed blocks\n");
    return {StatusCode::invalid_case,kApplicationInput};
  }
  if (options.resident_cuda && (options.use_cuda || !options.acoustic || options.reuse_amg ||
      options.mean_outlet==options.radiation_outlet || run.mode!=detail::SolverMode::coast)) {
    if (!rank) std::fprintf(stderr,"--device cuda-resident requires --solver-mode coast --acoustic, "
                                   "one of --mean-outlet or --radiation-outlet, and no --reuse-amg\n");
    return {StatusCode::invalid_case,kApplicationInput};
  }
#ifndef HUNDUN_CUDA
  if (options.resident_cuda) {
    if (!rank) std::fprintf(stderr,"cuda-resident requires HUNDUN_ENABLE_CUDA=ON\n");
    return {StatusCode::invalid_plan,kApplicationInput};
  }
#endif
  if (options.use_cuda && (!options.acoustic || run.mode!=detail::SolverMode::coast)) {
    if (!rank) std::fprintf(stderr,"--device cuda requires --solver-mode coast and --acoustic\n");
    return {StatusCode::invalid_case,kApplicationInput};
  }
  if (options.isentropic_outlet && (run.mode!=detail::SolverMode::coast || !options.acoustic ||
      options.mean_outlet || options.radiation_outlet || options.use_cuda || options.resident_cuda)) {
    if (!rank) std::fprintf(stderr,"--isentropic-outlet requires coast --acoustic on CPU as the only outlet option\n");
    return {StatusCode::invalid_case,kApplicationInput};
  }
  if (options.radiation_outlet && (!options.acoustic || options.mean_outlet || options.use_cuda)) {
    if (!rank) std::fprintf(stderr,"--radiation-outlet requires --acoustic with cpu or cuda-resident and no --mean-outlet\n");
    return {StatusCode::invalid_case,kApplicationInput};
  }
  if (options.conservative_pdf && (!options.acoustic || !options.radiation_outlet ||
      options.use_cuda || options.resident_cuda)) {
    if (!rank) std::fprintf(stderr,"--conservative-pdf requires --acoustic --radiation-outlet on CPU\n");
    return {StatusCode::invalid_case,kApplicationInput};
  }
  if ((options.mean_outlet || options.reuse_amg) && !options.acoustic)
    return {StatusCode::invalid_case,kApplicationInput};
  if (options.acoustic && (run.mode!=detail::SolverMode::coast ||
      options.spray_volume_control || options.spray_prefix))
    return {StatusCode::invalid_case,kApplicationInput};
  if ((options.spray_prefix || options.spray_volume_control) && (run.mode != detail::SolverMode::coast || options.steps != 1U)) {
    if (!rank) std::fprintf(stderr,"spray options require one coupled COAST archive step\n");
    return {StatusCode::invalid_case, kApplicationInput};
  }
  if (status)
    status = detail::output_collective_status(
        communicator,
        ApplicationService::validate_run_directories(
            options.case_root, options.run_directory, options.source_root));
  if (status && !options.restart_source_case.empty())
    status = detail::output_collective_status(communicator,
        ApplicationService::validate_run_directories(options.restart_source_case,
            options.run_directory, options.source_root));
  if (!status) return status;
  // Fresh gas input is checked once by the root during start/resume.
  // A raw filename without its prepared species and grid is insufficient.
  if (!options.initial_field.empty()) {
    constexpr std::string_view key=R"("initial.gas":")";
    const auto pos=run.case_inputs.find(key);
    if (run.mode==detail::SolverMode::coast || options.initial_field.size()!=64 ||
        (!rank && (pos==std::string_view::npos ||
                   run.case_inputs.substr(pos+key.size(),64)!=options.initial_field))) {
      if (!rank) std::fprintf(stderr,"INITIAL_FIELD requires managed start or resume and verified inputs\n");
      status={StatusCode::invalid_case,kApplicationInput};
    }
    status=detail::output_collective_status(communicator,status);
    if (!status) return status;
  }
  // Root alone expanded the physical input record. Publish it once, before
  // a solver can emit any rows or frames. All ranks check the publication.
  if (!rank && !run.case_inputs.empty())
    status=detail::publish_case_inputs(options.run_directory,run.case_inputs);
  status=detail::output_collective_status(communicator,status);
  if (!status) return status;
  if (run.mode == detail::SolverMode::coast)
    return detail::run_coast(communicator, options, report, run.trace_stages, timing);
  if (run.mode == detail::SolverMode::supersonic)
    return detail::run_supersonic(communicator, options, report, run.trace_stages, timing,
                                  run.chemistry_distribution);
  report.failure_phase = ApplicationFailurePhase::case_compile;
  ValidatedModel model;
  if (status)
    status = CaseCompiler::load_and_compile(communicator, options.case_root,
                                            model);
  if (!status) return status;
  report.case_model = model.fingerprint;
  report.failure_phase = ApplicationFailurePhase::product_compile;
  CompiledCasePlan plan;
  ValidatedModel source_model;
  if (status && !options.restart_source_case.empty()) {
    status = CaseCompiler::load_and_compile(communicator, options.restart_source_case, source_model);
    if (status) status = options.restart_history_policy == RestartHistoryPolicy::refine_chemistry
        ? ProductCompiler::compile_chemistry_restart(communicator,
            source_model, options.restart_source_case, model, options.case_root, plan)
        : ProductCompiler::compile_transport_restart(communicator,
            source_model, options.restart_source_case, model, options.case_root, plan);
  } else if (status)
    status = ProductCompiler::compile(communicator, model, options.case_root, plan);
  if (!status) return status;
  const bool report_species = model.gas_material || (plan.summary().interval_chemistry &&
      model.reaction.representation == ReactionSpec::Representation::direct_cantera);
  const PlanFingerprint product_fingerprint = plan.fingerprint();
  report.product = product_fingerprint;
  const PlanFingerprint cpu_plan_fingerprint = plan.cpu_plan_fingerprint();
  const PlanFingerprint stl_fingerprint = plan.stl_fingerprint();
  const IoServicePlan* sealed_services = plan.io_services();
  status = detail::output_collective_status(
      communicator,
      sealed_services == nullptr || sealed_services->fingerprint() == 0U
          ? Status{StatusCode::invalid_plan, kApplicationInput}
          : Status{});
  if (!status) return status;
  const IoServicePlan& services = *sealed_services;
  ProductDriver driver;
  report.failure_phase = ApplicationFailurePhase::driver_create;
  status = ProductDriver::create(communicator, std::move(plan), driver);
  if (!status) return status;
  std::uint64_t starting_step = 0U;
  RuntimeRunStartAnchor run_start;
  bool restart_backward_euler_recovery = false;
  auto selection=detail::reaction_selection(model.reaction);
  if (status && !options.restart_directory.empty()) {
    report.failure_phase = ApplicationFailurePhase::restart_load;
    RestartExpected expected;
    status = detail::output_collective_status(
        communicator, driver.restart_expected(
                          expected, options.restart_storage_compatibility,
                          options.restart_history_policy));
    RestartImage image;
    if (status)
      status = RestartReader::load(communicator, options.restart_directory,
                                   expected, image);
    if (status) {
      if (run.trace_stages && rank == 0) trace_restart(image);
      selection=image.reaction_selection.value_or(detail::reaction_selection(model.reaction,true));
      starting_step = image.step;
      run_start.kind = RuntimeRunStartKind::restart;
      run_start.previous_step = image.step;
      run_start.previous_time = image.time;
      run_start.restart_manifest_sha256 = image.source_manifest_sha256;
      run_start.source_format_version = image.source_format_version;
      run_start.source_history_signature = image.method_history_signature;
      run_start.target_history_signature = expected.method_history_signature;
      run_start.history_policy = options.restart_history_policy;
      run_start.transport_source_case = source_model.fingerprint;
      restart_backward_euler_recovery = image.backward_euler_recovery ||
          options.restart_history_policy == RestartHistoryPolicy::rebuild_method_history;
      report.failure_phase = ApplicationFailurePhase::initialize;
      status = driver.initialize_restart(image,
                                         options.restart_storage_compatibility,
                                         options.restart_history_policy);
      report.restart_storage_migrated = status && image.storage_layout_migrated;
      report.restart_source_plan = image.plan;
      report.restart_source_schema = image.schema;
    }
  } else if (status) {
    report.failure_phase = ApplicationFailurePhase::initialize;
    std::vector<double> initial_scalars;
    status = detail::output_collective_stage(communicator, [&] {
      local_allocation_checkpoint(report.failure_phase, rank);
      if (!options.initial_state.has_value())
        initial_scalars = initial_scalar_values(model);
      return Status{};
    });
    if (!status) return status;
    DriverInitialState initial;
    initial.transported_scalars =
        {initial_scalars.data(), initial_scalars.size()};
    if (options.initial_state.has_value()) initial = *options.initial_state;
    else {
      bool have_temperature = false, have_pressure = false, have_velocity = false;
      const auto hint = [&](double value, double& selected, bool& have) {
        if (have && value != selected)
          status = {StatusCode::invalid_case, kApplicationAmbiguousInitialState};
        selected = value;
        have = true;
      };
      for (const BoundaryFaceSpec& boundary : model.boundaries) {
        if (std::isfinite(boundary.temperature) && boundary.temperature > 0.0)
          hint(boundary.temperature, initial.temperature, have_temperature);
        if (model.pressure_reference == PressureReferenceKind::boundary_absolute &&
            boundary.flow_kind == BoundaryKind::pressure_outlet &&
            std::isfinite(boundary.pressure) && boundary.pressure > 0.0)
          hint(boundary.pressure, initial.pressure_reference, have_pressure);
        if (boundary.flow_kind == BoundaryKind::velocity_inlet ||
            boundary.flow_kind == BoundaryKind::static_state_inlet ||
            boundary.flow_kind == BoundaryKind::total_state_inlet) {
          if (have_velocity && (initial.velocity.x != boundary.velocity.x ||
              initial.velocity.y != boundary.velocity.y || initial.velocity.z != boundary.velocity.z))
            status = {StatusCode::invalid_case, kApplicationAmbiguousInitialState};
          initial.velocity = boundary.velocity;
          have_velocity = true;
        }
      }
    }
    status = detail::output_collective_status(communicator, status);
    if (!options.initial_field.empty()) initial.gas_field_root=&options.case_root;
    if (status) status = driver.initialize(initial);
  }
  if (!status) return status;
  report.accepted_steps = starting_step;
  report.final_time = run_start.previous_time;
  report.failure_phase = ApplicationFailurePhase::runtime_identity;
  RuntimeCandidateIdentity candidate_identity;
  status = detail::runtime_candidate_identity(communicator,
                                              candidate_identity,
                                              options.target_build_manifest,
                                              model.time.scheme == TimeScheme::cn_be);
  if (!status) return status;
  const PlanFingerprint build_identity =
      detail::runtime_sha256_fingerprint(
          candidate_identity.build_manifest);
  const PlanFingerprint binary_identity =
      detail::runtime_sha256_fingerprint(candidate_identity.executable);
  if (build_identity == 0U || binary_identity == 0U)
    return {StatusCode::invalid_plan, kApplicationInput};
  if (options.steps > UINT64_MAX - starting_step)
    return {StatusCode::invalid_case, kApplicationInput};
  int ranks{};
  if (MPI_Comm_size(communicator, &ranks) != MPI_SUCCESS || ranks <= 0)
    return {StatusCode::mpi_failure, kApplicationInput};
  if (rank==0) {
    if (run.trace_stages) {
      const auto& esf = model.reaction.esf;
      std::fprintf(stdout,
          "STAGE plan rank=0 solver_mode=strict case=%llu product=%llu ranks=%d "
          "scheme=%u history_policy=%u recovery=%d fields=%u seed=%llu\n",
          static_cast<unsigned long long>(model.fingerprint),
          static_cast<unsigned long long>(product_fingerprint), ranks,
          unsigned(model.time.scheme), unsigned(options.restart_history_policy),
          int(restart_backward_euler_recovery), esf ? unsigned(esf->fields) : 0U,
          esf ? static_cast<unsigned long long>(esf->seed) : 0ULL);
    }
    std::fprintf(stdout,"RUN ranks=%d case=%llu product=%llu mode=%s steps=%llu until=%.17g "
        "monitor_interval=%llu output_interval=%llu restart_interval=%llu\n",
        ranks,(unsigned long long)model.fingerprint,(unsigned long long)product_fingerprint,
        options.restart_directory.empty() ? "new" : "restart",(unsigned long long)options.steps,
        options.end_time,(unsigned long long)options.monitor_interval,
        (unsigned long long)options.output_interval,(unsigned long long)options.restart_interval);
    if (model.reaction.representation==ReactionSpec::Representation::direct_cantera) {
      if (selection.unbounded) std::fprintf(stdout,"REACTION temperature=unbounded source=legacy\n");
      else std::fprintf(stdout,"REACTION temperature_min_k=%.17g temperature_max_k=%.17g "
          "upper_inclusive=%d min_source=%s max_source=%s\n",
          selection.range.minimum_k,selection.range.maximum_k,int(selection.range.upper_inclusive),
          selection.legacy?"legacy":selection.min_explicit?"input":"default",
          selection.legacy?"legacy":selection.max_explicit?"input":"default");
    }
    std::fprintf(stdout,"RUN_PATH case=%s output=%s restart=%s\n",options.case_root.c_str(),
        options.run_directory.c_str(),options.restart_directory.c_str());
  }
  status=detail::application_status(communicator,rank,options.run_directory,
      options.end_time>0 && report.final_time>=options.end_time ? "completed" : "ready",
      starting_step,run_start.previous_time);
  if(!status)return status;

  report.case_model = model.fingerprint;
  report.product = product_fingerprint;
  SharedResourceCommunicator shared_resources;
  report.failure_phase = ApplicationFailurePhase::resources;
  status = detail::output_collective_status(
      communicator,
      MPI_Comm_split_type(communicator, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL,
                          &shared_resources.value) == MPI_SUCCESS
          ? Status{}
          : Status{StatusCode::mpi_failure, kApplicationInput});
  DriverStepReport step;
  std::uint64_t local_nanoseconds{},maximum_nanoseconds{};
  std::array<int,2> requests{};
  const auto advance=[&](detail::StepStamp& stamp) -> Status {
    report.failure_phase = ApplicationFailurePhase::time_control;
    timing.phase(1U);
    if (options.observe_mg_cost) {
      status = driver.set_pressure_mg_profiling(true);
      if (!status) return status;
    }
    status = detail::application_status(communicator, rank, options.run_directory,
        "solving", report.accepted_steps, report.final_time);
    if (!status) return status;
    const auto begin = std::chrono::steady_clock::now();
    step={};
    LocalTimeLimits time_limits = options.time_limits;
    time_limits.end_time = options.end_time;
    status = driver.constrain_convective_time_limit(time_limits);
    if (status) {
      report.failure_phase = ApplicationFailurePhase::advance;
      timing.phase(2U);
      detail::ApplicationAttemptObserver observation{&options.run_directory, rank, {}, run.trace_stages};
      const detail::PdfTrace pdf_trace(run.trace_stages && rank == 0);
      status = driver.advance(time_limits, step,
          {&observation,detail::ApplicationAttemptObserver::observe});
      const auto observed=detail::output_collective_status(communicator,observation.status);
      if (status && !observed) {
        status=observed;
        report.failure_phase=ApplicationFailurePhase::monitor;
      }
    }
    timing.phase(3U);
    report.attempts = step.attempts;
    report.step_completion = step.completion;
    report.initial_time_proposal = step.initial_time_proposal;
    // Commit is authoritative even if a later resource collective or writer
    // fails.  Never report an accepted step as a failed numerical attempt.
    stamp={step.accepted_step,step.accepted_time,step.accepted};
    const auto end = std::chrono::steady_clock::now();
    local_nanoseconds = static_cast<std::uint64_t>(
        std::chrono::duration_cast<std::chrono::nanoseconds>(end - begin)
            .count());
    maximum_nanoseconds = 0U;
    if (MPI_Allreduce(&local_nanoseconds, &maximum_nanoseconds, 1,
                      MPI_UINT64_T, MPI_MAX, communicator) != MPI_SUCCESS)
      status = {StatusCode::mpi_failure, kApplicationInput};
    if (run.trace_stages && rank == 0) trace_step(step, status);
    if (!status) {
      report.failed_stage = step.failed_stage;
      report.attempts = step.attempts;
      report.failure = status;
      report.requested_bdf = step.proposal.bdf;
      report.effective_bdf = step.effective_bdf;
      report.thermophysical_predictor_calls =
          step.thermophysical_predictor_calls;
      report.temporal_method_fallback = step.temporal_method_fallback;
      report.piso = step.piso;
      report.momentum_predictor_limiter =
          step.momentum_predictor_limiter;
      report.momentum_predictor_solve = step.momentum_predictor_solve;
      report.numerical_failure = step.numerical_failure;
      report.thermophysical_predictor = step.thermophysical_predictor;
      report.pressure_energy_globalization =
          step.pressure_energy_globalization;
      return status;
    }
    if (options.observe_mg_cost) {
      const auto view = driver.pressure_mg_profile();
      const auto* profile = view.cumulative;
      constexpr std::size_t width = 11U;
      std::array<std::uint64_t, 3U+width*kMgMaximumLevels> local{}, maximum{};
      std::array<int, 2> valid{{profile && profile->enabled ? 1 : 0,
                               profile && profile->complete ? 1 : 0}};
      if (profile) {
        local[0] = profile->apply_nanoseconds;
        local[1] = profile->reduction_nanoseconds;
        local[2] = profile->attempts;
        for (std::size_t i=0; i<profile->level_count; ++i) {
          const auto& level = profile->levels[i];
          const std::uint64_t values[]{level.visits,level.pre_smooth.nanoseconds,
              level.post_smooth.nanoseconds,level.residual.nanoseconds,
              level.restriction.nanoseconds,level.prolongation.nanoseconds,
              level.terminal.nanoseconds,level.direct_mpi.nanoseconds,
              level.halo_wait_nanoseconds,level.halo_control_nanoseconds,
              level.halo_control_calls};
          std::copy(std::begin(values),std::end(values),local.begin()+3U+i*width);
        }
      }
      const int valid_status = MPI_Allreduce(MPI_IN_PLACE,valid.data(),2,MPI_INT,
                                             MPI_MIN,communicator);
      const int profile_status = MPI_Allreduce(local.data(),maximum.data(),
          static_cast<int>(local.size()),MPI_UINT64_T,MPI_MAX,communicator);
      if (valid_status != MPI_SUCCESS || profile_status != MPI_SUCCESS)
        return {StatusCode::mpi_failure,kApplicationInput};
      if (rank == 0) {
        std::fprintf(stdout,"mg_cost step=%llu observed=%d complete=%d apply_s=%.17g "
            "reduction_s=%.17g attempts=%llu scope=max_rank_step communication=nested\n",
            (unsigned long long)step.accepted_step,valid[0],valid[1],maximum[0]*1e-9,
            maximum[1]*1e-9,(unsigned long long)maximum[2]);
        if (valid[0]) for (std::size_t i=0; i<profile->level_count; ++i) {
          const auto* row=maximum.data()+3U+i*width;
          std::fprintf(stdout,"mg_level step=%llu level=%zu visits=%llu pre_s=%.17g "
              "post_s=%.17g residual_s=%.17g restriction_s=%.17g prolongation_s=%.17g "
              "terminal_s=%.17g direct_mpi_s=%.17g halo_wait_s=%.17g "
              "halo_control_s=%.17g halo_control_calls=%llu\n",
              (unsigned long long)step.accepted_step,i,(unsigned long long)row[0],
              row[1]*1e-9,row[2]*1e-9,row[3]*1e-9,row[4]*1e-9,row[5]*1e-9,
              row[6]*1e-9,row[7]*1e-9,row[8]*1e-9,row[9]*1e-9,
              (unsigned long long)row[10]);
        }
      }
    }
    report.requested_bdf = step.proposal.bdf;
    report.effective_bdf = step.effective_bdf;
    report.thermophysical_predictor_calls =
        step.thermophysical_predictor_calls;
    report.temporal_method_fallback = step.temporal_method_fallback;
    report.piso = step.piso;
    report.momentum_predictor_limiter = step.momentum_predictor_limiter;
    report.momentum_predictor_solve = step.momentum_predictor_solve;
    report.thermophysical_predictor = step.thermophysical_predictor;
    report.pressure_energy_globalization =
        step.pressure_energy_globalization;
    report.maximum_advective_convective_cfl_out = std::max(
        report.maximum_advective_convective_cfl_out,
        step.momentum_predictor_limiter.advective_cfl.out_max);
    report.maximum_advective_convective_cfl_abs = std::max(
        report.maximum_advective_convective_cfl_abs,
        step.momentum_predictor_limiter.advective_cfl.absolute_max);
    report.advective_convective_cfl_limit =
        step.momentum_predictor_limiter.advective_cfl.limit;
    report.maximum_committed_convective_cfl_out = std::max(
        report.maximum_committed_convective_cfl_out,
        step.piso.committed_convective_cfl_out_max);
    report.maximum_committed_convective_cfl_abs = std::max(
        report.maximum_committed_convective_cfl_abs,
        step.piso.committed_convective_cfl_abs_max);
    report.committed_convective_cfl_limit =
        step.piso.committed_convective_cfl_limit;
    report.minimum_predictor_theta = std::min(
        report.minimum_predictor_theta,
        step.thermophysical_predictor.theta);
    if (step.thermophysical_predictor.limited)
      ++report.predictor_limiter_activations;
    report.predictor_low_order_transport_passes +=
        step.thermophysical_predictor.low_order_transport_passes;
    report.predictor_low_order_halo_exchanges +=
        step.thermophysical_predictor.low_order_halo_exchanges;

    return {};
  };
  const auto poll=[&](detail::WriteRequest& request) -> Status {
    requests={};
    status=detail::application_requests(communicator,rank,options.run_directory,requests);
    if (status) request={requests[0]!=0,requests[1]!=0,requests[0]!=0};
    return status;
  };
  const auto publish=[&](const detail::WriteSchedule& writes) -> Status {
    const auto step_index=writes.index;
    const bool last=writes.last,stopping=writes.stopping,output=writes.visit;
    const bool restart=writes.restart,monitor=writes.monitor,diagnostics=writes.diagnostics;
    if (output || restart) {
      status = detail::application_status(communicator,rank,options.run_directory,
          "writing",step.accepted_step,step.accepted_time);
      if (!status) return status;
    }
    CommittedOutputSnapshot snapshot;
    fs::path output_path;
    if (output || diagnostics || monitor) {
      report.failure_phase = output ? ApplicationFailurePhase::visit
                                    : ApplicationFailurePhase::monitor;
      timing.phase(output ? 4U : 5U);
      status = detail::output_collective_stage(communicator, [&] {
        local_allocation_checkpoint(report.failure_phase, rank);
        if (output) output_path = options.run_directory / "Visit";
        return driver.committed_output_snapshot(snapshot);
      });
      // Every rank has completed fallible path preparation before entering
      // the collective accepted SGS reconstruction. Monitor-only steps retain
      // the primary snapshot and its original cost.
      if (status && output)
        status = driver.committed_sgs_output_snapshot(snapshot);
    }
    if (status && output)
      status = options.visit_format == VisitFormat::legacy_binary
          ? VisitWriter::write_legacy(communicator,output_path,services,snapshot,&report.io_failure)
          : VisitWriter::write(communicator,output_path,services,snapshot,&report.io_failure);
    const bool windows = model.patch_inlets && model.patch_inlets->windows();
    if (status && ((output && windows) || (diagnostics && (windows || !model.patch_inlets)))) {
      std::vector<PortFlow> local;
      status = detail::output_collective_stage(communicator, [&] {
        return driver.committed_port_flows(local);
      });
      if (status)
        status = detail::write_port_flows(communicator, rank, options.run_directory,
            snapshot.step, snapshot.time, step.proposal.dt, "committed", local,
            [&](std::size_t i) {
              const auto& p = model.patch_inlets->patches[i];
              return detail::PortKey{unsigned(p.face), std::size_t(p.label)};
            }, report.io_failure,step.conservation.local_port_exchange.rates.empty()
                ? nullptr : &step.conservation.local_port_exchange,
            step.conservation.local_port_species);
    }
    if (status && !step.conservation.internal_walls.empty() && (output || diagnostics))
      status = detail::write_wall_heat(communicator, rank, options.run_directory,
          snapshot.step, snapshot.time, step.proposal.dt, "cn_be",
          step.conservation.internal_walls, report.io_failure);
    if (status && report_species && (output || diagnostics)) {
      const auto& balance = step.conservation;
      status = detail::write_species_step(communicator, rank, options.run_directory,
          snapshot.step, snapshot.time, step.proposal.dt, "cn_be",
          model.gas_material ? model.gas_material->sha256 : model.reaction.mechanism_sha256,
          model.gas_material ? model.gas_material->phase : model.reaction.phase, [&](auto& rows) {
            if (!balance.composition_valid || balance.composition_duration != step.proposal.dt) return;
            const double dt = balance.composition_duration;
            for (const auto& v : balance.species_balance)
              rows.push_back({v.name, -dt * (v.transport_outflow + v.pressure_outflow),
                              dt * v.phase_source, dt * v.chemistry_source});
          }, report.io_failure);
    }
    if (status && output && model.spray) {
      status = detail::output_collective_stage(communicator, [&] {
        detail::SprayTables rows(rank, snapshot.step, snapshot.time);
        const auto observed = driver.observe_spray(rows);
        if (!observed) return observed;
        return rows.write(options.run_directory, report.io_failure);
      });
    }
    if (status && monitor) {
      report.failure_phase = ApplicationFailurePhase::screen;
      timing.phase(5U);
      std::string screen_text;
      status = detail::output_collective_stage(communicator, [&] {
        local_allocation_checkpoint(report.failure_phase, rank);
        output_path = options.run_directory / "screen.log";
        std::ostringstream summary;
        summary << std::setprecision(10) << "dt=" << step.proposal.dt
                << " seconds=" << maximum_nanoseconds*1e-9
                << " outer=" << step.piso.cold.outer_iterations
                << " pressure_iterations=" << step.piso.cold.pressure_iterations
                << " passive_iterations=" << step.piso.cold.passive_iterations
                << " enthalpy_scheme=" << (step.piso.cold.midpoint_enthalpy ? "CN" : "BE")
                << " pressure_iccg=" << int(step.piso.cold.pressure_iccg)
                << " attempts=" << step.attempts
                << " continuity=" << step.piso.continuity_residual
                << " energy=" << step.piso.energy_residual
                << " eos=" << step.piso.eos_residual << " advective_cfl_out="
                << step.momentum_predictor_limiter.advective_cfl.out_max
                << " advective_cfl_abs="
                << step.momentum_predictor_limiter.advective_cfl.absolute_max
                << " advective_cfl_limit="
                << step.momentum_predictor_limiter.advective_cfl.limit
                << " cfl_definition=" << cfl_definition_name(model.time.convective_cfl_definition)
                << " committed_cfl_directional=" << step.piso.committed_convective_cfl.directional_max
                << " committed_cfl_out="
                << step.piso.committed_convective_cfl_out_max
                << " committed_cfl_abs="
                << step.piso.committed_convective_cfl_abs_max
                << " committed_cfl_limit="
                << step.piso.committed_convective_cfl_limit
                << " predictor_limited="
                << (step.thermophysical_predictor.limited ? 1 : 0)
                << " predictor_theta=" << step.thermophysical_predictor.theta;
        screen_text = summary.str();
        if (rank == 0) std::fprintf(stdout,"step=%llu time=%.17g %s\n",
            (unsigned long long)step.accepted_step,step.accepted_time,screen_text.c_str());
        if(rank==0)std::fflush(stdout);
        return Status{};
      });
      if (status)
        status =
            ScreenWriter::append(communicator, output_path, services, snapshot,
                                 screen_text, &report.io_failure);
    }
    if (status && monitor) {
      report.failure_phase = ApplicationFailurePhase::monitor;
      timing.phase(5U);
      std::array<std::uint64_t, kCnPhaseNames.size()> maximum_phases{};
      if (MPI_Allreduce(step.cn_phase_nanoseconds.data(), maximum_phases.data(),
                        static_cast<int>(maximum_phases.size()), MPI_UINT64_T,
                        MPI_MAX, communicator) != MPI_SUCCESS) {
        status = {StatusCode::mpi_failure, kApplicationInput};
        return status;
      }
      // Existing communication counters measure named operations only. They
      // overlap module/phase wall times and intentionally have no MPI total.
      constexpr std::array<const char*, 3> communication_names{
          "structured_wait", "structured_control", "linear_reductions"};
      std::array<std::uint64_t, kPhysicsPhaseNames.size() + 3> local_modules{}, maximum_modules{};
      for (std::size_t i = 0; i < kPhysicsPhaseNames.size(); ++i)
        local_modules[i] = step.physics_nanoseconds[i];
      local_modules[kPhysicsPhaseNames.size()] = step.resources.structured_wait_nanoseconds;
      local_modules[kPhysicsPhaseNames.size() + 1] = step.resources.structured_control_nanoseconds;
      local_modules[kPhysicsPhaseNames.size() + 2] = step.resources.reduction_nanoseconds;
      if (MPI_Allreduce(local_modules.data(), maximum_modules.data(),
                        static_cast<int>(maximum_modules.size()), MPI_UINT64_T,
                        MPI_MAX, communicator) != MPI_SUCCESS) {
        status = {StatusCode::mpi_failure, kApplicationInput};
        return status;
      }
      // Same timed interval for both clocks. Sampling and monitor I/O occur
      // after the step, outside the measured interval.
      const double rank_times[]{rank == 0 ? local_nanoseconds * 1e-9 : 0.,
                                local_nanoseconds * 1e-9};
      double elapsed[2]{};
      if (MPI_Allreduce(rank_times, elapsed, 2, MPI_DOUBLE, MPI_SUM,
                        communicator) != MPI_SUCCESS) {
        status = {StatusCode::mpi_failure, kApplicationInput};
        return status;
      }
      std::string monitor_text;
      status = detail::output_collective_stage(communicator, [&] {
        local_allocation_checkpoint(report.failure_phase, rank);
        output_path = options.run_directory / "monitor.jsonl";
        std::ostringstream payload;
        const auto& cold = step.piso.cold;
        const bool measured = cold.pressure_residual_cells != 0;
        const auto algorithm = cold.pressure_algorithm_used;
        payload << std::setprecision(17)
            << "{\"dt\":" << step.proposal.dt
            << ",\"advance_clock\":\"cfl_through_attempts_v1\""
            << ",\"advance_ranks\":" << ranks
            << ",\"advance_rank0_s\":" << elapsed[0]
            << ",\"advance_mean_s\":" << elapsed[1] / ranks
            << ",\"field_bits\":" << 8 * sizeof(double)
            << ",\"pressure_algorithm_used\":\""
            << (!measured ? "unavailable" : algorithm == LinearAlgorithm::pcg ? "iccg"
                : algorithm == LinearAlgorithm::fgmres ? "fgmres" : "bicgstab") << '"'
            << ",\"pressure_stop_norm\":\""
            << (!measured ? "unavailable" : cold.pressure_stop_maximum ? "linf" : "l2") << '"'
            << ",\"pressure_stop_value\":" << cold.pressure_original_l2
            << ",\"pressure_stop_limit\":" << cold.pressure_original_l2_limit
            << ",\"pressure_recursive_residual\":" << cold.final_pressure.recursive_residual
            << ",\"pressure_residual_cells\":" << cold.pressure_residual_cells
            << ",\"pressure_residual_linf\":" << cold.pressure_residual_linf
            << ",\"pressure_residual_l2\":" << cold.pressure_residual_l2
            << ",\"seconds\":" << maximum_nanoseconds*1e-9
            << ",\"timing_scope\":\"max_rank_advance\",\"cfl_definition\":\""
            << cfl_definition_name(model.time.convective_cfl_definition) << '"'
            << ",\"advective_convective_cfl_directional\":"
            << step.momentum_predictor_limiter.advective_cfl.directional_max
            << ",\"committed_convective_cfl_directional\":"
            << step.piso.committed_convective_cfl.directional_max
            << ",\"enthalpy_scheme\":\"" << (step.piso.cold.midpoint_enthalpy ? "CN" : "BE") << '"'
            << ",\"pressure_iccg\":" << (step.piso.cold.pressure_iccg ? "true" : "false")
            << ",\"pressure_original_l2\":" << step.piso.cold.pressure_original_l2
            << ",\"pressure_original_l2_limit\":" << step.piso.cold.pressure_original_l2_limit
            << ",\"outer_iterations\":" << step.piso.cold.outer_iterations
            << ",\"momentum_iterations\":" << step.piso.cold.momentum_iterations
            << ",\"pressure_iterations\":" << step.piso.cold.pressure_iterations
            << ",\"enthalpy_iterations\":" << step.piso.cold.enthalpy_iterations
            << ",\"species_iterations\":" << step.piso.cold.species_iterations
            << ",\"passive_scalar_count\":" << step.piso.cold.passive_scalar_count
            << ",\"passive_scheme\":\"" << (step.piso.cold.midpoint_passive ? "CN" : "BE") << '"'
            << ",\"passive_solve_calls\":" << step.piso.cold.passive_solve_calls
            << ",\"passive_iterations\":" << step.piso.cold.passive_iterations
            << ",\"passive_residual\":" << step.piso.cold.passive_residual
            << ",\"passive_balance_defect\":" << step.piso.cold.passive_balance_defect
            << ",\"attempts\":" << step.attempts
            << ",\"candidate_baseline_evaluations\":"
            << step.pressure_energy_globalization.work.baseline_evaluations
            << ",\"candidate_extrapolation_evaluations\":"
            << step.pressure_energy_globalization.work.extrapolation_evaluations
            << ",\"candidate_ladder_evaluations\":"
            << step.pressure_energy_globalization.work.ladder_evaluations
            << ",\"candidate_incomplete_evaluations\":"
            << step.pressure_energy_globalization.work.incomplete_evaluations
            << ",\"continuity\":" << step.piso.continuity_residual
            << ",\"energy\":" << step.piso.energy_residual
            << ",\"eos\":" << step.piso.eos_residual
            << ",\"advective_convective_cfl_out\":"
            << step.momentum_predictor_limiter.advective_cfl.out_max
            << ",\"advective_convective_cfl_abs\":"
            << step.momentum_predictor_limiter.advective_cfl.absolute_max
            << ",\"advective_convective_cfl_limit\":"
            << step.momentum_predictor_limiter.advective_cfl.limit
            << ",\"committed_convective_cfl_out\":"
            << step.piso.committed_convective_cfl_out_max
            << ",\"committed_convective_cfl_abs\":"
            << step.piso.committed_convective_cfl_abs_max
            << ",\"committed_convective_cfl_limit\":"
            << step.piso.committed_convective_cfl_limit
            << ",\"predictor_limited\":"
            << (step.thermophysical_predictor.limited ? "true" : "false")
            << ",\"predictor_theta\":" << step.thermophysical_predictor.theta
            << '}';
        // Phase maxima can belong to different ranks; advance remains the
        // authoritative wall time. Every candidate and retry is included.
        auto text = payload.str();
        text.pop_back();
        std::ostringstream phases;
        phases.imbue(std::locale::classic());
        phases << std::setprecision(17) << ",\"cn_phases\":{\"scope\":\"max_rank_all_attempts_inclusive_mpi\",\"seconds\":{";
        for (std::size_t i = 0; i < maximum_phases.size(); ++i) {
          if (i) phases << ',';
          phases << '\"' << kCnPhaseNames[i] << "\":" << maximum_phases[i] * 1e-9;
        }
        phases << "}},\"physics_modules\":{\"scope\":\"max_rank_all_attempts_inclusive_modules\","
                  "\"containment\":\"inside_advance_overlaps_cn_phases\",\"seconds\":{";
        for (std::size_t i = 0; i < kPhysicsPhaseNames.size(); ++i) {
          if (i) phases << ',';
          phases << '\"' << kPhysicsPhaseNames[i] << "\":" << maximum_modules[i] * 1e-9;
        }
        phases << "}},\"communication_observations\":{\"scope\":\"max_rank_all_attempts_named_operations\","
                  "\"containment\":\"inside_advance_overlaps_modules_and_cn_phases\",\"seconds\":{";
        for (std::size_t i = 0; i < communication_names.size(); ++i) {
          if (i) phases << ',';
          phases << '\"' << communication_names[i] << "\":"
                 << maximum_modules[kPhysicsPhaseNames.size() + i] * 1e-9;
        }
        phases << "}}}";
        monitor_text = text + phases.str();
        return Status{};
      });
      if (status)
        status =
            MonitorWriter::append(communicator, output_path, services, snapshot,
                                  monitor_text, &report.io_failure);
    }
    if (status && diagnostics) {
      report.failure_phase = ApplicationFailurePhase::monitor;
      timing.phase(5U);
      std::string diagnostic_text;
      status = detail::output_collective_stage(communicator, [&] {
        local_allocation_checkpoint(report.failure_phase, rank);
        const auto& balance = step.conservation;
        const auto& terminal = step.terminal_equations;
        if (!balance.valid || !terminal.valid ||
            terminal.final_flux == 0U ||
            terminal.final_flux != step.piso.final_flux_revision)
          return Status{StatusCode::invalid_plan, kApplicationDiagnostics};
        const std::array<std::pair<const char*, double>, 25U> values{{
            {"dt", step.proposal.dt},
            {"continuity_equation_sum_kg_s", terminal.continuity_signed},
            {"energy_equation_sum_W", terminal.energy_signed},
            {"mass_budget_identity_kg_s", balance.mass_balance_defect-terminal.continuity_signed},
            {"energy_budget_identity_W", balance.total_energy_balance_defect-terminal.energy_signed},
            {"mass_kg", terminal.mass},
            {"internal_energy_J", terminal.internal_energy},
            {"kinetic_energy_J", terminal.kinetic_energy},
            {"mass_outflow_kg_s", balance.mass_outflow},
            {"enthalpy_outflow_W", balance.enthalpy_outflow},
            {"kinetic_energy_outflow_W", balance.kinetic_energy_outflow},
            {"mechanical_pressure_work_outflow_W", balance.mechanical_pressure_work_outflow},
            {"conductive_heat_input_W", balance.conductive_heat_input},
            {"species_enthalpy_diffusion_input_W", balance.species_enthalpy_diffusion_input},
            {"viscous_work_input_W", balance.viscous_work_input},
            {"statistical_enthalpy_outflow_W", balance.statistical_enthalpy_outflow},
            {"statistical_enthalpy_source_W", balance.statistical_enthalpy_source},
            {"phase_mass_input_kg_s", balance.phase_mass_input},
            {"phase_energy_input_W", balance.phase_energy_input},
            {"mass_bdf_rate_kg_s", balance.mass_bdf_rate},
            {"total_energy_bdf_rate_W", balance.total_energy_bdf_rate},
            {"mass_balance_defect_kg_s", balance.mass_balance_defect},
            {"total_energy_balance_defect_W", balance.total_energy_balance_defect},
            {"cumulative_mass_defect_kg", balance.cumulative_mass_defect},
            {"cumulative_energy_defect_J", balance.cumulative_energy_defect}}};
        std::ostringstream payload;
        payload.imbue(std::locale::classic());
        payload << std::setprecision(17)
                << "{\"schema\":\"HUNDUN_V04_DEVELOPMENT_DIAGNOSTICS_V1\""
                << ",\"statistics_eligible\":false,\"bdf_order\":"
                << static_cast<unsigned>(step.effective_bdf.order)
                << ",\"epoch_start_step\":" << balance.epoch_start_step
                << ",\"final_flux_revision\":" << terminal.final_flux;
        for (const auto& value : values) {
          if (!std::isfinite(value.second))
            return Status{StatusCode::invalid_plan, kApplicationDiagnostics};
          payload << ",\"" << value.first << "\":" << value.second;
        }
        if (!balance.internal_walls.empty())
          payload << ",\"internal_conductive_heat_W\":" << balance.solid_heat_input;
        constexpr const char* sides[]{"x-","x+","y-","y+","z-","z+"};
        payload << ",\"conductive_by_face_W\":{";
        for (unsigned side=0;side<6;++side) {
          const double heat=balance.conductive_by_face[side];
          if (!std::isfinite(heat))
            return Status{StatusCode::invalid_plan, kApplicationDiagnostics};
          payload << (side?",":"") << '"' << sides[side] << "\":" << heat;
        }
        payload << '}';
        if(balance.composition_valid) {
          const bool ensemble=model.reaction.mode==ReactionMode::esf_tpdf;
          payload << ",\"composition_balance\":{\"scope\":\"gas_transport_reaction\",\"density\":\""
                  << (ensemble ? "field0" : "mean") << "\",\"composition\":\""
                  << (ensemble ? "physical_ensemble_mean" : "mean_mass_fractions")
                  << "\",\"revision\":" << balance.composition_revision
                  << ",\"duration_s\":" << balance.composition_duration
                  << ",\"after_parcel_exchange\":" << (balance.composition_after_parcel_exchange ? "true" : "false")
                  << ",\"species_units\":\"kg,kg/s\",\"element_units\":\"kmol(atoms),kmol(atoms)/s\""
                  << ",\"roundoff_rule\":\"fp64-local-storage-v1\"";
          double consumed=0.;
          bool has_fuel=false;
          for (const auto& row:balance.species_balance) if (row.fuel_component) {
            consumed-=row.chemistry_source;
            has_fuel=true;
          }
          if (!std::isfinite(consumed)) return Status{StatusCode::invalid_plan,kApplicationDiagnostics};
          if (has_fuel) payload << ",\"net_fuel_consumption_kg_s\":" << consumed;
          for(unsigned group=0;group<2;++group) {
            payload << (group ? ",\"elements\":[" : ",\"species\":[");
            bool first=true;
            for(const auto& row:(group ? balance.element_balance : balance.species_balance)) {
              if(!first)payload << ',';first=false;
              payload << "{\"name\":\"" << detail::output_json_escape(row.name) << '"';
              const std::array<std::pair<const char*,double>,15> entries{{
                  {"accepted_inventory",row.accepted_inventory},{"current_inventory",row.current_inventory},
                  {"temporal_rate",row.temporal_rate},{"transport_outflow",row.transport_outflow},
                  {"pressure_outflow",row.pressure_outflow},{"noise_source",row.noise_source},
                  {"mixing_source",row.mixing_source},{"chemistry_source",row.chemistry_source},
                  {"defect",row.defect},{"relative_defect",row.relative_defect},
                  {"storage_roundoff_bound",row.storage_roundoff_bound},
                  {"advective_conversion",row.advective_conversion},{"density_update",row.density_update},
                  {"transport_equation_residual",row.transport_equation_residual},
                  {"unexplained_defect",row.unexplained_defect}}};
              for(const auto& entry:entries) {
                if(!std::isfinite(entry.second))return Status{StatusCode::invalid_plan,kApplicationDiagnostics};
                payload << ",\"" << entry.first << "\":" << entry.second;
              }
              if (model.spray) {
                if (!std::isfinite(row.phase_source))
                  return Status{StatusCode::invalid_plan,kApplicationDiagnostics};
                payload << ",\"phase_source\":" << row.phase_source;
              }
              if (row.fuel_component)
                payload << ",\"net_consumption_kg_s\":" << -row.chemistry_source;
              payload << ",\"roundoff_applied\":" << (row.roundoff_applied ? "true" : "false") << '}';
            }
            payload << ']';
          }
          payload << '}';
        }
        payload << '}';
        diagnostic_text = payload.str();
        output_path = options.run_directory / "diagnostics.jsonl";
        return Status{};
      });
      if (status)
        status = MonitorWriter::append(communicator, output_path, services,
            snapshot, diagnostic_text, &report.io_failure);
    }
    RestartSnapshot restart_snapshot;
    if (status && restart) {
      report.failure_phase = ApplicationFailurePhase::restart;
      timing.phase(6U);
      status = detail::output_collective_stage(communicator, [&] {
        local_allocation_checkpoint(report.failure_phase, rank);
        output_path = options.run_directory / "Restart";
        return driver.committed_restart_snapshot(restart_snapshot);
      });
    }
    if (status && restart) {
      status = RestartWriter::write(communicator, output_path, restart_snapshot,
                                    {1U, &report.restart_output,
                                     detail::output_service(services, RuntimeServiceKind::restart)
                                         ->maximum_staging_bytes_per_rank});
      report.io_failure = report.restart_output.failure;
    }
    if (status) {
      report.failure_phase = ApplicationFailurePhase::resources;
      timing.phase(7U);
      status = detail::output_collective_stage(communicator, [&] {
        local_allocation_checkpoint(report.failure_phase, rank);
        return Status{};
      });
      if (!status) return status;
      DriverResourceReport evidence_resources;
      status = collect_evidence_resources(communicator, step.resources,
                                          evidence_resources);
      if (!status) return status;
      std::uint64_t maximum_rank_rss = 0U;
      std::uint64_t maximum_node_rss = 0U;
      status = collect_peak_rss(communicator, shared_resources.value,
                                maximum_rank_rss, maximum_node_rss);
      if (!status) return status;
      std::array<StageTimingRecord, kDriverTimedStageCapacity>
          evidence_stages{};
      status = collect_stage_timings(communicator, step, evidence_stages);
      if (!status) return status;
      timing.phase(8U);
      RuntimeEvidenceRecord evidence;
      evidence.build = build_identity;
      evidence.binary = binary_identity;
      evidence.candidate_identity = candidate_identity;
      evidence.case_model = model.fingerprint;
      evidence.stl = stl_fingerprint;
      evidence.product = product_fingerprint;
      evidence.cpu_plan = cpu_plan_fingerprint;
      evidence.run_start = run_start;
      evidence.step = step.accepted_step;
      evidence.previous_committed_time = step.proposal.time;
      evidence.time = step.accepted_time;
      evidence.requested_bdf_order = step.proposal.bdf.order;
      evidence.bdf_order = step.effective_bdf.order;
      evidence.cold = step.piso.cold;
      evidence.algorithm = {true, model.time.scheme,
          effective_coupling(model.time.scheme, model.solver.coupling)};
      evidence.coupling = step.piso.cold.active
                              ? RuntimeCouplingKind::cn_be
                          : model.solver.coupling == CouplingKind::simple
                              ? RuntimeCouplingKind::simple
                              : RuntimeCouplingKind::piso;
      evidence.thermophysical_predictor_calls =
          step.thermophysical_predictor_calls;
      evidence.temporal_method_fallback = step.temporal_method_fallback;
      evidence.maximum_rank_step_nanoseconds = maximum_nanoseconds;
      evidence.maximum_rank_rss_bytes = maximum_rank_rss;
      evidence.maximum_node_rss_bytes = maximum_node_rss;
      evidence.structured_messages = evidence_resources.structured_messages;
      evidence.structured_bytes = evidence_resources.structured_bytes;
      evidence.ibm_messages = evidence_resources.ibm_messages;
      evidence.ibm_bytes = evidence_resources.ibm_bytes;
      // ReductionEngine and the native MG direct collectives are blocking in
      // the solver. Keep their time/byte classes separate, but include both call
      // classes in the committed blocking-collective authority.
      if (evidence_resources.mg_blocking_collectives >
          UINT64_MAX - evidence_resources.reduction_collectives) {
        status = {StatusCode::invalid_plan, kApplicationInput};
        return status;
      }
      evidence.blocking_collectives =
          evidence_resources.reduction_collectives +
          evidence_resources.mg_blocking_collectives;
      if (evidence_resources.predictor_blocking_collectives >
          UINT64_MAX - evidence.blocking_collectives) {
        status = {StatusCode::invalid_plan, kApplicationInput};
        return status;
      }
      evidence.blocking_collectives +=
          evidence_resources.predictor_blocking_collectives;
      // Include halo/donor control reductions once. This remains the tracked
      // solver subtotal: direct time/coupler consensus and cold MPI plan setup
      // require separate attribution before calling it a complete MPI census.
      for (std::uint64_t calls :
           {evidence_resources.structured_control_collectives,
            evidence_resources.ibm_control_collectives}) {
        if (calls > UINT64_MAX - evidence.blocking_collectives) {
          status = {StatusCode::invalid_plan, kApplicationInput};
          return status;
        }
        evidence.blocking_collectives += calls;
      }
      if (!status) return status;
      evidence.reduction_nanoseconds =
          evidence_resources.reduction_nanoseconds;
      evidence.linear_iterations = evidence_resources.linear_iterations;
      evidence.exact_numeric_refills =
          evidence_resources.exact_numeric_refills;
      evidence.coarse_numeric_refills =
          evidence_resources.exact_numeric_refills;
      evidence.preconditioner_setups =
          evidence_resources.hierarchy_rebuilds;
      evidence.preconditioner_reuses =
          evidence_resources.exact_numeric_refills >=
                  evidence_resources.hierarchy_rebuilds
              ? evidence_resources.exact_numeric_refills -
                    evidence_resources.hierarchy_rebuilds
              : 0U;
      evidence.pressure = step.piso.pressure;
      evidence.pressure_solve_calls = step.piso.pressure_solve_calls;
      // ProductDriver accepts the complete attempt against the coupled
      // continuity--energy terminal contract.  SIMPLE may use a pressure-only
      // C1 direction internally; C2 and the exact candidate audit still close
      // the same coupled attempt.  Termination alone cannot identify this
      // contract because zero-RHS exits before any optional linear audit.
      evidence.pressure_solve_contract =
          step.piso.cold.active
              ? RuntimePressureSolveContract::cn_be
              : RuntimePressureSolveContract::continuity_energy_coupled;
      evidence.pressure_energy_refinement_solve_calls =
          step.piso.pressure_energy_refinement_solve_calls;
      evidence.pressure_energy_refinement_termination =
          runtime_pressure_energy_refinement_termination(
              step.piso.pressure_energy_refinement_termination);
      for (std::uint8_t index = 0U;
           index < step.piso.pressure_energy_refinement_solve_calls &&
           index < evidence.pressure_energy_refinement.size();
           ++index) {
        const PisoPressureEnergyRefinementSolveReport& source =
            step.piso.pressure_energy_refinement[index];
        RuntimePressureEnergyRefinementSolve& destination =
            evidence.pressure_energy_refinement[index];
        destination.solve = source.solve;
        destination.target_generation = source.target_generation;
        destination.collective_lineage = source.collective_lineage;
        destination.ordinal = source.ordinal;
      }
      evidence.terminal_physical_audit.present =
          step.piso.final_flux_revision != 0U;
      evidence.terminal_physical_audit.final_flux_revision =
          step.piso.final_flux_revision;
      evidence.terminal_physical_audit.eos_residual =
          step.piso.eos_residual;
      evidence.terminal_physical_audit.eos_tolerance =
          model.solver.terminal.eos;
      evidence.terminal_physical_audit.continuity_residual =
          step.piso.continuity_residual;
      evidence.terminal_physical_audit.continuity_tolerance =
          model.solver.terminal.continuity;
      evidence.terminal_physical_audit.energy_residual =
          step.piso.energy_residual;
      // The coupled energy terminal gate deliberately shares the
      // configured normalized continuity tolerance.
      evidence.terminal_physical_audit.energy_tolerance =
          model.solver.terminal.continuity;
      if (step.piso.cold.active && step.piso.cold.stopping) {
        evidence.terminal_physical_audit.energy_residual =
            step.piso.cold.reference_residual[1];
        evidence.terminal_physical_audit.energy_tolerance =
            step.piso.cold.stopping->enthalpy;
      }
      evidence.momentum_predictor_passes =
          step.momentum_predictor_solve.predictor_passes;
      evidence.terminal_physical_audit.closed_mass_residual =
          step.piso.closed_mass_residual;
      evidence.terminal_physical_audit.closed_mass_tolerance =
          model.solver.terminal.closed_mass;
      evidence.terminal_physical_audit.gauge_residual =
          step.piso.gauge_residual;
      evidence.terminal_physical_audit.gauge_tolerance =
          model.solver.terminal.gauge;
      status = detail::runtime_committed_cfl(
          communicator, step.piso.committed_convective_cfl,
          evidence.committed_convective_cfl);
      if (!status) return status;
      evidence.momentum_predictor = step.momentum_predictor_solve.components;
      evidence.momentum_predictor_solve_calls =
          step.momentum_predictor_solve.solve_calls;
      evidence.predictor_enthalpy_endpoint =
          step.thermophysical_predictor.enthalpy_endpoint;
      evidence.predictor_enthalpy_endpoint_alpha =
          step.thermophysical_predictor.enthalpy_endpoint_alpha;
      evidence.predictor_bdf_endpoint_alpha =
          step.thermophysical_predictor.bdf_endpoint_alpha;
      evidence.predictor_source_endpoint_alpha =
          step.thermophysical_predictor.source_endpoint_alpha;
      evidence.predictor_enthalpy_solve_calls =
          step.thermophysical_predictor.enthalpy_solve_calls;
      evidence.momentum_predictor_theta =
          step.momentum_predictor_limiter.theta;
      evidence.momentum_predictor_activations =
          step.momentum_predictor_limiter.activations;
      evidence.momentum_correction_metrics_applicable =
          step.momentum_predictor_limiter.correction_metrics_applicable;
      evidence.momentum_minimum_face_alpha =
          step.momentum_predictor_limiter.minimum_face_alpha;
      evidence.momentum_active_correction_faces =
          step.momentum_predictor_limiter.active_correction_faces;
      evidence.momentum_limited_face_fraction =
          step.momentum_predictor_limiter.limited_face_fraction;
      evidence.momentum_predictor_limited =
          step.momentum_predictor_limiter.limited;
      if (!step.piso.cold.active)
        status = detail::runtime_advective_cfl(
            communicator, step.momentum_predictor_limiter.advective_cfl,
            evidence.momentum_advective_cfl);
      if (!status) return status;
      evidence.predictor_theta = step.thermophysical_predictor.theta;
      evidence.predictor_mass_flux_scale =
          step.thermophysical_predictor.mass_flux_scale;
      evidence.predictor_low_margin =
          step.thermophysical_predictor.low_margin;
      evidence.predictor_high_margin =
          step.thermophysical_predictor.high_margin;
      evidence.predictor_low_order_transport_passes =
          step.thermophysical_predictor.low_order_transport_passes;
      evidence.predictor_low_order_substeps =
          step.thermophysical_predictor.low_order_substeps;
      evidence.predictor_low_order_halo_exchanges =
          step.thermophysical_predictor.low_order_halo_exchanges;
      evidence.predictor_blocking_collectives =
          step.thermophysical_predictor.blocking_collectives;
      evidence.predictor_limiting_cell_x =
          step.thermophysical_predictor.limiting_cell.x;
      evidence.predictor_limiting_cell_y =
          step.thermophysical_predictor.limiting_cell.y;
      evidence.predictor_limiting_cell_z =
          step.thermophysical_predictor.limiting_cell.z;
      evidence.predictor_limiting_rank =
          step.thermophysical_predictor.limiting_rank;
      evidence.predictor_constraint = static_cast<std::uint8_t>(
          step.thermophysical_predictor.constraint);
      evidence.predictor_low_state = static_cast<std::uint8_t>(
          step.thermophysical_predictor.low_state);
      evidence.predictor_limited = step.thermophysical_predictor.limited;
      evidence.stages = {evidence_stages.data(), evidence_stages.size()};
      evidence.startup = step.accepted_step == 1U;
      evidence.retry = step.attempts != 1U;
      evidence.restart_recovery = restart_backward_euler_recovery &&
                                  step_index == 0U;
      // Task 20 owns candidate identity and eligibility.  Ordinary product
      // runs are deliberately incapable of masquerading as benchmark data.
      evidence.statistics_eligible = false;
      report.failure_phase = ApplicationFailurePhase::evidence;
      timing.phase(8U);
      status = detail::output_collective_stage(communicator, [&] {
        local_allocation_checkpoint(report.failure_phase, rank);
        output_path = options.run_directory / "evidence.jsonl";
        return Status{};
      });
      if (status)
        status = EvidenceWriter::append(communicator, output_path, services,
                                        evidence, &report.io_failure);
    }
    if (status && (requests[0] || requests[1]))
      status = detail::application_acknowledge(communicator,rank,options.run_directory,
          requests,step.accepted_step,step.accepted_time);
    if (status)
      status = detail::application_status(communicator,rank,options.run_directory,
          stopping ? "stopped" : last ? "completed" : "ready",
          step.accepted_step,step.accepted_time);
    timing.phase(3U);
    return status;
  };
  if (status) status=detail::run_window(options,report,detail::IntervalOrigin::absolute,
                                         advance,poll,publish);
  const Status shared_close_status =
      detail::output_collective_status(communicator, shared_resources.close());
  if (status && !shared_close_status) {
    report.failure_phase = ApplicationFailurePhase::resources;
    status = shared_close_status;
  }
  if (!status) {
    (void)detail::application_status(communicator,rank,options.run_directory,
        "failed",report.accepted_steps,report.final_time);
    report.failure = status;
    return status;
  }
  CommittedOutputSnapshot final_snapshot;
  status = driver.committed_output_snapshot(final_snapshot);
  if (!status) return status;
  if (report.accepted_steps!=final_snapshot.step || report.final_time!=final_snapshot.time)
    return {StatusCode::invalid_plan,kApplicationControlMismatch};
  report.failure_phase = ApplicationFailurePhase::none;
  (void)rank;
  return {};
} catch (const std::bad_alloc&) {
  return {StatusCode::allocation_failure, kApplicationInput};
} catch (...) {
  return {StatusCode::invalid_case, kApplicationInput};
}

detail::SolverMode detail::case_mode(const std::filesystem::path& root) noexcept {
  // Legacy JSON cases retain their recorded semantics. A COAST marker
  // selects its reader even if the runtime is unavailable or unreadable.
  try {
    if (case_source(root).kind!=CaseSource::product) return SolverMode::coast;
    if (std::filesystem::is_directory(root) && !std::filesystem::exists(root/"case.json") &&
        std::filesystem::is_regular_file(root/"supersonic.json"))
      return SolverMode::supersonic;
    return SolverMode::strict;
  } catch (...) {
    return SolverMode::coast;
  }
}

Status ApplicationService::run(MPI_Comm communicator,
                               const ApplicationRunOptions& options,
                               ApplicationRunReport& report) noexcept {
  return detail::run_plan(communicator, options, {detail::case_mode(options.case_root)}, report);
}

Status detail::run_plan(MPI_Comm communicator, const ApplicationRunOptions& options,
                        const RunPlan& plan, ApplicationRunReport& report) noexcept {
  // One entry/exit owner for the public report, including setup and catches.
  report = {};
  report.failure_phase = ApplicationFailurePhase::input;
  detail::LocalPhaseTimer<9U> timing(report.local_phase_nanoseconds);
  const Status outcome = run_application(communicator, plan, options, report, timing);
  report.failure = outcome;
  if (outcome) report.failure_phase = ApplicationFailurePhase::none;
  timing.stop();
  for (auto elapsed : report.local_phase_nanoseconds)
    report.local_run_nanoseconds += elapsed;
  return outcome;
}

}  // namespace hundun
