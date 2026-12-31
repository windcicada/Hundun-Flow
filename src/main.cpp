// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "turb_model_detail.hpp"
#include "app.hpp"
#include "chem_gas_detail.hpp"
#include "mpi_runtime.hpp"
#include "app_driver_detail.hpp"
#include "app_import_detail.hpp"
#include "io_combustor_detail.hpp"
#include "app_identity_build.hpp"

#include <mpi.h>

#include <cstdint>
#include <array>
#include <cerrno>
#include <charconv>
#include <limits>
#include <vector>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <string_view>

namespace {

using hundun::ApplicationRunOptions;
using hundun::ApplicationRunReport;
using hundun::ApplicationService;
using hundun::CaseValidationReport;
using hundun::RestartStorageCompatibility;
using hundun::detail::SolverMode;
using hundun::Status;
using hundun::StatusCode;

const char* failure_phase_name(hundun::ApplicationFailurePhase phase) {
  using Phase = hundun::ApplicationFailurePhase;
  switch (phase) {
    case Phase::none:
      return "setup";
    case Phase::advance:
      return "advance";
    case Phase::visit:
      return "Visit";
    case Phase::screen:
      return "Screen";
    case Phase::monitor:
      return "Monitor";
    case Phase::restart:
      return "Restart";
    case Phase::resources:
      return "resources";
    case Phase::evidence:
      return "Evidence";
    case Phase::input:
      return "input";
    case Phase::case_compile:
      return "case_compile";
    case Phase::product_compile:
      return "product_compile";
    case Phase::driver_create:
      return "driver_create";
    case Phase::initialize:
      return "initialize";
    case Phase::restart_load:
      return "restart_load";
    case Phase::runtime_identity:
      return "runtime_identity";
    case Phase::time_control:
      return "time_control";
  }
  return "unknown";
}

int finish(Status status, int rank) {
  if (!status && rank == 0) {
    std::cerr << hundun::status_message(status)
              << " detail=" << status.detail << '\n';
    if (status.code == StatusCode::invalid_case && status.detail == 10505U)
      std::cerr << "conflicting boundary-derived initial state: supply "
                   "--initial-state p,T,Ux,Uy,Uz[,q...] explicitly\n";
  }
  return status ? 0 : 1;
}

Status broadcast_root_status(Status status, int rank) {
  std::uint64_t wire = rank == 0
                           ? (static_cast<std::uint64_t>(status.code) << 32U) |
                                 status.detail
                           : 0U;
  if (MPI_Bcast(&wire, 1, MPI_UINT64_T, 0, MPI_COMM_WORLD) != MPI_SUCCESS)
    return {StatusCode::mpi_failure, 10504U};
  return {static_cast<StatusCode>(wire >> 32U),
          static_cast<std::uint32_t>(wire)};
}

void usage(int rank) {
  if (rank == 0) {
    std::cerr << "usage:\n"
              << "  hundun                         # case.json + run.json\n"
              << "  hundun run <case-dir> --config <run.json> [overrides]\n"
              << "  hundun run <supersonic-dir> --output <run-dir> --steps <N>"
                 " [--solver-mode supersonic] [same output and restart controls]\n"
              << "  hundun gas <case.json> [--cache <dir>] [--prepare] [--read-only] [--restart <result.json>]\n"
              << "  hundun prepare <setup.json> --output <new-case-dir> [--solver pressure|density]\n"
              << "  hundun start <setup.json> --case <new-case-dir> [--solver pressure|density] [--steps N]\n"
              << "  hundun start <prepared-dir> [--steps N]\n"
              << "  hundun resume <prepared-dir> --from <run-dir> [--from-step N] --output <new-run-dir> (--steps N | --until seconds)\n"
              << "    start/resume: [--output <fresh-dir>] [--max-dt <seconds>] [--trace-stages]\n"
                 "    [--output-interval N] [--restart-interval N] [--monitor-interval N]\n"
                 "    [--diagnostics-interval N] [--visit-format legacy|xml]\n"
                 "    start/resume/run on reacting blocks: [--chemistry-distribution native|striped]\n"
              << "  hundun mesh-info <Decomp> (--stl-z-mm <surface.stl> | --cell-masks <dir> [--internal-faces <dir>] | --all-fluid)\n"
              << "  hundun --version\n"
              << "  hundun status <run-dir>\n"
              << "  hundun restart-info <restart-dir> [--metadata-only]\n"
              << "  hundun import <transfer-dir> --format pdf-transfer-v1|pdf-transfer-v2"
                 " --case <native-case-dir> --output <fresh-restart-dir> [--model-history initialize]\n"
              << "  hundun validate <case-dir> [--dry-plan]\n"
              << "  hundun check <case-dir> [--dry-plan]\n"
              << "  hundun run <case-dir> --output <run-dir> --steps <N>"
                 " [--restart <restart-dir>] [--output-interval <N>]"
                 " [--restart-interval <N>] [--solver-mode strict|coast] [--device cpu|cuda|cuda-resident] [--trace-stages] [--spray-prefix] [--spray-volume-control] [--acoustic [--mean-outlet | --radiation-outlet | --isentropic-outlet] [--reuse-amg] [--conservative-pdf]]"
                 " [--visit-format legacy|xml] [--until <time>] [--monitor-interval <N>] [--diagnostics-interval <N>] [--max-dt <seconds>] [--observe-mg-cost]"
                 " [--initial-state p,T,Ux,Uy,Uz[,q...]]"
                 " [--initial-region i0,j0,k0,i1,j1,k1,T,q...]"
                 " [--restart-method-recovery] [--restart-source-case <case-dir>]"
                 " [--restart-refine-chemistry <source-case-dir>]"
                 " [--restart-storage-compatibility mg-bundle-ghost-v1]\n"
              << "    each interval controls its own output; 0 disables it;"
                 " evidence remains enabled outside the timed step\n"
              << "    initial-state defines the fresh background (Pa, K, m/s);"
                 " q values follow the scalar catalog; incompatible with restart\n"
              << "    max-dt adds an absolute ceiling to adaptive stepping; CFL bounds remain active\n"
              << "    device defaults to cpu. --device cuda requires single-rank JL4 gas, acoustic and IJ\n"
              << "    cuda-resident: native JL4, --solver-mode coast --acoustic, --mean-outlet or --radiation-outlet, one GPU\n"
              << "    conservative-pdf couples the PDF mean and total energy to projected mass flux (CPU JL4, --acoustic --radiation-outlet)\n"
              << "    reuse-amg reuses the HYPRE IJ preconditioner within an acoustic gas or spray sweep\n"
              << "    isentropic-outlet uses a frozen-composition tangent (acoustic CPU, experimental)\n"
              << "    radiation-outlet uses the current interior and supply (acoustic CPU or cuda-resident)\n"
              << "    mean-outlet relaxes mean back pressure (requires acoustic JL4)\n"
              << "    spray-prefix replays one original coupled spray step, skipping all daughters\n"
                 "    after the first depleted slot on each rank (default restores all live drops)\n"
              << "  hundun init-case --output <case-dir>\n";
  }
}

void print_numerical_failure(
    const hundun::NumericalFailureContext& failure) {
  (void)hundun::write_numerical_failure(std::cerr, failure);
}

void print_predictor_failure(
    const hundun::ThermophysicalPredictorFailure& failure) {
  if (!failure.valid) return;
  std::cerr << std::setprecision(17)
            << "predictor_failure_context_v1"
            << " reason=" << static_cast<unsigned>(failure.reason)
            << " field=" << static_cast<unsigned>(failure.field)
            << " field_index=" << failure.field_index
            << " constraint=" << static_cast<unsigned>(failure.constraint)
            << " rank=" << failure.rank
            << " has_cell=" << (failure.has_cell ? 1 : 0)
            << " global_index=" << failure.global_index.x << ','
            << failure.global_index.y << ',' << failure.global_index.z
            << " has_substep=" << (failure.has_substep ? 1 : 0)
            << " substep=" << failure.substep
            << " has_margins=" << (failure.has_margins ? 1 : 0)
            << " margins=" << failure.low_margin << ','
            << failure.high_margin << " scalar_mask=" << failure.scalar_mask
            << " dt_substep=" << failure.dt_substep
            << " maximum_cfl=" << failure.maximum_cfl
            << " local_cfl=" << failure.local_cfl
            << " density_current=" << failure.density_current
            << " density_next=" << failure.density_next
            << " quantity_current=" << failure.quantity_current
            << " quantity_previous=" << failure.quantity_previous
            << " divergence=" << failure.divergence
            << " nonadvective_rhs=" << failure.nonadvective_rhs
            << " conserved_next=" << failure.conserved_next
            << " observed_value=" << failure.observed_value
            << " allowed=" << failure.allowed_lower << ','
            << failure.allowed_upper << '\n';
}

bool positive_integer(std::string_view text, std::uint64_t& out) noexcept {
  if (text.empty()) return false;
  std::uint64_t candidate = 0U;
  const char* begin = text.data();
  const char* end = begin + text.size();
  const auto parsed = std::from_chars(begin, end, candidate);
  if (parsed.ec != std::errc{} || parsed.ptr != end || candidate == 0U)
    return false;
  out = candidate;
  return true;
}

bool positive_real(const char* text, double& out) noexcept {
  char* end = nullptr;
  const double value = std::strtod(text, &end);
  if (end == text || *end != '\0' || !std::isfinite(value) || value <= 0.0)
    return false;
  out = value;
  return true;
}

bool nonnegative_integer(std::string_view text, std::uint64_t& out) noexcept {
  if (text.empty()) return false;
  std::uint64_t candidate = 0U;
  const char* begin = text.data();
  const char* end = begin + text.size();
  const auto parsed = std::from_chars(begin, end, candidate);
  if (parsed.ec != std::errc{} || parsed.ptr != end) return false;
  out = candidate;
  return true;
}

// The leading values are pressure, temperature and velocity. The driver
// validates the exact number of species and passive scalars for this case.
using InitialValues = std::array<double, 5U + hundun::kTransportedScalarLimit>;

template <std::size_t N>
bool numbers(const char* text, std::array<double, N>& values,
             std::size_t& count) noexcept {
  count = 0U;
  const char* cursor = text;
  for (;;) {
    if (*cursor == '\0' || count == values.size()) return false;
    char* end = nullptr;
    errno = 0;
    const double value = std::strtod(cursor, &end);
    if (end == cursor || errno == ERANGE || !std::isfinite(value)) return false;
    values[count++] = value;
    if (*end == '\0') break;
    if (*end != ',') return false;
    cursor = end + 1;
  }
  return true;
}

bool initial_region(const char* text, hundun::DriverInitialRegion& out) {
  std::array<double, 7U + hundun::kTransportedScalarLimit> values{};
  std::size_t count{};
  if (!numbers(text, values, count) || count < 7U) return false;
  std::int32_t box[6]{};
  for (unsigned i = 0; i < 6; ++i) {
    if (values[i] < 0 || values[i] > std::numeric_limits<std::int32_t>::max() ||
        std::floor(values[i]) != values[i]) return false;
    box[i] = static_cast<std::int32_t>(values[i]);
  }
  out.lower = {box[0], box[1], box[2]};
  out.upper = {box[3], box[4], box[5]};
  out.temperature = values[6];
  out.transported_scalars.assign(values.begin() + 7U, values.begin() + count);
  return true;
}

bool initial_state(const char* text, InitialValues& values,
                   hundun::DriverInitialState& out) noexcept {
  std::size_t count{};
  if (!numbers(text, values, count)) return false;
  if (count < 5U || values[0U] <= 0.0 || values[1U] <= 0.0) return false;
  out.pressure_reference = values[0U];
  out.temperature = values[1U];
  out.velocity = {values[2U], values[3U], values[4U]};
  out.transported_scalars = {values.data() + 5U, count - 5U};
  return true;
}

}  // namespace

int main(int argc, char* argv[]) {
  if (!hundun::prepare_mpi_runtime_environment()) return 2;
  if (MPI_Init(&argc, &argv) != MPI_SUCCESS) return 2;
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  std::vector<std::string> arguments;
  std::string case_inputs;
  const auto argument_status=hundun::expand_run_arguments(
      MPI_COMM_WORLD,argc,argv,arguments,&case_inputs);
  if(!argument_status) {
    const int code=finish(argument_status,rank);
    MPI_Finalize();return code;
  }
  std::vector<char*> argument_pointers;
  for(auto& argument:arguments)argument_pointers.push_back(argument.data());
  argument_pointers.push_back(nullptr);
  argc=static_cast<int>(arguments.size());argv=argument_pointers.data();
  int result = 2;
  if (argc>=3 && std::string_view{argv[1]}=="gas") {
    result=hundun::detail::run_gas(MPI_COMM_WORLD,argc,argv);
  } else if ((argc==5 || argc==7) && std::string_view{argv[1]}=="prepare") {
    const char* output=nullptr;
    const char* solver=nullptr;
    bool valid=true;
    for(int i=3;i<argc;i+=2) {
      const std::string_view key=argv[i];
      if(!*argv[i+1]) valid=false;
      else if(key=="--output" && !output) output=argv[i+1];
      else if(key=="--solver" && !solver) solver=argv[i+1];
      else valid=false;
    }
    Status status{};
    if(!rank) {
      if(valid && output) status=hundun::detail::prepare_case(argv[2],output,solver?solver:"");
      else {
        usage(rank);
        status={hundun::StatusCode::invalid_case,10510U};
      }
    }
    result=finish(broadcast_root_status(status,rank),rank);
  } else if ((argc==4 || argc==5 || argc==7) && std::string_view{argv[1]}=="mesh-info" &&
             ((argc==4 && std::string_view{argv[3]}=="--all-fluid") ||
              (argc==5 && *argv[4] && std::string_view{argv[3]}=="--stl-z-mm") ||
              (argc>=5 && *argv[4] && std::string_view{argv[3]}=="--cell-masks" &&
               (argc==5 || (std::string_view{argv[5]}=="--internal-faces" && *argv[6]))))) {
    const auto flag=std::string_view{argv[3]};
    result=hundun::detail::mesh_info(MPI_COMM_WORLD,argv[2],flag=="--stl-z-mm" ? argv[4] : "",
                                     flag=="--cell-masks" ? argv[4] : "",argc==7 ? argv[6] : "");
  } else if (argc == 2 && std::string_view{argv[1]} == "--version") {
    if (rank == 0) std::cout << "HUNDUN-FLOW " << hundun::detail::product_version << "\n";
    result = 0;
  } else if (argc >= 3 && std::string_view{argv[1]} == "import") {
    const char* format=nullptr;
    const char* case_root=nullptr;
    const char* output=nullptr;
    const char* model_history=nullptr;
    bool parsed=true;
    for (int index=3; index<argc && parsed; index+=2) {
      if (index+1>=argc) { parsed=false; break; }
      const std::string_view flag{argv[index]};
      const char** target=flag=="--format" ? &format :
                          flag=="--case" ? &case_root :
                          flag=="--output" ? &output :
                          flag=="--model-history" ? &model_history : nullptr;
      if (!target || *target) { parsed=false; break; }
      *target=argv[index+1];
    }
    if (parsed && format && case_root && output &&
        (!model_history || std::string_view{model_history}=="initialize") &&
        (std::string_view{format}=="pdf-transfer-v1" || std::string_view{format}=="pdf-transfer-v2"))
      result=hundun::detail::import_pdf_transfer(case_root,argv[2],output,false,
          std::string_view{format}=="pdf-transfer-v1" ? 1U : 2U,model_history!=nullptr);
    else usage(rank);
  } else if ((argc==3 || argc==4) && std::string_view{argv[1]}=="restart-info" &&
             (argc==3 || std::string_view{argv[3]}=="--metadata-only")) {
    std::string json;
    const auto status=hundun::RestartReader::inspect(MPI_COMM_WORLD,argv[2],json,argc==3);
    if(status && rank==0)std::cout<<json<<'\n';
    result=finish(status,rank);
  } else if (argc == 3 && std::string_view{argv[1]} == "status") {
    Status status;
    if (rank==0) {
      std::ifstream input(std::filesystem::path(argv[2])/"status.json");
      std::string text;
      if (!input || !std::getline(input,text)) status={StatusCode::io_failure,10509U};
      else std::cout << text << '\n';
    }
    result=finish(broadcast_root_status(status,rank),rank);
  } else if ((argc == 3 || argc == 4) &&
             (std::string_view{argv[1]} == "validate" ||
              std::string_view{argv[1]} == "check") &&
             (argc == 3 || std::string_view{argv[3]} == "--dry-plan")) {
    CaseValidationReport report;
    const Status status =
        ApplicationService::validate(MPI_COMM_WORLD, argv[2], report);
    if (status && rank == 0) {
      const bool reference_pdf=report.summary.reaction_mode==hundun::ReactionMode::esf_tpdf &&
          report.summary.time_scheme==hundun::TimeScheme::cn_be;
      if (reference_pdf || report.summary.split_pasr) {
        const bool strict = report.summary.conservative_pdf;
        const bool fixed = report.summary.fixed_thermodynamic_pressure > 0;
        const bool accurate = strict || fixed;
        const char* const pressure_limit = report.summary.split_pasr
            ? (strict ? "min(configured,1e-14)" : "configured")
            : fixed ? "min(configured,1e-15)"
            : strict ? "1e-14" : "min(configured,1e-4)";
        std::cout << "SOLVE_CONTROL actual=bicgstab_dilu norm=max_residual_density/rnorm"
                  << " balance=" << (strict ? "conservative_remap" : "split")
                  << " pressure_limit=" << pressure_limit
                  << " pdf_iterations=" << (accurate ? 100 : report.summary.split_pasr ? 50 : 10)
                  << " pdf_sweeps=2 batch=distributed";
        if (reference_pdf)
          std::cout << " chemistry_rtol=0 chemistry_atol_kmol_kg=1e-10 chemistry=frozen_T_rho_molar";
        std::cout << '\n';
      }
      std::cout << "VALID case=" << report.case_model
                << " product=" << report.product
                << " time_scheme="
                << (report.summary.time_scheme == hundun::TimeScheme::cn_be
                        ? "cn_be" : "backward_euler")
                << " enthalpy_scheme=" << (report.summary.midpoint_enthalpy ? "CN" : "BE")
                << " pressure_algorithm=" << (report.summary.pressure_algorithm == hundun::LinearAlgorithm::pcg
                        ? "pcg_iccg_spd" : report.summary.pressure_algorithm == hundun::LinearAlgorithm::fgmres ? "fgmres" : "bicgstab")
                << " cfl_definition="
                << hundun::cfl_definition_name(report.summary.convective_cfl_definition)
                << " iccg_workspace_bytes=" << report.summary.iccg_workspace_bytes
                << " passive_workspace_bytes=" << report.summary.passive_workspace_bytes
                << " gas_diffusion_workspace_bytes=" << report.summary.gas_diffusion_workspace_bytes
                << " solid_heat_workspace_bytes=" << report.summary.solid_heat_workspace_bytes
                << " passive_scheme=" << (report.summary.passive_workspace_bytes ? "CN" : "BE")
                << " reference_outer_iterations=" << report.summary.reference_outer_iterations
                << " coupling="
                << (report.summary.coupling == hundun::CouplingKind::outer_corrected
                        ? "outer_corrected"
                    : report.summary.coupling == hundun::CouplingKind::simple
                        ? "SIMPLE" : "PISO")
                << " sgs="
                << hundun::detail::turbulence_name(report.summary.turbulence)
                << " smagorinsky_coefficient=" << report.summary.smagorinsky_coefficient
                << " evaporation=" << report.summary.evaporation_model
                << " breakup=" << report.summary.breakup_model
                << " tcr_model=" << report.summary.tcr_model
                << " tcr_mode="
                << (report.summary.tcr_mode == hundun::TcrMode::shadow ? "shadow" :
                    report.summary.tcr_mode == hundun::TcrMode::experimental ? "experimental" :
                    report.summary.tcr_mode == hundun::TcrMode::validated ? "validated" : "off")
                << " pressure_model=" << (report.summary.fixed_thermodynamic_pressure>0 ? "fixed_thermodynamic" : "coupled")
                << " thermodynamic_pressure_pa=" << report.summary.fixed_thermodynamic_pressure
                << " chemistry="
                << (report.summary.reaction_mode == hundun::ReactionMode::none ? "none"
                    : report.summary.split_pasr ? "pasr_transport_then_interval"
                    : report.summary.interval_chemistry ? "transport_then_interval"
                    : report.summary.reaction_mode == hundun::ReactionMode::esf_tpdf ? "esf_transport_then_interval"
                    : report.summary.reaction_mode == hundun::ReactionMode::pasr_algebraic_v1
                        ? "frozen_pasr" : "frozen_mean")
                << " reaction_model=" << report.summary.reaction_model
                << " derived_output_bytes=" << report.summary.derived_output_bytes
                << " reaction_workspace_bytes=" << report.summary.reaction_workspace_bytes
                << " esf_energy_workspace_bytes=" << report.summary.esf_energy_workspace_bytes
                << " source_response_rtol=" << report.summary.interval_source_relative_tolerance
                << " source_response_atol=" << report.summary.interval_source_absolute_tolerance
                << " energy=" << (report.summary.conservative_total_energy ? "conservative_total" : "enthalpy_material")
                << " global=" << report.summary.global_cells.x << 'x'
                << report.summary.global_cells.y << 'x'
                << report.summary.global_cells.z
                << " local=" << report.summary.local_cells.x << 'x'
                << report.summary.local_cells.y << 'x'
                << report.summary.local_cells.z
                << " fields=" << report.summary.field_count
                << " arena_doubles=" << report.summary.arena_doubles
                << " stages=" << report.summary.graph_stage_count
                << " correctors="
                << static_cast<unsigned>(report.summary.pressure_correctors)
                << " pressure_rtol="
                << report.summary.pressure_relative_tolerance
                << " pressure_atol="
                << report.summary.pressure_absolute_tolerance
                << " pressure_maxit="
                << report.summary.pressure_maximum_iterations
                << " pressure_restart="
                << report.summary.pressure_krylov_restart
                << " sealed=" << (report.summary.sealed ? 1 : 0) << '\n';
    }
    result = finish(status, rank);
  } else if (argc == 4 && std::string_view{argv[1]} == "init-case" &&
             std::string_view{argv[2]} == "--output") {
    Status status;
    if (rank == 0) {
      const std::filesystem::path output = argv[3];
      status = ApplicationService::validate_run_directories(
          output.parent_path() / "__hundun_input_guard__", output,
          HUNDUN_SOURCE_ROOT);
      if (status)
        status = ApplicationService::initialize_case_directory(output);
    }
    status = broadcast_root_status(status, rank);
    if (status && rank == 0) std::cout << "INITIALIZED " << argv[3] << '\n';
    result = finish(status, rank);
  } else if (argc >= 7 && std::string_view{argv[1]} == "run") {
    ApplicationRunOptions options;
    options.target_build_manifest = HUNDUN_RUNTIME_TARGET_MANIFEST;
    options.case_root = argv[2];
    options.source_root = HUNDUN_SOURCE_ROOT;
    bool parsed = true;
    bool saw_output = false;
    bool saw_steps = false;
    bool saw_mode = false, saw_device = false;
    hundun::detail::RunPlan plan;
    plan.case_inputs=case_inputs;
    InitialValues initial_values{};
    std::vector<hundun::DriverInitialRegion> regions;
    for (int index = 3; index < argc && parsed;) {
      const std::string_view flag{argv[index++]};
      if (flag == "--trace-stages") {
        parsed = !plan.trace_stages;
        plan.trace_stages = true;
        continue;
      }
      if (flag == "--observe-mg-cost") {
        parsed = !options.observe_mg_cost;
        options.observe_mg_cost = true;
        continue;
      }
      if (flag == "--conservative-pdf") {
        parsed = !options.conservative_pdf;
        options.conservative_pdf = true;
        continue;
      }
      if (flag == "--reuse-amg") {
        parsed = !options.reuse_amg;
        options.reuse_amg = true;
        continue;
      }
      if (flag == "--isentropic-outlet") {
        parsed = !options.isentropic_outlet;
        options.isentropic_outlet = true;
        continue;
      }
      if (flag == "--radiation-outlet") {
        parsed = !options.radiation_outlet;
        options.radiation_outlet = true;
        continue;
      }
      if (flag == "--mean-outlet") {
        parsed = !options.mean_outlet;
        options.mean_outlet = true;
        continue;
      }
      if (flag == "--acoustic") {
        parsed = !options.acoustic;
        options.acoustic = true;
        continue;
      }
      if (flag == "--spray-volume-control") {
        parsed = !options.spray_volume_control;
        options.spray_volume_control = true;
        continue;
      }
      if (flag == "--spray-prefix") {
        parsed = !options.spray_prefix;
        options.spray_prefix = true;
        continue;
      }
      if (flag == "--restart-method-recovery") {
        parsed = options.restart_history_policy ==
                 hundun::RestartHistoryPolicy::require_compatible;
        options.restart_history_policy =
            hundun::RestartHistoryPolicy::rebuild_method_history;
        continue;
      }
      if (index >= argc) {
        parsed = false;
        break;
      }
      const std::string_view value{argv[index++]};
      if (flag == "--output" && !saw_output) {
        options.run_directory = std::string{value};
        saw_output = true;
      } else if (flag == "--device" && !saw_device) {
        saw_device = true;
        if (value == "cuda") options.use_cuda = true;
        else if (value == "cuda-resident") options.resident_cuda = true;
        else if (value != "cpu") parsed = false;
      } else if (flag == "--solver-mode" && !saw_mode) {
        saw_mode = true;
        if (value == "strict") plan.mode = SolverMode::strict;
        else if (value == "coast") plan.mode = SolverMode::coast;
        else if (value == "supersonic") plan.mode = SolverMode::supersonic;
        else parsed = false;
      } else if (flag == "--chemistry-distribution" &&
                 plan.chemistry_distribution == hundun::detail::ChemistryDistribution::configured) {
        using hundun::detail::ChemistryDistribution;
        if (value == "native") plan.chemistry_distribution = ChemistryDistribution::native;
        else if (value == "striped") plan.chemistry_distribution = ChemistryDistribution::striped;
        else parsed = false;
      } else if (flag == "--steps" && !saw_steps) {
        parsed = positive_integer(value, options.steps);
        saw_steps = true;
      } else if (flag == "--visit-format") {
        parsed=value=="legacy" || value=="xml";
        options.visit_format=value=="xml" ? hundun::VisitFormat::xml : hundun::VisitFormat::legacy_binary;
      } else if (flag == "--until" && options.end_time == 0.0) {
        parsed = positive_real(argv[index - 1], options.end_time);
      } else if (flag == "--output-interval") {
        parsed = nonnegative_integer(value, options.output_interval);
      } else if (flag == "--restart-interval") {
        parsed = nonnegative_integer(value, options.restart_interval);
      } else if (flag == "--monitor-interval") {
        parsed = nonnegative_integer(value, options.monitor_interval);
      } else if (flag == "--diagnostics-interval") {
        parsed = nonnegative_integer(value, options.diagnostics_interval);
      } else if (flag == "--max-dt" && options.time_limits.maximum_dt == 0.0) {
        parsed = positive_real(argv[index - 1], options.time_limits.maximum_dt);
      } else if (flag == "--restart" &&
                 options.restart_directory.empty()) {
        options.restart_directory = std::string{value};
      } else if (flag == "--restart-source-case" && options.restart_source_case.empty()) {
        options.restart_source_case = std::string{value};
        options.restart_history_policy = hundun::RestartHistoryPolicy::rebuild_method_history;
      } else if (flag == "--restart-refine-chemistry" && options.restart_source_case.empty() &&
                 options.restart_history_policy == hundun::RestartHistoryPolicy::require_compatible) {
        options.restart_source_case = std::string{value};
        options.restart_history_policy = hundun::RestartHistoryPolicy::refine_chemistry;
      } else if (flag == "--initial-state" && !options.initial_state.has_value()) {
        hundun::DriverInitialState initial;
        parsed = initial_state(argv[index - 1], initial_values, initial);
        if (parsed) options.initial_state = initial;
      } else if (flag == "--initial-field" && options.initial_field.empty()) {
        parsed = value.size()==64 && value.find_first_not_of("0123456789abcdef")==std::string_view::npos;
        if (parsed) options.initial_field = value;
      } else if (flag == "--initial-region" && regions.size() < 256U) {
        regions.emplace_back();
        parsed = initial_region(argv[index - 1], regions.back());
      } else if (flag == "--restart-storage-compatibility" &&
                 options.restart_storage_compatibility ==
                     RestartStorageCompatibility::strict &&
                 value == "mg-bundle-ghost-v1") {
        options.restart_storage_compatibility =
            RestartStorageCompatibility::mg_bundle_ghost_v1;
      } else {
        parsed = false;
      }
    }
    if (!regions.empty()) {
      if (options.initial_state)
        options.initial_state->regions = {regions.data(), regions.size()};
      else
        parsed = false;
    }
    if (!parsed || !saw_output || !saw_steps ||
        (options.initial_state.has_value() && !options.restart_directory.empty()) ||
        ((options.restart_storage_compatibility != RestartStorageCompatibility::strict ||
          options.restart_history_policy != hundun::RestartHistoryPolicy::require_compatible) &&
         options.restart_directory.empty())) {
      usage(rank);
      result = 2;
    } else {
      ApplicationRunReport report;
      if (!saw_mode) plan.mode=hundun::detail::case_mode(options.case_root);
      const Status status =
          hundun::detail::run_plan(MPI_COMM_WORLD, options, plan, report);
      if (rank == 0) {
        if (report.io_failure.valid)
          std::cerr << "IO_FAILURE rank=" << report.io_failure.rank
                    << " operation="
                    << static_cast<int>(report.io_failure.operation)
                    << " errno=" << report.io_failure.system_error
                    << " path=" << report.io_failure.path.data()
                    << " path_truncated=" << report.io_failure.path_truncated
                    << '\n';
        constexpr const char* phases[] = {
            "setup",       "time_control", "advance",
            "bookkeeping", "visit",        "screen_monitor",
            "restart",     "resources",    "evidence"};
        std::cout << "TIMING_LOCAL rank=0 run_ns="
                  << report.local_run_nanoseconds;
        for (std::size_t i = 0U; i < report.local_phase_nanoseconds.size(); ++i)
          std::cout << ' ' << phases[i]
                    << "_ns=" << report.local_phase_nanoseconds[i];
        std::cout << '\n';
      }
      if (status && rank == 0 && plan.mode == SolverMode::supersonic) {
        std::cout << "COMPLETED steps=" << report.accepted_steps
                  << (report.block_pressure?" solver_mode=pressure time=":" solver_mode=supersonic time=")
                  << std::setprecision(17)
                  << report.final_time << '\n';
      } else if (status && rank == 0 && plan.mode == SolverMode::coast) {
        std::cout << "COMPLETED steps=" << report.accepted_steps
                  << " solver_mode=coast time=" << report.final_time << '\n';
      } else if (status && rank == 0) {
        std::cout
            << "COMPLETED steps=" << report.accepted_steps
            << " restart_storage_migrated=" << report.restart_storage_migrated
            << " restart_source_plan=" << report.restart_source_plan
            << " restart_source_schema=" << report.restart_source_schema
            << " time=" << report.final_time << " product=" << report.product
            << " predictor_limiter_activations="
            << report.predictor_limiter_activations
            << " predictor_min_theta=" << report.minimum_predictor_theta
            << " predictor_low_order_transport_passes="
            << report.predictor_low_order_transport_passes
            << " predictor_low_order_halo_exchanges="
            << report.predictor_low_order_halo_exchanges
            << " advective_convective_cfl_out_max="
            << report.maximum_advective_convective_cfl_out
            << " advective_convective_cfl_abs_max="
            << report.maximum_advective_convective_cfl_abs
            << " advective_convective_cfl_limit="
            << report.advective_convective_cfl_limit
            << " committed_convective_cfl_out_max="
            << report.maximum_committed_convective_cfl_out
            << " committed_convective_cfl_abs_max="
            << report.maximum_committed_convective_cfl_abs
            << " committed_convective_cfl_limit="
            << report.committed_convective_cfl_limit
            << " momentum_afc_applicability="
            << (report.momentum_predictor_limiter.correction_metrics_applicable
                    ? "applicable"
                    : "not_applicable")
            << " momentum_afc_active_faces="
            << report.momentum_predictor_limiter.active_correction_faces
            << " momentum_afc_limited_faces="
            << report.momentum_predictor_limiter.activations;
        if (report.momentum_predictor_limiter
                .correction_metrics_applicable) {
          std::cout << " momentum_afc_retained_l1="
                    << report.momentum_predictor_limiter.theta
                    << " momentum_afc_min_alpha="
                    << report.momentum_predictor_limiter.minimum_face_alpha
                    << " momentum_afc_limited_fraction="
                    << report.momentum_predictor_limiter
                           .limited_face_fraction;
        }
        std::cout << '\n';
      }
      if (!status && rank == 0) {
        std::cerr << "termination_phase="
                  << failure_phase_name(report.failure_phase)
                  << " committed_step=" << report.accepted_steps
                  << " committed_time=" << std::setprecision(17)
                  << report.final_time
                  << " output_root=" << options.run_directory
                  << " attempts=" << report.attempts;
        if (report.initial_time_proposal.evaluated)
          std::cerr << " initial_proposed_dt="
                    << report.initial_time_proposal.proposed_dt
                    << " minimum_dt="
                    << report.initial_time_proposal.minimum_dt;
        std::cerr << '\n';
      }
      if (!status && rank == 0 && report.failed_stage != 0U) {
        std::cerr << "failed_stage=" << report.failed_stage
                  << " attempts=" << report.attempts;
        const bool terminal_physical_audit_present =
            report.piso.final_flux_revision != 0U;
        if (terminal_physical_audit_present) {
          std::cerr << " terminal_audit=available"
                    << " eos=" << report.piso.eos_residual
                    << " continuity=" << report.piso.continuity_residual;
          if (report.piso.continuity_witness.valid)
            std::cerr << " continuity_witness="
                      << report.piso.continuity_witness.global_index.x << ','
                      << report.piso.continuity_witness.global_index.y << ','
                      << report.piso.continuity_witness.global_index.z << '/'
                      << report.piso.continuity_witness.rank << '/'
                      << report.piso.continuity_witness.raw_balance << '/'
                      << report.piso.continuity_witness.unsteady << '/'
                      << report.piso.continuity_witness.flux_divergence << '/'
                      << report.piso.continuity_witness.scale << '/'
                      << report.piso.continuity_witness.global_domain_edge
                      << '/' << report.piso.continuity_witness.density << '/'
                      << report.piso.continuity_witness.accepted_density << '/'
                      << report.piso.continuity_witness.face_fluxes[0U] << ','
                      << report.piso.continuity_witness.face_fluxes[1U] << ','
                      << report.piso.continuity_witness.face_fluxes[2U] << ','
                      << report.piso.continuity_witness.face_fluxes[3U] << ','
                      << report.piso.continuity_witness.face_fluxes[4U] << ','
                      << report.piso.continuity_witness.face_fluxes[5U];
          std::cerr << " energy=" << report.piso.energy_residual
                    << " closed_mass=" << report.piso.closed_mass_residual
                    << " gauge=" << report.piso.gauge_residual
                    << " committed_cfl_out="
                    << report.piso.committed_convective_cfl_out_max
                    << " committed_cfl_abs="
                    << report.piso.committed_convective_cfl_abs_max
                    << " committed_cfl_limit="
                    << report.piso.committed_convective_cfl_limit;
        } else {
          std::cerr << " terminal_audit=unavailable";
        }
        const hundun::CommittedConvectiveCflCertificate& committed_cfl =
            report.piso.committed_convective_cfl;
        if (committed_cfl.valid()) {
          std::cerr << " cfl_definition=" << hundun::cfl_definition_name(committed_cfl.definition)
                    << " committed_cfl_directional=" << committed_cfl.directional_max;
          const auto& winner = committed_cfl.directional_winner;
          if (winner.valid)
            std::cerr << " committed_cfl_directional_winner="
                      << winner.global_cell.x << ',' << winner.global_cell.y << ','
                      << winner.global_cell.z << '/' << winner.rank << '/'
                      << winner.directional << '/' << winner.maximum_face_mass_flow;
        }
        if (committed_cfl.failure_witness.valid) {
          const auto emit_committed_winner = [&](
              const char* label,
              const hundun::ConvectiveCflFailureWitness& winner) {
            std::cerr << ' ' << label << '=' << winner.global_cell.x << ','
                      << winner.global_cell.y << ',' << winner.global_cell.z
                      << '/' << winner.rank << '/' << winner.out << '/'
                      << winner.absolute << '/' << winner.density_volume
                      << '/' << winner.outgoing_mass_flow << '/'
                      << winner.absolute_mass_flow;
          };
          emit_committed_winner(
              "committed_cfl_out_winner",
              committed_cfl.failure_witness.out_winner);
          emit_committed_winner(
              "committed_cfl_abs_winner",
              committed_cfl.failure_witness.absolute_winner);
        }
        if (report.momentum_predictor_limiter.advective_cfl.valid()) {
          const hundun::MomentumAdvectiveCflCertificate& cfl =
              report.momentum_predictor_limiter.advective_cfl;
          std::cerr << " advective_cfl_out=" << cfl.out_max
                    << " advective_cfl_abs=" << cfl.absolute_max
                    << " advective_cfl_directional=" << cfl.directional_max
                    << " advective_cfl_definition=" << hundun::cfl_definition_name(cfl.definition)
                    << " advective_cfl_limit=" << cfl.limit
                    << " advective_cfl_flux_revision=" << cfl.face_flux;
          if (cfl.failure_witness.valid)
            std::cerr << " advective_cfl_witness="
                      << cfl.failure_witness.global_cell.x << ','
                      << cfl.failure_witness.global_cell.y << ','
                      << cfl.failure_witness.global_cell.z << '/'
                      << cfl.failure_witness.rank << '/'
                      << cfl.failure_witness.out << '/'
                      << cfl.failure_witness.absolute << '/'
                      << cfl.failure_witness.density_volume << '/'
                      << cfl.failure_witness.outgoing_mass_flow << '/'
                      << cfl.failure_witness.absolute_mass_flow;
        }
        std::cerr << " pressure_calls="
                  << static_cast<unsigned>(report.piso.pressure_solve_calls)
                  << " pe_refinement_calls="
                  << static_cast<unsigned>(
                         report.piso.pressure_energy_refinement_solve_calls)
                  << " pe_refinement_termination="
                  << static_cast<unsigned>(
                         report.piso.pressure_energy_refinement_termination)
                  << " p1_iterations=" << report.piso.pressure[0U].iterations
                  << " p1_true="
                  << report.piso.pressure[0U].final_true_residual
                  << " p2_iterations=" << report.piso.pressure[1U].iterations
                  << " p2_termination="
                  << static_cast<unsigned>(
                         report.piso.pressure[1U].termination)
                  << " p2_initial="
                  << report.piso.pressure[1U].initial_true_residual
                  << " p2_true="
                  << report.piso.pressure[1U].final_true_residual
                  << " p2_recursive="
                  << report.piso.pressure[1U].recursive_residual
                  << " p2_breakdowns="
                  << report.piso.pressure[1U].norm_breakdown_restarts
                  << " p2_audits="
                  << report.piso.pressure[1U].convergence_audits
                  << " p2_continuity="
                  << report.piso.pressure[1U].final_convergence_metric
                  << " p2_continuity_limit="
                  << report.piso.pressure[1U].convergence_limit
                  << " p2_continuity_rejections="
                  << report.piso.pressure[1U].convergence_rejections
                  << " p2_application_alpha="
                  << report.piso.pressure[1U].convergence_application_scale
                  << " p2_unscaled_continuity="
                  << report.piso.pressure[1U].convergence_unscaled_metric
                  << " p2_maximum_depletion="
                  << report.piso.pressure[1U].convergence_maximum_depletion
                  << " p2_operator_parity_error="
                  << report.piso.pressure[1U]
                         .convergence_operator_parity_error
                  << " p2_failure_provenance_valid="
                  << report.piso.pressure[1U]
                         .convergence_failure_provenance.valid
                  << " p2_predecessor_c1_application_alpha="
                  << report.piso.pressure[1U]
                         .convergence_failure_provenance
                         .predecessor_application_scale
                  << " p2_predecessor_c1_maximum_depletion="
                  << report.piso.pressure[1U]
                         .convergence_failure_provenance
                         .predecessor_maximum_depletion
                  << " p2_limiting_global_cell="
                  << report.piso.pressure[1U]
                         .convergence_failure_provenance.global_cell
                  << " p2_limiting_global_x="
                  << report.piso.pressure[1U]
                         .convergence_failure_provenance.global_index.x
                  << " p2_limiting_global_y="
                  << report.piso.pressure[1U]
                         .convergence_failure_provenance.global_index.y
                  << " p2_limiting_global_z="
                  << report.piso.pressure[1U]
                         .convergence_failure_provenance.global_index.z
                  << " p2_limiting_owner_rank="
                  << report.piso.pressure[1U]
                         .convergence_failure_provenance.owner_rank
                  << " p2_limiting_pressure_activity="
                  << static_cast<unsigned>(
                         report.piso.pressure[1U]
                             .convergence_failure_provenance
                             .pressure_activity)
                  << " p2_limiting_rho_c1="
                  << report.piso.pressure[1U]
                         .convergence_failure_provenance.density
                  << " p2_limiting_psi="
                  << report.piso.pressure[1U]
                         .convergence_failure_provenance.psi
                  << " p2_limiting_raw_delta_p="
                  << report.piso.pressure[1U]
                         .convergence_failure_provenance.raw_correction
                  << " p2_limiting_depletion="
                  << report.piso.pressure[1U]
                         .convergence_failure_provenance.depletion
                  << " p2_limiting_bdf_storage="
                  << report.piso.pressure[1U]
                         .convergence_failure_provenance.bdf_storage
                  << " p2_limiting_c1_flux_divergence="
                  << report.piso.pressure[1U]
                         .convergence_failure_provenance.flux_divergence
                  << " p2_limiting_reconstructed_rhs="
                  << report.piso.pressure[1U]
                         .convergence_failure_provenance.reconstructed_rhs
                  << " p2_limiting_sealed_rhs="
                  << report.piso.pressure[1U]
                         .convergence_failure_provenance.sealed_rhs
                  << " p2_limiting_rhs_absolute_mismatch="
                  << report.piso.pressure[1U]
                         .convergence_failure_provenance
                         .rhs_absolute_mismatch
                  << " p2_limiting_rhs_relative_mismatch="
                  << report.piso.pressure[1U]
                         .convergence_failure_provenance
                         .rhs_relative_mismatch
                  << " momentum_calls="
                  << static_cast<unsigned>(
                         report.momentum_predictor_solve.solve_calls)
                  << " u1_iterations="
                  << report.momentum_predictor_solve.components[0U].iterations
                  << " u1_true="
                  << report.momentum_predictor_solve.components[0U]
                         .final_true_residual
                  << " u2_iterations="
                  << report.momentum_predictor_solve.components[1U].iterations
                  << " u2_true="
                  << report.momentum_predictor_solve.components[1U]
                         .final_true_residual
                  << " u3_iterations="
                  << report.momentum_predictor_solve.components[2U].iterations
                  << " u3_true="
                  << report.momentum_predictor_solve.components[2U]
                         .final_true_residual
                  << " requested_bdf_order="
                  << static_cast<unsigned>(report.requested_bdf.order)
                  << " effective_bdf_order="
                  << static_cast<unsigned>(report.effective_bdf.order)
                  << " temporal_method_fallback="
                  << (report.temporal_method_fallback ? 1 : 0)
                  << " predictor_calls="
                  << static_cast<unsigned>(
                         report.thermophysical_predictor_calls)
                  << " predictor_theta="
                  << report.thermophysical_predictor.theta
                  << " predictor_constraint="
                  << static_cast<unsigned>(
                         report.thermophysical_predictor.constraint)
                  << " predictor_bdf_alpha="
                  << report.thermophysical_predictor.bdf_endpoint_alpha
                  << " predictor_source_alpha="
                  << report.thermophysical_predictor.source_endpoint_alpha
                  << " predictor_high_margin="
                  << report.thermophysical_predictor.high_margin
                  << " predictor_rank="
                  << report.thermophysical_predictor.limiting_rank
                  << " predictor_cell="
                  << report.thermophysical_predictor.limiting_cell.x << ','
                  << report.thermophysical_predictor.limiting_cell.y << ','
                  << report.thermophysical_predictor.limiting_cell.z;
      }
      if (!status && rank == 0 && report.failed_stage != 0U &&
          report.pressure_energy_globalization.valid) {
        const hundun::PressureEnergyGlobalizationAttemptReport&
            globalization =
            report.pressure_energy_globalization;
        std::cerr << " pe_corrector="
                  << static_cast<unsigned>(globalization.corrector)
                  << " pe_trajectory_count="
                  << static_cast<unsigned>(globalization.trajectory_count)
                  << " pe_max_dp="
                  << globalization.maximum_absolute_pressure_correction
                  << " pe_max_dh="
                  << globalization.maximum_absolute_enthalpy_correction
                  << " pe_baseline="
                  << globalization.baseline.global_normalized_continuity
                  << '/'
                  << globalization.baseline.global_normalized_energy;
        for (std::size_t index = 0U;
             index < globalization.sample_count; ++index) {
          const hundun::PressureEnergyGlobalizationSample& sample =
              globalization.candidates[index];
          std::cerr << " pe" << index << '=' << sample.alpha << '/'
                    << sample.global_normalized_continuity << '/'
                    << sample.global_normalized_energy << '/'
                    << sample.thermodynamically_admissible << '/'
                    << sample.state_and_flux_finite;
        }
        for (std::size_t index = 0U;
             index < globalization.trajectory_count &&
             index < globalization.trajectory.size(); ++index) {
          const auto& iteration = globalization.trajectory[index];
          std::cerr
              << " pe_path" << index << '='
              << static_cast<unsigned>(iteration.corrector) << '/'
              << static_cast<unsigned>(iteration.refinement_iteration) << '/'
              << iteration.baseline.global_normalized_continuity << '/'
              << iteration.baseline.global_normalized_energy << '/'
              << iteration.selected.alpha << '/'
              << iteration.selected.global_normalized_continuity << '/'
              << iteration.selected.global_normalized_energy << '/'
              << iteration.maximum_absolute_pressure_correction << '/'
              << iteration.maximum_absolute_enthalpy_correction;
        }
      }
      if (!status && rank == 0 && report.failed_stage != 0U)
        std::cerr << '\n';
      if (!status && rank == 0) {
        print_numerical_failure(report.numerical_failure);
        (void)hundun::write_step_completion_failure(
            std::cerr, report.step_completion);
      }
      if (!status && rank == 0)
        print_predictor_failure(report.thermophysical_predictor.failure);
      result = finish(status, rank);
    }
  } else {
    usage(rank);
  }
  MPI_Finalize();
  return result;
}
