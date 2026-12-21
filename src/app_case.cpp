// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "io_case_detail.hpp"

#include <mpi.h>
#include <algorithm>
#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <limits>
#include <new>
#include <type_traits>
#include <utility>
#include <vector>

namespace hundun::case_input {

static_assert(std::is_nothrow_move_assignable_v<ValidatedModel>,
              "ValidatedModel publication must not allocate or throw");

static_assert(sizeof(double) == sizeof(std::uint64_t) &&
                  std::numeric_limits<double>::is_iec559,
              "case wire requires IEEE-754 binary64 doubles");

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
std::atomic<detail::FileOpenObserver> g_file_open_observer{nullptr};
std::atomic<int> g_last_lowest_failing_rank{-1};
#endif

Status invalid_case(Detail detail_code) noexcept {
  return {StatusCode::invalid_case, static_cast<std::uint32_t>(detail_code)};
}

void notify_file_open(int rank) noexcept {
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  const auto observer = g_file_open_observer.load(std::memory_order_relaxed);
  if (observer != nullptr) {
    observer(rank);
  }
#else
  static_cast<void>(rank);
#endif
}

void record_lowest_failing_rank(int rank) noexcept {
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  g_last_lowest_failing_rank.store(rank, std::memory_order_relaxed);
#else
  static_cast<void>(rank);
#endif
}

Status bcast_header(std::array<std::uint64_t, 4U>& header, MPI_Comm communicator) {
  if (MPI_Bcast(header.data(), static_cast<int>(header.size()), MPI_UINT64_T, 0,
                communicator) != MPI_SUCCESS) {
    return {StatusCode::mpi_failure, detail_collective};
  }
  return {};
}

}  // namespace hundun::case_input

namespace hundun {

namespace fs = std::filesystem;
using case_input::bcast_header;
using case_input::compile_on_root;
using case_input::deserialize_model;
using case_input::detail_collective;
using case_input::detail_json_value;
using case_input::detail_wire;
using case_input::invalid_case;
using case_input::record_lowest_failing_rank;
using case_input::serialize_model;
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
using case_input::g_file_open_observer;
using case_input::g_last_lowest_failing_rank;
#endif

namespace detail {

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
void set_file_open_observer_for_test(FileOpenObserver observer) noexcept {
  g_file_open_observer.store(observer, std::memory_order_relaxed);
}

int last_lowest_failing_rank_for_test() noexcept {
  return g_last_lowest_failing_rank.load(std::memory_order_relaxed);
}

Status serialize_model_for_test(const ValidatedModel& model,
                                std::vector<std::uint8_t>& out) {
  return serialize_model(model, out);
}

Status deserialize_model_for_test(const std::vector<std::uint8_t>& bytes,
                                  ValidatedModel& out) {
  return deserialize_model(bytes, out);
}
#endif

}  // namespace detail

Status CaseCompiler::validate_chemistry_refinement(MPI_Comm communicator,
    const fs::path& source_root, const ValidatedModel& source,
    const fs::path& target_root, const ValidatedModel& target) {
  if (communicator == MPI_COMM_NULL)
    return {StatusCode::invalid_plan, detail_collective};
  const auto eligible=[](const ValidatedModel& source,const ValidatedModel& target) {
    const auto& a=source.reaction;
    const auto& b=target.reaction;
    return source.fingerprint && target.fingerprint &&
      a.mode!=ReactionMode::none && b.mode==a.mode &&
      a.representation==ReactionSpec::Representation::direct_cantera &&
      b.representation==a.representation &&
      b.relative_tolerance<=a.relative_tolerance &&
      b.absolute_tolerance<=a.absolute_tolerance &&
      b.maximum_internal_steps>=a.maximum_internal_steps &&
      (b.relative_tolerance<a.relative_tolerance || b.absolute_tolerance<a.absolute_tolerance);
  };
  const bool supported=eligible(source,target);
  std::array<std::uint64_t,3> minimum{source.fingerprint,target.fingerprint,supported ? 1U : 0U},maximum=minimum;
  if (MPI_Allreduce(MPI_IN_PLACE,minimum.data(),3,MPI_UINT64_T,MPI_MIN,communicator)!=MPI_SUCCESS ||
      MPI_Allreduce(MPI_IN_PLACE,maximum.data(),3,MPI_UINT64_T,MPI_MAX,communicator)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,detail_collective};
  if (minimum!=maximum || !minimum[2]) return invalid_case(detail_json_value);
  int rank{};
  if (MPI_Comm_rank(communicator,&rank)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,detail_collective};
  std::array<std::uint64_t,4> header{};
  if (!rank) try {
    ValidatedModel actual_source,actual_target,witness;
    std::vector<std::uint8_t> payload;
    auto status=compile_on_root(source_root,rank,actual_source,payload);
    if (status) status=compile_on_root(target_root,rank,actual_target,payload);
    if (status && (actual_source.fingerprint!=source.fingerprint || actual_target.fingerprint!=target.fingerprint))
      status=invalid_case(detail_json_value);
    if (status && !eligible(actual_source,actual_target)) status=invalid_case(detail_json_value);
    if (status) {
      auto normalized=actual_target.reaction;
      normalized.relative_tolerance=actual_source.reaction.relative_tolerance;
      normalized.absolute_tolerance=actual_source.reaction.absolute_tolerance;
      normalized.maximum_internal_steps=actual_source.reaction.maximum_internal_steps;
      status=compile_on_root(target_root,rank,witness,payload,nullptr,nullptr,nullptr,&normalized);
      if (status && witness.fingerprint!=actual_source.fingerprint)
        status=invalid_case(detail_json_value);
    }
    header[0]=static_cast<std::uint64_t>(status.code);header[1]=status.detail;
  } catch (const std::bad_alloc&) {
    header[0]=static_cast<std::uint64_t>(StatusCode::allocation_failure);header[1]=detail_json_value;
  } catch (...) {
    header[0]=static_cast<std::uint64_t>(StatusCode::invalid_case);header[1]=detail_json_value;
  }
  const auto status=bcast_header(header,communicator);
  if (!status) return status;
  return {static_cast<StatusCode>(header[0]),static_cast<std::uint32_t>(header[1])};
}

Status CaseCompiler::validate_transport_change(MPI_Comm communicator,
    const fs::path& source_root, const ValidatedModel& source,
    const fs::path& target_root, const ValidatedModel& target) {
  if (communicator == MPI_COMM_NULL)
    return {StatusCode::invalid_plan, detail_collective};
  const auto all_law = [](const ValidatedModel &model, TransportLaw law) {
    return !model.thermophysics.species.empty() && std::all_of(
        model.thermophysics.species.begin(), model.thermophysics.species.end(),
        [=](const SpeciesThermophysicalSpec &species) { return species.transport_law == law; });
  };
  const bool transport_change = all_law(source, TransportLaw::sutherland) &&
      all_law(target, TransportLaw::perry);
  bool outlet_change = false;
  for (std::size_t face = 0; face < target.boundaries.size(); ++face) {
    if (source.boundaries[face].flow_kind == BoundaryKind::zero_gradient_mass_outlet &&
        target.boundaries[face].flow_kind == BoundaryKind::pressure_outlet &&
        target.boundaries[face].allow_backflow) {
      outlet_change = true;
    }
  }
  outlet_change &= all_law(source, TransportLaw::perry) &&
      all_law(target, TransportLaw::perry);
  const bool solver_change = source.solver.pressure.algorithm != target.solver.pressure.algorithm;
  const bool supported = source.fingerprint != 0U && target.fingerprint != 0U &&
      source.time.scheme == TimeScheme::cn_be && target.time.scheme == TimeScheme::cn_be &&
      source.reaction.mode == ReactionMode::none && target.reaction.mode == ReactionMode::none &&
      !source.spray && !target.spray && (transport_change || outlet_change || solver_change);
  std::array<std::uint64_t, 3U> minimum{
      source.fingerprint, target.fingerprint, supported ? 1U : 0U}, maximum = minimum;
  if (MPI_Allreduce(MPI_IN_PLACE, minimum.data(), 3, MPI_UINT64_T, MPI_MIN, communicator) != MPI_SUCCESS ||
      MPI_Allreduce(MPI_IN_PLACE, maximum.data(), 3, MPI_UINT64_T, MPI_MAX, communicator) != MPI_SUCCESS)
    return {StatusCode::mpi_failure, detail_collective};
  if (minimum != maximum || minimum[2] == 0U) return invalid_case(detail_json_value);
  int rank = 0;
  if (MPI_Comm_rank(communicator, &rank) != MPI_SUCCESS)
    return {StatusCode::mpi_failure, detail_collective};
  std::array<std::uint64_t, 4U> header{};
  if (rank == 0) {
    ValidatedModel actual_source, actual_target;
    std::vector<std::uint8_t> payload;
    PlanFingerprint source_base{}, target_base{};
    auto status = compile_on_root(source_root, rank, actual_source, payload,
                                  transport_change ? &source_base : nullptr);
    if (status) status = compile_on_root(target_root, rank, actual_target, payload,
                                        transport_change ? &target_base : nullptr);
    if (status && (actual_source.fingerprint != source.fingerprint ||
                   actual_target.fingerprint != target.fingerprint))
      status = invalid_case(detail_json_value);
    if (status && outlet_change) {
      // Re-hash the target with only the admitted outlet kind/backflow switch
      // restored. Every other input, including transport and asset bytes,
      // remains in the ordinary source identity lane.
      auto normalized = actual_target.boundaries;
      for (std::size_t face = 0; face < normalized.size(); ++face) {
        if (actual_source.boundaries[face].flow_kind == BoundaryKind::zero_gradient_mass_outlet &&
            normalized[face].flow_kind == BoundaryKind::pressure_outlet &&
            normalized[face].allow_backflow) {
          normalized[face].flow_kind = BoundaryKind::zero_gradient_mass_outlet;
          normalized[face].allow_backflow = actual_source.boundaries[face].allow_backflow;
        }
      }
      ValidatedModel witness;
      status = compile_on_root(target_root, rank, witness, payload, nullptr, &normalized);
      source_base = actual_source.fingerprint;
      target_base = witness.fingerprint;
    }
    if (status && solver_change) {
      auto normalized = actual_target.solver;
      normalized.pressure.algorithm = actual_source.solver.pressure.algorithm;
      normalized.pressure.krylov_restart = actual_source.solver.pressure.krylov_restart;
      normalized.pressure.mg_correction_scaling = actual_source.solver.pressure.mg_correction_scaling;
      ValidatedModel witness;
      status = compile_on_root(target_root,rank,witness,payload,nullptr,nullptr,&normalized);
      source_base = actual_source.fingerprint;
      target_base = witness.fingerprint;
    }
    if (status && (source_base == 0U || source_base != target_base))
      status = invalid_case(detail_json_value);
    header[0] = static_cast<std::uint64_t>(status.code);
    header[1] = status.detail;
  }
  const auto broadcast = bcast_header(header, communicator);
  if (!broadcast) return broadcast;
  return {static_cast<StatusCode>(header[0]), static_cast<std::uint32_t>(header[1])};
}

Status CaseCompiler::load_and_compile(MPI_Comm communicator,
                                      const fs::path& case_root,
                                      ValidatedModel& out) {
  if (communicator == MPI_COMM_NULL) {
    return {StatusCode::invalid_plan, detail_collective};
  }

  int rank = 0;
  int size = 0;
  if (MPI_Comm_rank(communicator, &rank) != MPI_SUCCESS ||
      MPI_Comm_size(communicator, &size) != MPI_SUCCESS || size <= 0) {
    return {StatusCode::mpi_failure, detail_collective};
  }

  Status root_status{};
  ValidatedModel root_model;
  std::vector<std::uint8_t> payload;
  if (rank == 0) {
    root_status = compile_on_root(case_root, rank, root_model, payload);
  }

  std::array<std::uint64_t, 4U> header{};
  if (rank == 0) {
    header[0] = static_cast<std::uint64_t>(root_status.code);
    header[1] = root_status.detail;
    header[2] = root_status ? static_cast<std::uint64_t>(payload.size()) : 0U;
    header[3] = root_status ? std::numeric_limits<std::uint64_t>::max() : 0U;
  }
  const Status header_status = bcast_header(header, communicator);
  if (!header_status) {
    return header_status;
  }
  if (header[0] > static_cast<std::uint64_t>(StatusCode::io_failure) ||
      header[1] > std::numeric_limits<std::uint32_t>::max()) {
    return {StatusCode::invalid_plan, detail_wire};
  }
  const Status collective_status{static_cast<StatusCode>(header[0]),
                                 static_cast<std::uint32_t>(header[1])};
  if (!collective_status) {
    record_lowest_failing_rank(
        header[3] <= static_cast<std::uint64_t>(std::numeric_limits<int>::max())
            ? static_cast<int>(header[3])
            : -1);
    return collective_status;
  }
  record_lowest_failing_rank(-1);
  if (header[2] == 0U || header[2] > detail::kMaxWireBytes ||
      header[2] > static_cast<std::uint64_t>(std::numeric_limits<int>::max())) {
    return {StatusCode::invalid_plan, detail_wire};
  }

  int allocation_ok = 1;
  if (rank != 0) {
    try {
      payload.resize(static_cast<std::size_t>(header[2]));
    } catch (...) {
      allocation_ok = 0;
    }
  }
  int all_allocations_ok = 0;
  if (MPI_Allreduce(&allocation_ok, &all_allocations_ok, 1, MPI_INT, MPI_MIN,
                    communicator) != MPI_SUCCESS) {
    return {StatusCode::mpi_failure, detail_collective};
  }
  if (all_allocations_ok == 0) {
    const int candidate = allocation_ok != 0 ? size : rank;
    int lowest = size;
    if (MPI_Allreduce(&candidate, &lowest, 1, MPI_INT, MPI_MIN, communicator) !=
        MPI_SUCCESS) {
      return {StatusCode::mpi_failure, detail_collective};
    }
    record_lowest_failing_rank(lowest);
    return {StatusCode::allocation_failure,
            static_cast<std::uint32_t>(lowest)};
  }

  if (MPI_Bcast(payload.data(), static_cast<int>(payload.size()), MPI_BYTE, 0,
                communicator) != MPI_SUCCESS) {
    return {StatusCode::mpi_failure, detail_collective};
  }

  ValidatedModel decoded;
  const Status decode_status = deserialize_model(payload, decoded);
  int decode_ok = decode_status ? 1 : 0;
  int all_decode_ok = 0;
  if (MPI_Allreduce(&decode_ok, &all_decode_ok, 1, MPI_INT, MPI_MIN,
                    communicator) != MPI_SUCCESS) {
    return {StatusCode::mpi_failure, detail_collective};
  }
  if (all_decode_ok == 0) {
    const int local_allocation_failure =
        decode_status.code == StatusCode::allocation_failure ? 1 : 0;
    int any_allocation_failure = 0;
    if (MPI_Allreduce(&local_allocation_failure, &any_allocation_failure, 1,
                      MPI_INT, MPI_MAX, communicator) != MPI_SUCCESS) {
      return {StatusCode::mpi_failure, detail_collective};
    }
    const bool selected_failure =
        any_allocation_failure != 0 ? local_allocation_failure != 0
                                    : decode_ok == 0;
    const int candidate = selected_failure ? rank : size;
    int lowest = size;
    if (MPI_Allreduce(&candidate, &lowest, 1, MPI_INT, MPI_MIN, communicator) !=
        MPI_SUCCESS) {
      return {StatusCode::mpi_failure, detail_collective};
    }
    record_lowest_failing_rank(lowest);
    return any_allocation_failure != 0
               ? Status{StatusCode::allocation_failure,
                        static_cast<std::uint32_t>(lowest)}
               : Status{StatusCode::invalid_plan, detail_wire};
  }

  out = std::move(decoded);
  return {};
}

}  // namespace hundun
