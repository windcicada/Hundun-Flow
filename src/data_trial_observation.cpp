// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "data_plan_parts.hpp"

namespace hundun {

using plan_detail::convective_cfl_acceptance_status;
using plan_detail::kProductBinding;

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
using plan_detail::candidate_field_range;
using plan_detail::candidate_ranges_disjoint;
using plan_detail::capture_candidate_field_storage;
using plan_detail::consume_candidate_globalization_arm;
using plan_detail::consume_product_piso_bind_failure;
using plan_detail::consume_restart_restore_allocation_failure;
using plan_detail::g_candidate_globalization_armed;
using plan_detail::g_candidate_globalization_diagnostic;
using plan_detail::g_candidate_globalization_published;
using plan_detail::g_candidate_poison_armed;
using plan_detail::g_candidate_poison_corrector;
using plan_detail::g_candidate_poison_kind;
using plan_detail::g_candidate_poison_rank;
using plan_detail::g_candidate_storage_diagnostic;
using plan_detail::g_candidate_storage_published;
using plan_detail::g_cold_velocity_dependents_diagnostic;
using plan_detail::g_cold_velocity_dependents_published;
using plan_detail::g_final_flux_history_diagnostic;
using plan_detail::g_final_flux_history_published;
using plan_detail::g_fresh_initialization_diagnostic;
using plan_detail::g_fresh_initialization_generation;
using plan_detail::g_fresh_initialization_poison_armed;
using plan_detail::g_fresh_initialization_poison_kind;
using plan_detail::g_fresh_initialization_poison_rank;
using plan_detail::g_fresh_initialization_published;
using plan_detail::g_pressure_correction_warm_start_diagnostic;
using plan_detail::g_pressure_correction_warm_start_published;
using plan_detail::g_pressure_correction_warm_start_suppressed;
using plan_detail::g_product_piso_bind_failure_armed;
using plan_detail::g_product_piso_bind_failure_rank;
using plan_detail::g_restart_restore_allocation_failure_armed;
using plan_detail::g_restart_restore_allocation_failure_point;
using plan_detail::g_restart_restore_allocation_failure_rank;
using plan_detail::g_restart_restore_allocation_lowest_failing_rank;
using plan_detail::publish_candidate_globalization_diagnostic;
using plan_detail::publish_candidate_storage_diagnostic;
using plan_detail::publish_fresh_initialization_diagnostic;
#endif

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
namespace plan_detail {

std::atomic<bool> g_candidate_globalization_armed{false};

std::atomic<bool> g_candidate_globalization_published{false};

detail::PressureEnergyCandidateGlobalizationDiagnostic
    g_candidate_globalization_diagnostic{};

std::atomic<bool> g_candidate_storage_published{false};

detail::PressureEnergyCandidateStorageDiagnostic g_candidate_storage_diagnostic{};

std::atomic<bool> g_product_piso_bind_failure_armed{false};

std::atomic<int> g_product_piso_bind_failure_rank{-1};

std::atomic<bool> g_candidate_poison_armed{false};

std::atomic<int> g_candidate_poison_rank{-1};

std::atomic<std::uint8_t> g_candidate_poison_kind{0U};

std::atomic<std::uint8_t> g_candidate_poison_corrector{0U};

std::atomic<bool> g_final_flux_history_published{false};

detail::ProductFinalFluxHistoryDiagnostic g_final_flux_history_diagnostic{};

std::atomic<bool> g_pressure_correction_warm_start_published{false};

std::atomic<bool> g_pressure_correction_warm_start_suppressed{false};

detail::PressureCorrectionWarmStartDiagnostic
    g_pressure_correction_warm_start_diagnostic{};

std::atomic<bool> g_fresh_initialization_published{false};

std::atomic<bool> g_fresh_initialization_poison_armed{false};

std::atomic<int> g_fresh_initialization_poison_rank{-1};

std::atomic<std::uint8_t> g_fresh_initialization_poison_kind{0U};

std::atomic<RevisionToken> g_fresh_initialization_generation{0U};

detail::FreshInitializationDiagnostic g_fresh_initialization_diagnostic{};

std::atomic<bool> g_cold_velocity_dependents_published{false};

detail::ColdVelocityDependentsDiagnostic
    g_cold_velocity_dependents_diagnostic{};

std::atomic<bool> g_restart_restore_allocation_failure_armed{false};

std::atomic<int> g_restart_restore_allocation_failure_rank{-1};

std::atomic<std::uint8_t> g_restart_restore_allocation_failure_point{0U};

std::atomic<int> g_restart_restore_allocation_lowest_failing_rank{-1};

bool consume_candidate_globalization_arm() noexcept {
  return g_candidate_globalization_armed.exchange(false,
                                                   std::memory_order_acq_rel);
}

void publish_candidate_globalization_diagnostic(
    const detail::PressureEnergyCandidateGlobalizationDiagnostic&
        diagnostic) noexcept {
  g_candidate_globalization_diagnostic = diagnostic;
  g_candidate_globalization_published.store(diagnostic.valid,
                                             std::memory_order_release);
}

void publish_candidate_storage_diagnostic(
    const detail::PressureEnergyCandidateStorageDiagnostic& diagnostic) noexcept {
  g_candidate_storage_diagnostic = diagnostic;
  g_candidate_storage_published.store(diagnostic.valid,
                                      std::memory_order_release);
}

void publish_fresh_initialization_diagnostic(
    const detail::FreshInitializationDiagnostic& diagnostic) noexcept {
  g_fresh_initialization_diagnostic = diagnostic;
  g_fresh_initialization_published.store(diagnostic.valid,
                                         std::memory_order_release);
}

bool consume_restart_restore_allocation_failure(
    detail::RestartRestoreAllocationPoint point, int rank) noexcept {
  if (!g_restart_restore_allocation_failure_armed.load(
          std::memory_order_acquire) ||
      g_restart_restore_allocation_failure_point.load(
          std::memory_order_acquire) != static_cast<std::uint8_t>(point))
    return false;
  const bool armed = g_restart_restore_allocation_failure_armed.exchange(
      false, std::memory_order_acq_rel);
  return armed &&
         rank == g_restart_restore_allocation_failure_rank.load(
                     std::memory_order_acquire);
}

bool consume_product_piso_bind_failure(int rank) noexcept {
  if (!g_product_piso_bind_failure_armed.load(std::memory_order_acquire) ||
      rank !=
          g_product_piso_bind_failure_rank.load(std::memory_order_acquire))
    return false;
  return g_product_piso_bind_failure_armed.exchange(
      false, std::memory_order_acq_rel);
}

bool candidate_field_range(const FieldView& view,
                           const ArenaFieldLayout& layout,
                           std::uintptr_t& begin,
                           std::uintptr_t& end) noexcept {
  if (view.base == nullptr || layout.offset_doubles < layout.raw_offset_doubles ||
      layout.replica_stride_doubles == 0U ||
      view.replica >= layout.replicas)
    return false;
  const std::size_t interior_offset =
      layout.offset_doubles - layout.raw_offset_doubles;
  const std::uintptr_t base =
      reinterpret_cast<std::uintptr_t>(view.base);
  const std::size_t prefix_bytes = interior_offset * sizeof(double);
  const std::size_t span_bytes =
      layout.replica_stride_doubles * sizeof(double);
  if (base < prefix_bytes ||
      base - prefix_bytes >
          std::numeric_limits<std::uintptr_t>::max() - span_bytes)
    return false;
  begin = base - prefix_bytes;
  end = begin + span_bytes;
  return begin < end;
}

Status capture_candidate_field_storage(
    StateLayers& layers, const ArenaLayout& layout, FieldId candidate_field,
    FieldId live_field, bool live_is_trial,
    detail::PressureEnergyCandidateFieldStorageDiagnostic& out) noexcept {
  FieldView candidate;
  FieldView live;
  Status status = layers.runtime_view(FieldLifetime::persistent_workspace,
                                      candidate_field, candidate);
  if (status) {
    status = live_is_trial
                 ? layers.view(StateRole::trial, live_field, live)
                 : layers.runtime_view(FieldLifetime::persistent_workspace,
                                       live_field, live);
  }
  const ArenaFieldLayout* candidate_layout = layout.field(candidate_field);
  const ArenaFieldLayout* live_layout = layout.field(live_field);
  if (!status || candidate_layout == nullptr || live_layout == nullptr ||
      candidate.ghosts.x != candidate.ghosts.y ||
      candidate.ghosts.x != candidate.ghosts.z ||
      !candidate_field_range(candidate, *candidate_layout,
                             out.candidate_begin, out.candidate_end) ||
      !candidate_field_range(live, *live_layout, out.trial_begin,
                             out.trial_end)) {
    return status ? Status{StatusCode::invalid_plan, kProductBinding} : status;
  }
  out.candidate_field = candidate.field;
  out.trial_field = live.field;
  out.candidate_base = reinterpret_cast<std::uintptr_t>(candidate.base);
  out.trial_base = reinterpret_cast<std::uintptr_t>(live.base);
  out.candidate_revision = candidate.revision;
  out.trial_revision = live.revision;
  out.candidate_storage = candidate.storage_identity;
  out.trial_storage = live.storage_identity;
  out.candidate_revision_domain = candidate.revision_domain;
  out.trial_revision_domain = live.revision_domain;
  out.components = candidate.components;
  out.ghost_width = static_cast<std::uint8_t>(candidate.ghosts.x);
  const bool disjoint = out.candidate_end <= out.trial_begin ||
                        out.trial_end <= out.candidate_begin;
  if (out.candidate_field == out.trial_field ||
      out.candidate_revision == 0U || out.trial_revision == 0U ||
      out.candidate_revision == out.trial_revision ||
      out.candidate_storage == 0U ||
      out.candidate_storage != out.trial_storage ||
      out.candidate_revision_domain == 0U ||
      out.candidate_revision_domain != out.trial_revision_domain ||
      !disjoint)
    return {StatusCode::invalid_plan, kProductBinding};
  return {};
}

bool candidate_ranges_disjoint(
    const detail::PressureEnergyCandidateFieldStorageDiagnostic& left,
    const detail::PressureEnergyCandidateFieldStorageDiagnostic& right) noexcept {
  return left.candidate_begin != 0U && left.candidate_begin < left.candidate_end &&
         right.candidate_begin != 0U &&
         right.candidate_begin < right.candidate_end &&
         (left.candidate_end <= right.candidate_begin ||
          right.candidate_end <= left.candidate_begin);
}

}  // namespace plan_detail
#endif

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
namespace detail {

void arm_pressure_energy_candidate_globalization_once_for_test() noexcept {
  g_candidate_globalization_published.store(false, std::memory_order_release);
  g_candidate_globalization_diagnostic = {};
  g_candidate_globalization_armed.store(true, std::memory_order_release);
}

void clear_pressure_energy_candidate_globalization_for_test() noexcept {
  g_candidate_globalization_armed.store(false, std::memory_order_release);
  g_candidate_globalization_published.store(false, std::memory_order_release);
  g_candidate_globalization_diagnostic = {};
}

bool pressure_energy_candidate_globalization_diagnostic_for_test(
    PressureEnergyCandidateGlobalizationDiagnostic& out) noexcept {
  if (!g_candidate_globalization_published.load(std::memory_order_acquire)) {
    out = {};
    return false;
  }
  out = g_candidate_globalization_diagnostic;
  return out.valid;
}

bool pressure_energy_candidate_storage_diagnostic_for_test(
    PressureEnergyCandidateStorageDiagnostic& out) noexcept {
  if (!g_candidate_storage_published.load(std::memory_order_acquire)) {
    out = {};
    return false;
  }
  out = g_candidate_storage_diagnostic;
  return out.valid;
}

void arm_product_piso_bind_failure_once_for_test(int failing_rank) noexcept {
  g_product_piso_bind_failure_rank.store(failing_rank,
                                         std::memory_order_release);
  g_product_piso_bind_failure_armed.store(true, std::memory_order_release);
}

void clear_product_piso_bind_failure_for_test() noexcept {
  g_product_piso_bind_failure_armed.store(false, std::memory_order_release);
  g_product_piso_bind_failure_rank.store(-1, std::memory_order_release);
}

void arm_pressure_energy_candidate_poison_once_for_test(
    int poison_rank, PressureEnergyCandidatePoisonKind kind,
    std::uint8_t corrector) noexcept {
  g_candidate_poison_rank.store(poison_rank, std::memory_order_release);
  g_candidate_poison_kind.store(static_cast<std::uint8_t>(kind),
                                std::memory_order_release);
  g_candidate_poison_corrector.store(corrector, std::memory_order_release);
  g_candidate_poison_armed.store(true, std::memory_order_release);
}

void clear_pressure_energy_candidate_poison_for_test() noexcept {
  g_candidate_poison_armed.store(false, std::memory_order_release);
  g_candidate_poison_rank.store(-1, std::memory_order_release);
  g_candidate_poison_corrector.store(0U, std::memory_order_release);
}

bool product_final_flux_history_diagnostic_for_test(
    ProductFinalFluxHistoryDiagnostic& out) noexcept {
  if (!g_final_flux_history_published.load(std::memory_order_acquire)) {
    out = {};
    return false;
  }
  out = g_final_flux_history_diagnostic;
  return out.valid;
}

bool pressure_correction_warm_start_diagnostic_for_test(
    PressureCorrectionWarmStartDiagnostic& out) noexcept {
  if (!g_pressure_correction_warm_start_published.load(
          std::memory_order_acquire)) {
    out = {};
    return false;
  }
  out = g_pressure_correction_warm_start_diagnostic;
  return out.valid;
}

void suppress_pressure_correction_warm_start_once_for_test() noexcept {
  g_pressure_correction_warm_start_suppressed.store(
      true, std::memory_order_release);
}

void arm_fresh_initialization_candidate_poison_once_for_test(
    int poison_rank, FreshInitializationPoisonKind kind) noexcept {
  g_fresh_initialization_poison_rank.store(poison_rank,
                                           std::memory_order_release);
  g_fresh_initialization_poison_kind.store(
      static_cast<std::uint8_t>(kind), std::memory_order_release);
  g_fresh_initialization_poison_armed.store(true,
                                            std::memory_order_release);
  g_fresh_initialization_published.store(false, std::memory_order_release);
  g_fresh_initialization_diagnostic = {};
}

void clear_fresh_initialization_diagnostic_for_test() noexcept {
  g_fresh_initialization_poison_armed.store(false,
                                            std::memory_order_release);
  g_fresh_initialization_poison_rank.store(-1, std::memory_order_release);
  g_fresh_initialization_published.store(false, std::memory_order_release);
  g_fresh_initialization_diagnostic = {};
  g_cold_velocity_dependents_published.store(false,
                                             std::memory_order_release);
  g_cold_velocity_dependents_diagnostic = {};
}

bool fresh_initialization_diagnostic_for_test(
    FreshInitializationDiagnostic& out) noexcept {
  if (!g_fresh_initialization_published.load(std::memory_order_acquire)) {
    out = {};
    return false;
  }
  out = g_fresh_initialization_diagnostic;
  return out.valid;
}

bool cold_velocity_dependents_diagnostic_for_test(
    ColdVelocityDependentsDiagnostic& out) noexcept {
  if (!g_cold_velocity_dependents_published.load(std::memory_order_acquire)) {
    out = {};
    return false;
  }
  out = g_cold_velocity_dependents_diagnostic;
  return out.valid;
}

void arm_restart_restore_allocation_failure_once_for_test(
    int failing_rank, RestartRestoreAllocationPoint point) noexcept {
  g_restart_restore_allocation_failure_rank.store(failing_rank,
                                                   std::memory_order_release);
  g_restart_restore_allocation_failure_point.store(
      static_cast<std::uint8_t>(point), std::memory_order_release);
  g_restart_restore_allocation_lowest_failing_rank.store(
      -1, std::memory_order_release);
  g_restart_restore_allocation_failure_armed.store(
      true, std::memory_order_release);
}

void clear_restart_restore_allocation_failure_for_test() noexcept {
  g_restart_restore_allocation_failure_armed.store(
      false, std::memory_order_release);
  g_restart_restore_allocation_failure_rank.store(-1,
                                                   std::memory_order_release);
  g_restart_restore_allocation_lowest_failing_rank.store(
      -1, std::memory_order_release);
}

int restart_restore_allocation_lowest_failing_rank_for_test() noexcept {
  return g_restart_restore_allocation_lowest_failing_rank.load(
      std::memory_order_acquire);
}

Status convective_cfl_acceptance_status_for_test(
    TimeControlKind control, double outward_max, double limit) noexcept {
  return convective_cfl_acceptance_status(control, outward_max, limit);
}

}  // namespace detail
#endif

}  // namespace hundun
