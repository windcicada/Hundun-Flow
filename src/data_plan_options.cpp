// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "data_driver_detail.hpp"

namespace hundun {

using plan_detail::collective_semantic;
using plan_detail::development_keys;
using plan_detail::development_options;
using plan_detail::kLocalFlux;
using plan_detail::kPdfDonor;
using plan_detail::kPdfMatch;
using plan_detail::kPdfProjection;
using plan_detail::kProductCollective;
using plan_detail::product_collective_status;
using plan_detail::reduce_ibm_reconstruction_audit;

namespace plan_detail {

Status reduce_ibm_reconstruction_audit(
    MPI_Comm communicator, const IbmReconstructionAudit& local,
    IbmReconstructionAudit& global) noexcept {
  if (!local.valid ||
      local.policy > IbmReconstructionPolicy::adaptive_order ||
      local.standard_reach == 0U ||
      local.group_count != local.quadratic_groups + local.linear_groups) {
    return {StatusCode::invalid_plan, kProductCollective};
  }
  std::array<std::uint64_t, 9U> counts{{
      local.group_count,
      local.quadratic_groups,
      local.linear_groups,
      local.expanded_search_groups,
      local.rank_fallback_groups,
      local.condition_fallback_groups,
      local.coverage_fallback_groups,
      local.donor_fallback_groups,
      local.valid ? 1U : 0U,
  }};
  if (MPI_Allreduce(MPI_IN_PLACE, counts.data(),
                    static_cast<int>(counts.size()), MPI_UINT64_T, MPI_SUM,
                    communicator) != MPI_SUCCESS) {
    return {StatusCode::mpi_failure, kProductCollective};
  }
  std::array<unsigned int, 2U> identity{{
      static_cast<unsigned int>(local.policy),
      static_cast<unsigned int>(local.standard_reach),
  }};
  std::array<unsigned int, 2U> minimum = identity;
  std::array<unsigned int, 2U> maximum = identity;
  if (MPI_Allreduce(MPI_IN_PLACE, minimum.data(),
                    static_cast<int>(minimum.size()), MPI_UNSIGNED, MPI_MIN,
                    communicator) != MPI_SUCCESS ||
      MPI_Allreduce(MPI_IN_PLACE, maximum.data(),
                    static_cast<int>(maximum.size()), MPI_UNSIGNED, MPI_MAX,
                    communicator) != MPI_SUCCESS ||
      minimum != maximum) {
    return {StatusCode::mpi_failure, kProductCollective};
  }
  std::array<double, 2U> maxima{{local.maximum_condition_estimate,
                                 local.maximum_functional_l1}};
  if (MPI_Allreduce(MPI_IN_PLACE, maxima.data(),
                    static_cast<int>(maxima.size()), MPI_DOUBLE, MPI_MAX,
                    communicator) != MPI_SUCCESS ||
      !std::isfinite(maxima[0U]) || !std::isfinite(maxima[1U])) {
    return {StatusCode::mpi_failure, kProductCollective};
  }
  global = {};
  global.valid = true;
  global.policy = local.policy;
  global.standard_reach = local.standard_reach;
  global.group_count = counts[0U];
  global.quadratic_groups = counts[1U];
  global.linear_groups = counts[2U];
  global.expanded_search_groups = counts[3U];
  global.rank_fallback_groups = counts[4U];
  global.condition_fallback_groups = counts[5U];
  global.coverage_fallback_groups = counts[6U];
  global.donor_fallback_groups = counts[7U];
  global.maximum_condition_estimate = maxima[0U];
  global.maximum_functional_l1 = maxima[1U];
  return {};
}

// Cold local stages must agree before the next collective or destruction of
// MPI-owning candidates. A communication failure itself is not recoverable
// merely because a local allocation error can be propagated this way.
Status product_collective_status(MPI_Comm communicator, Status local) noexcept {
  int rank = 0, size = 0;
  if (MPI_Comm_rank(communicator, &rank) != MPI_SUCCESS ||
      MPI_Comm_size(communicator, &size) != MPI_SUCCESS || size <= 0)
    return {StatusCode::mpi_failure, kProductCollective};
  const int candidate = local ? size : rank;
  int failing = size;
  if (MPI_Allreduce(&candidate, &failing, 1, MPI_INT, MPI_MIN, communicator) !=
      MPI_SUCCESS)
    return {StatusCode::mpi_failure, kProductCollective};
  if (failing == size) return {};
  std::uint64_t wire = 0U;
  if (rank == failing)
    wire = (static_cast<std::uint64_t>(local.code) << 32U) | local.detail;
  if (MPI_Bcast(&wire, 1, MPI_UINT64_T, failing, communicator) != MPI_SUCCESS)
    return {StatusCode::mpi_failure, kProductCollective};
  return {static_cast<StatusCode>(wire >> 32U),
          static_cast<std::uint32_t>(wire)};
}

PlanFingerprint development_options() noexcept {
  // Reserve zero for invalid input, including when every rank is invalid.
  PlanFingerprint options = UINT64_C(1) << development_keys.size();
  for (std::size_t i = 0; i < development_keys.size(); ++i) {
    const char* value = std::getenv(development_keys[i]);
    if (!value) continue;
    if (value[0] != '1' || value[1] != '\0') return 0;
    options |= UINT64_C(1) << i;
  }
  // Keep the original switch mask and reserve its next free bit. This
  // changes neither the plan nor the log format when the profile is unset.
  if (const char* match = std::getenv("HF_P8_MATCH")) {
    if (match[0] != '1' || match[1] != '\0' || !detail::pdf_start_step()) return 0;
    options |= kPdfMatch;
  }
  if (const char* donor = std::getenv("HF_P8_DONOR")) {
    if (donor[0] != '1' || donor[1] != '\0' || !(options & kPdfMatch)) return 0;
    options |= kPdfDonor;
  }
  if (const char* projection = std::getenv("HF_P8_PROJECTION")) {
    if (projection[0] != '1' || projection[1] != '\0' || !(options & kPdfDonor))
      return 0;
    options |= kPdfProjection;
  }
  if (const char* local = std::getenv("HF_P9_LOCAL")) {
    if (local[0] != '1' || local[1] != '\0' ||
        !std::getenv("HF_P1_TEST") || !std::getenv("HF_P2_CARRIER") ||
        !std::getenv("HF_P1_SPARSE") || !std::getenv("HF_P2_COMPONENTS") ||
        !std::getenv("HF_P3_REMAP") || !std::getenv("HF_P4_LINES") ||
        !std::getenv("HF_P6_FLUX") ||
        (detail::pdf_start_step() && !(options & kPdfProjection))) return 0;
    options |= kLocalFlux;
  }
  return options;
}

Status collective_semantic(MPI_Comm communicator,
  PlanFingerprint fingerprint) noexcept {
  PlanFingerprint minimum = 0U;
  PlanFingerprint maximum = 0U;
  const int minimum_rc = MPI_Allreduce(&fingerprint, &minimum, 1,
                                       MPI_UINT64_T, MPI_MIN, communicator);
  const int maximum_rc = MPI_Allreduce(&fingerprint, &maximum, 1,
                                       MPI_UINT64_T, MPI_MAX, communicator);
  if (minimum_rc != MPI_SUCCESS || maximum_rc != MPI_SUCCESS) {
    return {StatusCode::mpi_failure, kProductCollective};
  }
  return minimum == maximum && minimum != 0U
             ? Status{}
             : Status{StatusCode::invalid_plan, kProductCollective};
}

}  // namespace plan_detail

}  // namespace hundun
