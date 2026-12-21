// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow.hpp"
#include "ibm.hpp"

#include "data_terminal_audit.h"
#include "data_view_interval_detail.hpp"
#include "discrete_cartesian_detail.hpp"
#include "linsys_equation_detail.hpp"
#include "flow_piso_detail.hpp"
#include "flow_mass_source_detail.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <new>
#include <utility>

#include "flow_piso_identity_detail.hpp"
#include "flow_piso_state_detail.hpp"

namespace hundun {

using piso_detail::double_bits;
using piso_detail::finite_positive;
using piso_detail::hash_mix;
using piso_detail::kFnvOffset;
using piso_detail::kPisoNumerical;
using piso_detail::kPisoSolve;
using piso_detail::kPressureCorrectionSafetyFraction;
using piso_detail::patch_rank;
using piso_detail::same_pressure_certificate;

namespace {

constexpr std::uint64_t kPressureCorrectionAuditSemanticVersion = 4U;

bool encode_global_cell(Int3 index, Int3 cells,
                        std::uint64_t& encoded) noexcept {
  if (cells.x <= 0 || cells.y <= 0 || cells.z <= 0 || index.x < 0 ||
      index.y < 0 || index.z < 0 || index.x >= cells.x ||
      index.y >= cells.y || index.z >= cells.z) {
    return false;
  }
  const std::uint64_t x = static_cast<std::uint64_t>(index.x);
  const std::uint64_t y = static_cast<std::uint64_t>(index.y);
  const std::uint64_t z = static_cast<std::uint64_t>(index.z);
  const std::uint64_t nx = static_cast<std::uint64_t>(cells.x);
  const std::uint64_t ny = static_cast<std::uint64_t>(cells.y);
  if (z > (std::numeric_limits<std::uint64_t>::max() - y) / ny) return false;
  const std::uint64_t yz = y + ny * z;
  if (yz > (std::numeric_limits<std::uint64_t>::max() - x) / nx)
    return false;
  encoded = x + nx * yz;
  return true;
}

}  // namespace

class PressureContinuityConvergenceAudit final
    : public LinearConvergenceAudit {
 public:
  struct Provisional {
    bool valid{};
    PressureCorrectionCertificate pressure{};
    double alpha{};
    ConstFieldView audited_workspace{};
  };

  PressureContinuityConvergenceAudit(
      PressureVelocityCoupler& coupler,
      PressureCorrectionCertificate pressure,
      ConstFieldView sealed_rhs) noexcept
      : coupler_(&coupler), pressure_(pressure), sealed_rhs_(sealed_rhs) {}

  LinearConvergenceAuditCertificate certificate() const noexcept override {
    return coupler_ == nullptr
               ? LinearConvergenceAuditCertificate{}
               : coupler_->pressure_convergence_certificate(pressure_);
  }

  Status evaluate(ConstFieldView solution, ConstFieldView true_residual,
                  ReductionEngine& reductions,
                  LinearConvergenceAuditResult& result) noexcept override {
    provisional_ = {};
    if (coupler_ == nullptr)
      return {StatusCode::invalid_plan, kPisoSolve};
    double selected_alpha = 1.0;
    Status status = coupler_->audit_pressure_convergence(
        pressure_, solution, true_residual, reductions, selected_alpha,
        result);
    if (status && result.terminal_rejection) {
      status = coupler_->capture_pressure_failure_provenance(
          pressure_, solution, sealed_rhs_, reductions, result);
    }
    if (status && result.accepted) {
      provisional_.valid = true;
      provisional_.pressure = pressure_;
      provisional_.alpha = selected_alpha;
      provisional_.audited_workspace = solution;
    }
    return status;
  }

  bool take_provisional(Provisional& out) noexcept {
    out = provisional_;
    provisional_ = {};
    return out.valid;
  }

 private:
  PressureVelocityCoupler* coupler_{};
  PressureCorrectionCertificate pressure_{};
  ConstFieldView sealed_rhs_{};
  Provisional provisional_{};
};

LinearConvergenceAuditCertificate
PressureVelocityCoupler::pressure_convergence_certificate(
    const PressureCorrectionCertificate& pressure) const noexcept {
  if (implementation_ == nullptr ||
      !implementation_->pressure_boundary.current() || !pressure.valid() ||
      pressure.corrector != 2U ||
      !same_pressure_certificate(
          pressure, implementation_->pressure_correction)) {
    return {};
  }
  const Impl& impl = *implementation_;
  std::uint64_t fingerprint = kFnvOffset;
  fingerprint = hash_mix(fingerprint, UINT64_C(0x7032636f6e74696e));
  fingerprint = hash_mix(fingerprint, impl.plan);
  fingerprint = hash_mix(fingerprint, pressure.time);
  fingerprint = hash_mix(fingerprint, pressure.geometry);
  fingerprint = hash_mix(fingerprint, pressure.numeric_boundary);
  fingerprint = hash_mix(
      fingerprint, pressure.thermophysical_boundary_semantics);
  fingerprint = hash_mix(
      fingerprint, pressure.thermophysical_boundary_collective_lineage);
  fingerprint =
      hash_mix(fingerprint, pressure.thermophysical_boundary_target);
  fingerprint = hash_mix(fingerprint,
                         kPressureCorrectionAuditSemanticVersion);
  fingerprint = hash_mix(fingerprint, double_bits(impl.continuity_tolerance));
  fingerprint = hash_mix(
      fingerprint, double_bits(kPressureCorrectionSafetyFraction));
  fingerprint = hash_mix(
      fingerprint,
      impl.continuity_activity.collective_fingerprint == 0U
          ? UINT64_C(0x66756c6c646f6d61)
          : impl.continuity_activity.collective_fingerprint);
  return {fingerprint == 0U ? 1U : fingerprint};
}

Status PressureVelocityCoupler::audit_pressure_convergence(
    const PressureCorrectionCertificate& pressure,
    ConstFieldView correction, ConstFieldView true_residual,
    ReductionEngine& reductions, double& selected_alpha,
    LinearConvergenceAuditResult& result) noexcept {
  if (implementation_ == nullptr ||
      pressure_convergence_certificate(pressure).collective_fingerprint ==
          0U) {
    return {StatusCode::invalid_plan, kPisoSolve};
  }
  Impl& impl = *implementation_;
  selected_alpha = 1.0;
  const PressureCorrectionInput& input = impl.pressure_input;
  const Int3 cells = impl.cells;
  const bool bdf2 = input.bdf.order == 2U;
  if (!detail::valid_cell_view(correction, cells, 0U, 1U, 1U) ||
      !detail::valid_cell_view(true_residual, cells, 0U, 1U, 0U) ||
      !detail::valid_mass_source(input.mass_source, impl.mass_source_identity, input.time, cells) ||
      input.intermediate.corrector != 2U ||
      input.intermediate.dependency != pressure.intermediate ||
      input.intermediate.thermophysical_boundary_semantics !=
          pressure.thermophysical_boundary_semantics ||
      input.intermediate.thermophysical_boundary_target !=
          pressure.thermophysical_boundary_target ||
      input.intermediate.thermophysical_boundary_rank_local_binding !=
          pressure.thermophysical_boundary_rank_local_binding ||
      input.intermediate.thermophysical_boundary_collective_lineage !=
          pressure.thermophysical_boundary_collective_lineage ||
      input.intermediate.thermophysical_boundary_rank_local_lineage !=
          pressure.thermophysical_boundary_rank_local_lineage ||
      !detail::valid_cell_view(input.density_trial, cells, 0U, 1U, 0U) ||
      !detail::valid_cell_view(input.density_accepted, cells, 0U, 1U, 0U) ||
      (bdf2 && !detail::valid_cell_view(input.density_previous, cells, 0U,
                                       1U, 0U)) ||
      !detail::valid_cell_view(input.drho_dp_h_y, cells, 0U, 1U, 0U)) {
    return {StatusCode::invalid_plan, kPisoSolve};
  }

  const PressureContinuityActivityView activity = impl.continuity_activity;
  const auto offset = [](Int3 shape, Int3 value) noexcept {
    return static_cast<std::size_t>(value.x) +
           static_cast<std::size_t>(shape.x) *
               (static_cast<std::size_t>(value.y) +
                static_cast<std::size_t>(shape.y) *
                    static_cast<std::size_t>(value.z));
  };
  double local_max_depletion = 0.0;
  Status local;
  for (std::int32_t iz = 0; iz < cells.z && local; ++iz) {
    for (std::int32_t iy = 0; iy < cells.y && local; ++iy) {
      for (std::int32_t ix = 0; ix < cells.x; ++ix) {
        const Int3 cell{ix, iy, iz};
        const double rho = input.density_trial.unchecked(cell, 0U);
        const double psi = input.drho_dp_h_y.unchecked(cell, 0U);
        const double delta = correction.unchecked(cell, 0U);
        if (!finite_positive(rho) || !std::isfinite(psi) || psi < 0.0 ||
            !std::isfinite(delta)) {
          local = {StatusCode::numerical_failure, kPisoNumerical};
          break;
        }
        const double psi_delta = psi * delta;
        if (!std::isfinite(psi_delta)) {
          local = {StatusCode::numerical_failure, kPisoNumerical};
          break;
        }
        const double depletion = std::max(0.0, -psi_delta / rho);
        if (!std::isfinite(depletion)) {
          local = {StatusCode::numerical_failure, kPisoNumerical};
          break;
        }
        local_max_depletion = std::max(local_max_depletion, depletion);
      }
    }
  }
  double global_max_depletion = 0.0;
  Status status = reductions.checked_max(
      {&local_max_depletion, 1U}, {&global_max_depletion, 1U}, local);
  if (!status) return status;
  double alpha = 1.0;
  if (global_max_depletion > kPressureCorrectionSafetyFraction) {
    alpha = std::nextafter(
        kPressureCorrectionSafetyFraction / global_max_depletion, 0.0);
  }
  if (!std::isfinite(alpha) || !(alpha > 0.0) || alpha > 1.0)
    return {StatusCode::numerical_failure, kPisoNumerical};
  const auto corrected_face = [&](CartesianAxis axis, Int3 face,
                                  double application_scale) noexcept {
    const ConstFaceFieldView source =
        detail::select(as_const(impl.workspace.phi_h_by_a), axis);
    const ConstFaceFieldView coefficient =
        axis == CartesianAxis::x
            ? as_const(impl.workspace.x_pressure_coefficient)
            : (axis == CartesianAxis::y
                   ? as_const(impl.workspace.y_pressure_coefficient)
                   : as_const(impl.workspace.z_pressure_coefficient));
    Span<const std::uint8_t> active_faces;
    if (axis == CartesianAxis::x)
      active_faces = activity.x_faces;
    else if (axis == CartesianAxis::y)
      active_faces = activity.y_faces;
    else
      active_faces = activity.z_faces;
    if (active_faces.size != 0U &&
        active_faces.data[offset(source.extents, face)] == 0U) {
      double expected = 0.0;
      if (impl.immersed_interface != nullptr)
        impl.immersed_interface->prescribed_face_flux(axis, face, expected);
      // Fail the numerical audit on a corrupted predictor instead of silently
      // repairing it while evaluating convergence. Fixed sources have no
      // pressure-correction response, irrespective of application_scale.
      return source.unchecked(face) == expected ? expected :
          std::numeric_limits<double>::quiet_NaN();
    }
    return source.unchecked(face) +
           impl.pressure_boundary.mass_flux_response_unchecked(
               correction, axis, face, coefficient.unchecked(face),
               application_scale);
  };

  double local_max = 0.0;
  for (std::int32_t iz = 0; iz < cells.z; ++iz) {
    for (std::int32_t iy = 0; iy < cells.y; ++iy) {
      for (std::int32_t ix = 0; ix < cells.x; ++ix) {
        const Int3 cell{ix, iy, iz};
        if (activity.cells.size != 0U &&
            activity.cells.data[offset(cells, cell)] == 0U)
          continue;
        const double raw_delta = correction.unchecked(cell, 0U);
        const double delta = alpha == 1.0 ? raw_delta : alpha * raw_delta;
        const double rho = input.density_trial.unchecked(cell, 0U) +
                           input.drho_dp_h_y.unchecked(cell, 0U) * delta;
        if (!std::isfinite(raw_delta) || !std::isfinite(delta) ||
            !std::isfinite(rho) || !(rho > 0.0)) {
          local = {StatusCode::numerical_failure, kPisoNumerical};
          continue;
        }
        const double rho_n = input.density_accepted.unchecked(cell, 0U);
        const double rho_nm1 =
            bdf2 ? input.density_previous.unchecked(cell, 0U) : 0.0;
        const double fxm = corrected_face(CartesianAxis::x, cell, alpha);
        const double fxp =
            corrected_face(CartesianAxis::x, {ix + 1, iy, iz}, alpha);
        const double fym = corrected_face(CartesianAxis::y, cell, alpha);
        const double fyp =
            corrected_face(CartesianAxis::y, {ix, iy + 1, iz}, alpha);
        const double fzm = corrected_face(CartesianAxis::z, cell, alpha);
        const double fzp =
            corrected_face(CartesianAxis::z, {ix, iy, iz + 1}, alpha);
        double eos_residual = 0.0;
        double continuity_residual = 0.0;
        double mass = 0.0;
        double volume_sum = 0.0;
        double absolute_pressure = 0.0;
        double pressure_moment = 0.0;
        double pressure_weight = 0.0;
        if (hf_reference_common_terminal_cell_v2(
                rho, rho, rho_n, rho_nm1,
                detail::cell_volume(*impl.kernels, cell), input.bdf.a0,
                input.bdf.a1, input.bdf.a2, fxm, fxp, fym, fyp, fzm, fzp,
                detail::mass_source_rate(input.mass_source, cell),
                0.0, 0, 0.0, &eos_residual, &continuity_residual, &mass,
                &volume_sum, &absolute_pressure, &pressure_moment,
                &pressure_weight) != 0) {
          local = {StatusCode::numerical_failure, kPisoNumerical};
          continue;
        }
        local_max = std::max(local_max, continuity_residual);
      }
    }
  }
  double local_unscaled_max = local_max;
  double local_operator_parity_error = 0.0;
  if (alpha < 1.0 && local) {
    local_unscaled_max = 0.0;
    for (std::int32_t iz = 0; iz < cells.z; ++iz) {
      for (std::int32_t iy = 0; iy < cells.y; ++iy) {
        for (std::int32_t ix = 0; ix < cells.x; ++ix) {
          const Int3 cell{ix, iy, iz};
          if (activity.cells.size != 0U &&
              activity.cells.data[offset(cells, cell)] == 0U)
            continue;
          const double delta = correction.unchecked(cell, 0U);
          const double rho = input.density_trial.unchecked(cell, 0U) +
                             input.drho_dp_h_y.unchecked(cell, 0U) * delta;
          const double rho_n = input.density_accepted.unchecked(cell, 0U);
          const double rho_nm1 =
              bdf2 ? input.density_previous.unchecked(cell, 0U) : 0.0;
          const double fxm = corrected_face(CartesianAxis::x, cell, 1.0);
          const double fxp =
              corrected_face(CartesianAxis::x, {ix + 1, iy, iz}, 1.0);
          const double fym = corrected_face(CartesianAxis::y, cell, 1.0);
          const double fyp =
              corrected_face(CartesianAxis::y, {ix, iy + 1, iz}, 1.0);
          const double fzm = corrected_face(CartesianAxis::z, cell, 1.0);
          const double fzp =
              corrected_face(CartesianAxis::z, {ix, iy, iz + 1}, 1.0);
          const double volume = detail::cell_volume(*impl.kernels, cell);
          const double unsteady =
              volume * (input.bdf.a0 * rho + input.bdf.a1 * rho_n +
                        input.bdf.a2 * rho_nm1 - detail::mass_source_rate(input.mass_source, cell));
          const double flux_sum = (fxp - fxm) + (fyp - fym) + (fzp - fzm);
          const double raw_continuity = unsteady + flux_sum;
          const double scale =
              std::abs(volume * input.bdf.a0 * rho) +
              std::abs(volume * input.bdf.a1 * rho_n) +
              std::abs(volume * input.bdf.a2 * rho_nm1) + std::abs(fxm) +
              std::abs(fxp) + std::abs(fym) + std::abs(fyp) +
              std::abs(fzm) + std::abs(fzp) +
              std::abs(volume * detail::mass_source_rate(input.mass_source, cell));
          const double denominator =
              std::max(scale, std::numeric_limits<double>::min());
          const double unscaled_metric =
              std::abs(raw_continuity) / denominator;
          const double parity_error =
              std::abs(raw_continuity +
                       true_residual.unchecked(cell, 0U)) /
              denominator;
          if (!std::isfinite(rho) || !std::isfinite(unsteady) ||
              !std::isfinite(flux_sum) || !std::isfinite(scale) ||
              !std::isfinite(unscaled_metric) ||
              !std::isfinite(parity_error)) {
            local = {StatusCode::numerical_failure, kPisoNumerical};
            continue;
          }
          local_unscaled_max =
              std::max(local_unscaled_max, unscaled_metric);
          local_operator_parity_error =
              std::max(local_operator_parity_error, parity_error);
        }
      }
    }
  }
  const double local_metrics[3U]{local_max, local_unscaled_max,
                                 local_operator_parity_error};
  double global_metrics[3U]{};
  status = reductions.checked_max({local_metrics, 3U}, {global_metrics, 3U},
                                  local);
  if (!status) return status;
  LinearConvergenceAuditResult candidate;
  candidate.metric = global_metrics[0U];
  candidate.limit = impl.continuity_tolerance;
  candidate.application_scale = alpha;
  candidate.unscaled_metric = global_metrics[1U];
  candidate.maximum_depletion = global_max_depletion;
  candidate.operator_parity_error = global_metrics[2U];
  candidate.accepted = candidate.metric <= impl.continuity_tolerance;
  candidate.terminal_rejection =
      !candidate.accepted && alpha < 1.0 &&
      candidate.unscaled_metric <= impl.continuity_tolerance &&
      candidate.operator_parity_error <= impl.continuity_tolerance;
  result = candidate;
  if (candidate.accepted) selected_alpha = alpha;
  return {};
}

Status PressureVelocityCoupler::capture_pressure_failure_provenance(
    const PressureCorrectionCertificate& pressure,
    ConstFieldView correction, ConstFieldView sealed_rhs,
    ReductionEngine& reductions,
    LinearConvergenceAuditResult& result) noexcept {
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kPisoSolve};
  }
  Impl& impl = *implementation_;
  const PressureCorrectionInput& input = impl.pressure_input;
  const Int3 cells = impl.cells;
  const bool bdf2 = input.bdf.order == 2U;
  const bool valid =
      impl.kernels != nullptr && impl.geometry != nullptr &&
      result.terminal_rejection && !result.accepted &&
      std::isfinite(result.application_scale) &&
      result.application_scale > 0.0 && result.application_scale < 1.0 &&
      std::isfinite(result.maximum_depletion) &&
      result.maximum_depletion > kPressureCorrectionSafetyFraction &&
      std::isfinite(result.metric) && std::isfinite(result.limit) &&
      result.metric > result.limit &&
      std::isfinite(result.unscaled_metric) &&
      result.unscaled_metric <= result.limit &&
      std::isfinite(result.operator_parity_error) &&
      result.operator_parity_error <= result.limit &&
      !result.failure_provenance.valid &&
      same_pressure_certificate(pressure, impl.pressure_correction) &&
      input.intermediate.corrector == 2U &&
      input.intermediate.dependency == pressure.intermediate &&
      input.intermediate.thermophysical_boundary_semantics ==
          pressure.thermophysical_boundary_semantics &&
      input.intermediate.thermophysical_boundary_target ==
          pressure.thermophysical_boundary_target &&
      input.intermediate.thermophysical_boundary_rank_local_binding ==
          pressure.thermophysical_boundary_rank_local_binding &&
      input.intermediate.thermophysical_boundary_collective_lineage ==
          pressure.thermophysical_boundary_collective_lineage &&
      input.intermediate.thermophysical_boundary_rank_local_lineage ==
          pressure.thermophysical_boundary_rank_local_lineage &&
      detail::valid_cell_view(correction, cells, 0U, 1U, 1U) &&
      detail::valid_cell_view(sealed_rhs, cells, 0U, 1U, 0U) &&
      detail::valid_cell_view(input.density_trial, cells, 0U, 1U, 0U) &&
      detail::valid_cell_view(input.density_accepted, cells, 0U, 1U, 0U) &&
      (!bdf2 || detail::valid_cell_view(input.density_previous, cells, 0U,
                                       1U, 0U)) &&
      detail::valid_cell_view(input.drho_dp_h_y, cells, 0U, 1U, 0U) &&
      impl.predecessor_c1.valid &&
      std::isfinite(impl.predecessor_c1.alpha) &&
      impl.predecessor_c1.alpha > 0.0 &&
      impl.predecessor_c1.alpha <= 1.0 &&
      std::isfinite(impl.predecessor_c1.maximum_depletion) &&
      impl.predecessor_c1.maximum_depletion >= 0.0;
  Status local = valid ? Status{}
                       : Status{StatusCode::invalid_plan, kPisoSolve};

  int local_rank = -1;
  int rank_count = 0;
  if (local && !patch_rank(impl.patch, local_rank, rank_count))
    local = {StatusCode::invalid_plan, kPisoSolve};

  bool has_limiting_cell = false;
  Int3 limiting_cell{-1, -1, -1};
  if (local) {
    // z/y/x traversal is the local restriction of the global x-fastest
    // linear order, so the first equality is the deterministic local tie.
    for (std::int32_t iz = 0; iz < cells.z && !has_limiting_cell; ++iz) {
      for (std::int32_t iy = 0; iy < cells.y && !has_limiting_cell; ++iy) {
        for (std::int32_t ix = 0; ix < cells.x; ++ix) {
          const Int3 cell{ix, iy, iz};
          const double rho = input.density_trial.unchecked(cell, 0U);
          const double psi = input.drho_dp_h_y.unchecked(cell, 0U);
          const double delta = correction.unchecked(cell, 0U);
          if (!finite_positive(rho) || !std::isfinite(psi) || psi < 0.0 ||
              !std::isfinite(delta)) {
            local = {StatusCode::numerical_failure, kPisoNumerical};
            break;
          }
          const double psi_delta = psi * delta;
          const double depletion = std::max(0.0, -psi_delta / rho);
          if (!std::isfinite(psi_delta) || !std::isfinite(depletion)) {
            local = {StatusCode::numerical_failure, kPisoNumerical};
            break;
          }
          if (depletion == result.maximum_depletion) {
            limiting_cell = cell;
            has_limiting_cell = true;
            break;
          }
        }
      }
    }
  }

  const double local_owner_token =
      local && has_limiting_cell
          ? static_cast<double>(rank_count - local_rank)
          : 0.0;
  double global_owner_token = 0.0;
  Status status = reductions.checked_max(
      {&local_owner_token, 1U}, {&global_owner_token, 1U}, local);
  if (!status) return status;
  if (global_owner_token < 1.0 ||
      global_owner_token > static_cast<double>(rank_count) ||
      std::trunc(global_owner_token) != global_owner_token) {
    return {StatusCode::invalid_plan, kPisoSolve};
  }
  const int owner_rank =
      rank_count - static_cast<int>(global_owner_token);

  double local_primary[8U]{};
  double local_secondary[4U]{};
  if (local_rank == owner_rank) {
    if (!has_limiting_cell) {
      local = {StatusCode::invalid_plan, kPisoSolve};
    } else {
      const Int3 global_index{impl.patch.begin.x + limiting_cell.x,
                              impl.patch.begin.y + limiting_cell.y,
                              impl.patch.begin.z + limiting_cell.z};
      const double rho =
          input.density_trial.unchecked(limiting_cell, 0U);
      const double psi =
          input.drho_dp_h_y.unchecked(limiting_cell, 0U);
      const double delta = correction.unchecked(limiting_cell, 0U);
      const double depletion = std::max(0.0, -(psi * delta) / rho);
      const double rho_n =
          input.density_accepted.unchecked(limiting_cell, 0U);
      const double rho_nm1 =
          bdf2 ? input.density_previous.unchecked(limiting_cell, 0U) : 0.0;
      const double volume =
          detail::cell_volume(*impl.kernels, limiting_cell);
      const double storage =
          volume * (input.bdf.a0 * rho + input.bdf.a1 * rho_n +
                    input.bdf.a2 * rho_nm1 - detail::mass_source_rate(input.mass_source, limiting_cell));
      const ConstFaceFluxView flux =
          as_const(impl.workspace.phi_h_by_a);
      const double fxm = flux.x.unchecked(limiting_cell);
      const double fxp = flux.x.unchecked(
          {limiting_cell.x + 1, limiting_cell.y, limiting_cell.z});
      const double fym = flux.y.unchecked(limiting_cell);
      const double fyp = flux.y.unchecked(
          {limiting_cell.x, limiting_cell.y + 1, limiting_cell.z});
      const double fzm = flux.z.unchecked(limiting_cell);
      const double fzp = flux.z.unchecked(
          {limiting_cell.x, limiting_cell.y, limiting_cell.z + 1});
      const double flux_divergence =
          (fxp - fxm) + (fyp - fym) + (fzp - fzm);
      const double reconstructed_rhs = -(storage + flux_divergence);
      const double rhs = sealed_rhs.unchecked(limiting_cell, 0U);
      const std::size_t activity_offset =
          static_cast<std::size_t>(limiting_cell.x) +
          static_cast<std::size_t>(cells.x) *
              (static_cast<std::size_t>(limiting_cell.y) +
               static_cast<std::size_t>(cells.y) *
                   static_cast<std::size_t>(limiting_cell.z));
      const double pressure_activity =
          impl.continuity_activity.cells.size == 0U
              ? 1.0
              : static_cast<double>(
                    impl.continuity_activity.cells.data[activity_offset]);
      const bool valid_pressure_activity =
          pressure_activity == 0.0 || pressure_activity == 1.0;
      const double expected_sealed_rhs =
          pressure_activity == 1.0 ? reconstructed_rhs : 0.0;
      const double sealed_contract_mismatch =
          std::abs(expected_sealed_rhs - rhs);
      const double roundoff_scale = std::max(
          {std::abs(storage) + std::abs(fxm) + std::abs(fxp) +
               std::abs(fym) + std::abs(fyp) + std::abs(fzm) +
               std::abs(fzp),
           std::abs(expected_sealed_rhs),
           std::abs(rhs),
           std::numeric_limits<double>::min()});
      const double roundoff_limit =
          64.0 * std::numeric_limits<double>::epsilon() * roundoff_scale;
      if (!std::isfinite(rho) || !std::isfinite(psi) ||
          !std::isfinite(delta) || !std::isfinite(depletion) ||
          !std::isfinite(storage) || !std::isfinite(flux_divergence) ||
          !std::isfinite(reconstructed_rhs) || !std::isfinite(rhs) ||
          !valid_pressure_activity ||
          !std::isfinite(sealed_contract_mismatch) ||
          sealed_contract_mismatch > roundoff_limit) {
        local = {StatusCode::numerical_failure, kPisoNumerical};
      } else {
        local_primary[0U] = static_cast<double>(global_index.x);
        local_primary[1U] = static_cast<double>(global_index.y);
        local_primary[2U] = static_cast<double>(global_index.z);
        local_primary[3U] = rho;
        local_primary[4U] = psi;
        local_primary[5U] = delta;
        local_primary[6U] = depletion;
        local_primary[7U] = storage;
        local_secondary[0U] = flux_divergence;
        local_secondary[1U] = reconstructed_rhs;
        local_secondary[2U] = rhs;
        local_secondary[3U] = pressure_activity;
      }
    }
  }

  double global_primary[8U]{};
  status = reductions.checked_sum({local_primary, 8U}, {global_primary, 8U},
                                  local);
  if (!status) return status;
  double global_secondary[4U]{};
  status = reductions.checked_sum({local_secondary, 4U},
                                  {global_secondary, 4U}, local);
  if (!status) return status;

  const auto coordinate = [](double value, std::int32_t& out) noexcept {
    if (!std::isfinite(value) || value < 0.0 ||
        value > static_cast<double>(std::numeric_limits<std::int32_t>::max()) ||
        std::trunc(value) != value) {
      return false;
    }
    out = static_cast<std::int32_t>(value);
    return true;
  };
  Int3 global_index;
  std::uint64_t global_cell = 0U;
  const Int3 global_cells = impl.geometry->global_cells();
  if (!coordinate(global_primary[0U], global_index.x) ||
      !coordinate(global_primary[1U], global_index.y) ||
      !coordinate(global_primary[2U], global_index.z) ||
      !encode_global_cell(global_index, global_cells, global_cell) ||
      global_primary[6U] != result.maximum_depletion ||
      (global_secondary[3U] != 0.0 && global_secondary[3U] != 1.0)) {
    return {StatusCode::invalid_plan, kPisoSolve};
  }

  LinearConvergenceFailureProvenance provenance;
  provenance.valid = true;
  provenance.global_cell = global_cell;
  provenance.global_index = global_index;
  provenance.owner_rank = owner_rank;
  provenance.pressure_activity =
      static_cast<std::uint8_t>(global_secondary[3U]);
  provenance.predecessor_application_scale = impl.predecessor_c1.alpha;
  provenance.predecessor_maximum_depletion =
      impl.predecessor_c1.maximum_depletion;
  provenance.density = global_primary[3U];
  provenance.psi = global_primary[4U];
  provenance.raw_correction = global_primary[5U];
  provenance.depletion = global_primary[6U];
  provenance.bdf_storage = global_primary[7U];
  provenance.flux_divergence = global_secondary[0U];
  provenance.reconstructed_rhs = global_secondary[1U];
  provenance.sealed_rhs = global_secondary[2U];
  provenance.rhs_absolute_mismatch =
      std::abs(provenance.reconstructed_rhs - provenance.sealed_rhs);
  provenance.rhs_relative_mismatch =
      provenance.rhs_absolute_mismatch /
      std::max({std::abs(provenance.reconstructed_rhs),
                std::abs(provenance.sealed_rhs),
                std::numeric_limits<double>::min()});
  result.failure_provenance = provenance;
  return {};
}

}  // namespace hundun
