// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow.hpp"
#include "ibm.hpp"

#include "data_view_interval_detail.hpp"
#include "linsys_equation_detail.hpp"
#include "flow_conservative_energy_detail.hpp"
#include "flow_ibm_scalar_transport_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <utility>

#include "flow_energy_binding_detail.hpp"

namespace hundun {

using energy_detail::double_bits;
using energy_detail::hash_mix;
using energy_detail::kFnvOffset;
using energy_detail::kPressureEnergySchurBinding;
using energy_detail::nonzero_hash;
using energy_detail::same_certificate;
using energy_detail::same_identity;
using energy_detail::same_shape;
using energy_detail::valid_activity;
using energy_detail::valid_component_certificate;

bool PressureEnergySchurBlockAuthority::valid() const noexcept {
  const bool components =
      valid_component_certificate(energy_pressure_,
                                  energy_pressure_.local_shape) &&
      valid_component_certificate(energy_enthalpy_,
                                  energy_pressure_.local_shape) &&
      same_identity(energy_pressure_.identity,
                    energy_enthalpy_.identity) &&
      same_shape(energy_pressure_.local_shape,
                 energy_enthalpy_.local_shape) &&
      collective_fingerprint_ != 0U && rank_local_revision_ != 0U &&
      ((activity_local_fingerprint_ == 0U) ==
       (activity_collective_fingerprint_ == 0U));
  if (!components) return false;
  return scope_ ==
             PressureEnergySchurBlockScope::exact_cartesian_fixed_spatial
             ? activity_local_fingerprint_ == 0U &&
                   activity_collective_fingerprint_ == 0U
         : scope_ == PressureEnergySchurBlockScope::
                         ibm_cartesian_spatial_quasi_newton
             ? activity_local_fingerprint_ != 0U &&
                   activity_collective_fingerprint_ != 0U
         : scope_ == PressureEnergySchurBlockScope::
                         ibm_double_diagonal_quasi_newton
             ? activity_local_fingerprint_ != 0U &&
                   activity_collective_fingerprint_ != 0U
         : scope_ == PressureEnergySchurBlockScope::
                         generic_algebraic_quasi_newton ||
           scope_ == PressureEnergySchurBlockScope::
                         total_energy_spatial_quasi_newton;
}

bool PressureEnergySchurBlockAuthority::matches_operators(
    const LinearOperator* energy_pressure,
    const LinearOperator* energy_enthalpy) const noexcept {
  if (!valid() || energy_pressure == nullptr || energy_enthalpy == nullptr ||
      !same_certificate(energy_pressure_, energy_pressure->certificate()) ||
      !same_certificate(energy_enthalpy_, energy_enthalpy->certificate())) {
    return false;
  }
  if (scope_ ==
      PressureEnergySchurBlockScope::exact_cartesian_fixed_spatial) {
    return energy_pressure == energy_pressure_operator_ &&
           energy_enthalpy == energy_enthalpy_operator_ &&
           static_cast<const PressureEnergyPressureFluxOperator*>(
               energy_pressure_operator_)
               ->exact_pressure_work_current();
  }
  if (scope_ == PressureEnergySchurBlockScope::
                    ibm_cartesian_spatial_quasi_newton ||
      scope_ == PressureEnergySchurBlockScope::
                    total_energy_spatial_quasi_newton ||
      scope_ == PressureEnergySchurBlockScope::
                    ibm_double_diagonal_quasi_newton) {
    return energy_pressure == energy_pressure_operator_ &&
           energy_enthalpy == energy_enthalpy_operator_;
  }
  return energy_pressure_operator_ == nullptr &&
         energy_enthalpy_operator_ == nullptr;
}

Status PressureEnergySchurBlockAuthority::exact_cartesian(
    const PressureEnergyPressureFluxOperator& energy_pressure_operator,
    const PressureEnergyEnthalpyOperator& energy_enthalpy_operator,
    PressureEnergySchurBlockAuthority& out) noexcept {
  const PressureEnergyPressureFluxCertificate& energy_pressure =
      energy_pressure_operator.pressure_flux_certificate();
  const PressureEnergyEnthalpyCertificate& energy_enthalpy =
      energy_enthalpy_operator.enthalpy_certificate();
  const bool valid =
      energy_pressure_operator.exact_pressure_work_current() &&
      energy_pressure.valid() && energy_enthalpy.valid() &&
      !energy_enthalpy.conservative_total_energy &&
      energy_pressure.pressure_work_scope ==
          PressureEnergyPressureWorkScope::exact_cartesian &&
      energy_pressure.full_cartesian_pressure_work &&
      !energy_pressure.flux_only_quasi_newton &&
      energy_pressure.activity_local_fingerprint == 0U &&
      energy_pressure.activity_collective_fingerprint == 0U &&
      energy_pressure.inactive_cells == 0U &&
      energy_enthalpy.activity_local_fingerprint == 0U &&
      energy_enthalpy.activity_collective_fingerprint == 0U &&
      energy_enthalpy.inactive_cells == 0U &&
      energy_enthalpy.exact_cartesian_spatial_response &&
      energy_enthalpy.exact_temperature_space_conduction &&
      !energy_enthalpy.ibm_spatial_derivative &&
      same_identity(energy_pressure.linear.identity,
                    energy_enthalpy.linear.identity) &&
      same_shape(energy_pressure.linear.local_shape,
                 energy_enthalpy.linear.local_shape);
  if (!valid) {
    return {StatusCode::invalid_plan, kPressureEnergySchurBinding};
  }
  PressureEnergySchurBlockAuthority candidate;
  candidate.scope_ =
      PressureEnergySchurBlockScope::exact_cartesian_fixed_spatial;
  candidate.energy_pressure_operator_ = &energy_pressure_operator;
  candidate.energy_enthalpy_operator_ = &energy_enthalpy_operator;
  candidate.energy_pressure_ = energy_pressure.linear;
  candidate.energy_enthalpy_ = energy_enthalpy.linear;
  std::uint64_t collective =
      hash_mix(kFnvOffset, UINT64_C(0x657863617274626c));
  collective = hash_mix(collective,
                        energy_pressure.linear.collective_fingerprint);
  collective = hash_mix(collective,
                        energy_enthalpy.linear.collective_fingerprint);
  collective = hash_mix(collective,
                        energy_pressure.pressure_work_linearization != 0U);
  candidate.collective_fingerprint_ = nonzero_hash(collective);
  std::uint64_t local = hash_mix(candidate.collective_fingerprint_,
                                 energy_pressure.binding_revision);
  local = hash_mix(local, energy_enthalpy.binding_revision);
  local = hash_mix(local, energy_pressure.pressure_work_linearization);
  candidate.rank_local_revision_ = nonzero_hash(local);
  if (!candidate.valid()) {
    return {StatusCode::invalid_plan, kPressureEnergySchurBinding};
  }
  out = candidate;
  return {};
}

Status PressureEnergySchurBlockAuthority::
    ibm_cartesian_spatial_quasi_newton(
        const PressureEnergyPressureFluxOperator& energy_pressure_operator,
        const PressureEnergyEnthalpyOperator& energy_enthalpy_operator,
        PressureEnergySchurBlockAuthority& out) noexcept {
  return spatial_quasi_newton(energy_pressure_operator,
                              energy_enthalpy_operator, false, out);
}

Status PressureEnergySchurBlockAuthority::total_energy_spatial_quasi_newton(
    const PressureEnergyPressureFluxOperator& energy_pressure_operator,
    const PressureEnergyEnthalpyOperator& energy_enthalpy_operator,
    PressureEnergySchurBlockAuthority& out) noexcept {
  return spatial_quasi_newton(energy_pressure_operator,
                              energy_enthalpy_operator, true, out);
}

Status PressureEnergySchurBlockAuthority::spatial_quasi_newton(
    const PressureEnergyPressureFluxOperator& energy_pressure_operator,
    const PressureEnergyEnthalpyOperator& energy_enthalpy_operator,
    bool total_energy, PressureEnergySchurBlockAuthority& out) noexcept {
  const PressureEnergyPressureFluxCertificate& energy_pressure =
      energy_pressure_operator.pressure_flux_certificate();
  const PressureEnergyEnthalpyCertificate& energy_enthalpy =
      energy_enthalpy_operator.enthalpy_certificate();
  const bool valid =
      energy_pressure.valid() && energy_enthalpy.valid() &&
      energy_enthalpy.conservative_total_energy == total_energy &&
      energy_pressure.pressure_work_scope ==
          PressureEnergyPressureWorkScope::flux_only_quasi_newton &&
      energy_pressure.pressure_work_linearization == 0U &&
      !energy_pressure.full_cartesian_pressure_work &&
      energy_pressure.flux_only_quasi_newton &&
      (total_energy || (energy_pressure.activity_local_fingerprint != 0U &&
                       energy_pressure.activity_collective_fingerprint != 0U)) &&
      energy_pressure.activity_local_fingerprint ==
          energy_enthalpy.activity_local_fingerprint &&
      energy_pressure.activity_collective_fingerprint ==
          energy_enthalpy.activity_collective_fingerprint &&
      energy_pressure.active_cells == energy_enthalpy.active_cells &&
      energy_pressure.inactive_cells == energy_enthalpy.inactive_cells &&
      energy_enthalpy.exact_cartesian_spatial_response &&
      energy_enthalpy.exact_temperature_space_conduction &&
      !energy_enthalpy.ibm_spatial_derivative &&
      energy_enthalpy.inactive_rows_identity &&
      energy_enthalpy.inactive_interfaces_zero &&
      same_identity(energy_pressure.linear.identity,
                    energy_enthalpy.linear.identity) &&
      same_shape(energy_pressure.linear.local_shape,
                 energy_enthalpy.linear.local_shape);
  if (!valid) {
    return {StatusCode::invalid_plan, kPressureEnergySchurBinding};
  }
  PressureEnergySchurBlockAuthority candidate;
  candidate.scope_ = total_energy ?
      PressureEnergySchurBlockScope::total_energy_spatial_quasi_newton :
      PressureEnergySchurBlockScope::ibm_cartesian_spatial_quasi_newton;
  candidate.energy_pressure_operator_ = &energy_pressure_operator;
  candidate.energy_enthalpy_operator_ = &energy_enthalpy_operator;
  candidate.energy_pressure_ = energy_pressure.linear;
  candidate.energy_enthalpy_ = energy_enthalpy.linear;
  candidate.activity_local_fingerprint_ =
      energy_pressure.activity_local_fingerprint;
  candidate.activity_collective_fingerprint_ =
      energy_pressure.activity_collective_fingerprint;
  std::uint64_t collective =
      hash_mix(kFnvOffset, UINT64_C(0x69626d737061746c));
  collective = hash_mix(collective, static_cast<std::uint8_t>(candidate.scope_));
  collective = hash_mix(collective,
                        energy_pressure.linear.collective_fingerprint);
  collective = hash_mix(collective,
                        energy_enthalpy.linear.collective_fingerprint);
  collective = hash_mix(collective,
                        candidate.activity_collective_fingerprint_);
  collective = hash_mix(collective,
                        energy_pressure.flux_only_quasi_newton);
  collective = hash_mix(collective,
                        energy_enthalpy.exact_cartesian_spatial_response);
  collective = hash_mix(collective,
                        energy_enthalpy.ibm_spatial_derivative);
  candidate.collective_fingerprint_ = nonzero_hash(collective);
  std::uint64_t local = hash_mix(candidate.collective_fingerprint_,
                                 energy_pressure.binding_revision);
  local = hash_mix(local, energy_enthalpy.binding_revision);
  local = hash_mix(local, candidate.activity_local_fingerprint_);
  candidate.rank_local_revision_ = nonzero_hash(local);
  if (!candidate.valid()) {
    return {StatusCode::invalid_plan, kPressureEnergySchurBinding};
  }
  out = candidate;
  return {};
}

Status PressureEnergySchurBlockAuthority::ibm_double_diagonal(
    const PressureEnergyDiagonalOperator& energy_pressure_operator,
    const PressureEnergyDiagonalOperator& energy_enthalpy_operator,
    PressureEnergySchurBlockAuthority& out) noexcept {
  const PressureEnergyDiagonalCertificate& energy_pressure =
      energy_pressure_operator.diagonal_certificate();
  const PressureEnergyDiagonalCertificate& energy_enthalpy =
      energy_enthalpy_operator.diagonal_certificate();
  const bool valid =
      energy_pressure.valid() && energy_enthalpy.valid() &&
      energy_pressure.inactive_diagonal == 0.0 &&
      energy_enthalpy.inactive_diagonal == 1.0 &&
      energy_pressure.activity_local_fingerprint != 0U &&
      energy_pressure.activity_collective_fingerprint != 0U &&
      energy_pressure.activity_local_fingerprint ==
          energy_enthalpy.activity_local_fingerprint &&
      energy_pressure.activity_collective_fingerprint ==
          energy_enthalpy.activity_collective_fingerprint &&
      energy_pressure.active_cells == energy_enthalpy.active_cells &&
      energy_pressure.inactive_cells == energy_enthalpy.inactive_cells &&
      same_identity(energy_pressure.linear.identity,
                    energy_enthalpy.linear.identity) &&
      same_shape(energy_pressure.linear.local_shape,
                 energy_enthalpy.linear.local_shape);
  if (!valid) {
    return {StatusCode::invalid_plan, kPressureEnergySchurBinding};
  }
  PressureEnergySchurBlockAuthority candidate;
  candidate.scope_ =
      PressureEnergySchurBlockScope::ibm_double_diagonal_quasi_newton;
  candidate.energy_pressure_operator_ = &energy_pressure_operator;
  candidate.energy_enthalpy_operator_ = &energy_enthalpy_operator;
  candidate.energy_pressure_ = energy_pressure.linear;
  candidate.energy_enthalpy_ = energy_enthalpy.linear;
  candidate.activity_local_fingerprint_ =
      energy_pressure.activity_local_fingerprint;
  candidate.activity_collective_fingerprint_ =
      energy_pressure.activity_collective_fingerprint;
  std::uint64_t collective =
      hash_mix(kFnvOffset, UINT64_C(0x69626d6464696167));
  collective = hash_mix(collective,
                        energy_pressure.linear.collective_fingerprint);
  collective = hash_mix(collective,
                        energy_enthalpy.linear.collective_fingerprint);
  collective = hash_mix(collective,
                        candidate.activity_collective_fingerprint_);
  collective = hash_mix(collective,
                        double_bits(energy_pressure.inactive_diagonal));
  collective = hash_mix(collective,
                        double_bits(energy_enthalpy.inactive_diagonal));
  candidate.collective_fingerprint_ = nonzero_hash(collective);
  std::uint64_t local = hash_mix(candidate.collective_fingerprint_,
                                 energy_pressure.diagonal_revision);
  local = hash_mix(local, energy_enthalpy.diagonal_revision);
  local = hash_mix(local, candidate.activity_local_fingerprint_);
  candidate.rank_local_revision_ = nonzero_hash(local);
  if (!candidate.valid()) {
    return {StatusCode::invalid_plan, kPressureEnergySchurBinding};
  }
  out = candidate;
  return {};
}

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
Status PressureEnergySchurBlockAuthority::
    generic_algebraic_quasi_newton_for_test(
        LinearOperatorCertificate energy_pressure,
        LinearOperatorCertificate energy_enthalpy,
        PressureEnergyCellActivity activity,
        PressureEnergySchurBlockAuthority& out) noexcept {
  if (!valid_component_certificate(energy_pressure,
                                   energy_pressure.local_shape) ||
      !valid_component_certificate(energy_enthalpy,
                                   energy_pressure.local_shape) ||
      !same_identity(energy_pressure.identity, energy_enthalpy.identity) ||
      !same_shape(energy_pressure.local_shape,
                  energy_enthalpy.local_shape) ||
      !valid_activity(activity, energy_pressure.local_shape)) {
    return {StatusCode::invalid_plan, kPressureEnergySchurBinding};
  }
  PressureEnergySchurBlockAuthority candidate;
  candidate.scope_ =
      PressureEnergySchurBlockScope::generic_algebraic_quasi_newton;
  candidate.energy_pressure_ = energy_pressure;
  candidate.energy_enthalpy_ = energy_enthalpy;
  candidate.activity_local_fingerprint_ = activity.local_fingerprint;
  candidate.activity_collective_fingerprint_ =
      activity.collective_fingerprint;
  std::uint64_t collective =
      hash_mix(kFnvOffset, UINT64_C(0x7465737467656e71));
  collective = hash_mix(collective,
                        energy_pressure.collective_fingerprint);
  collective = hash_mix(collective,
                        energy_enthalpy.collective_fingerprint);
  collective = hash_mix(collective,
                        activity.collective_fingerprint);
  candidate.collective_fingerprint_ = nonzero_hash(collective);
  std::uint64_t local = hash_mix(candidate.collective_fingerprint_,
                                 energy_pressure.identity.numeric);
  local = hash_mix(local, energy_enthalpy.identity.numeric);
  local = hash_mix(local, activity.local_fingerprint);
  candidate.rank_local_revision_ = nonzero_hash(local);
  if (!candidate.valid()) {
    return {StatusCode::invalid_plan, kPressureEnergySchurBinding};
  }
  out = candidate;
  return {};
}
#endif

}  // namespace hundun
