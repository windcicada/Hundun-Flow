// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "data_driver_detail.hpp"

namespace hundun {

using plan_detail::kProductAllocation;
using plan_detail::kProductInput;
using plan_detail::product_collective_status;

Status ProductCompiler::compile_chemistry_restart(MPI_Comm communicator,
    const ValidatedModel& source, const std::filesystem::path& source_root,
    const ValidatedModel& target, const std::filesystem::path& target_root,
    CompiledCasePlan& out) noexcept try {
  auto status=CaseCompiler::validate_chemistry_refinement(communicator,
      source_root,source,target_root,target);
  if (!status) return status;
  CompiledCasePlan previous,candidate;
  status=compile(communicator,source,source_root,previous);
  if (!status) return status;
  const auto source_plan=previous.fingerprint();
  const auto source_schema=previous.implementation_->schema_fingerprint;
  const auto source_geometry=previous.implementation_->geometry.fingerprint();
  // Retain the source identities, then release its mesh-sized workspaces
  // before allocating the target plan on production grids.
  previous=CompiledCasePlan{};
  status=compile(communicator,target,target_root,candidate);
  if (!status) return status;
  auto& to=*candidate.implementation_;
  status=product_collective_status(communicator,
      out.implementation_==nullptr && source_schema==to.schema_fingerprint &&
      source_geometry==to.geometry.fingerprint()
          ? Status{} : Status{StatusCode::invalid_plan,kProductInput});
  if (!status) return status;
  to.chemistry_source_plan=source_plan;
  out=std::move(candidate);
  return {};
} catch (const std::bad_alloc&) {
  return {StatusCode::allocation_failure,kProductAllocation};
} catch (...) {
  return {StatusCode::invalid_plan,kProductInput};
}

Status ProductCompiler::compile_transport_restart(MPI_Comm communicator,
    const ValidatedModel& source, const std::filesystem::path& source_root,
    const ValidatedModel& target, const std::filesystem::path& target_root,
    CompiledCasePlan& out) noexcept try {
  auto status = CaseCompiler::validate_transport_change(
      communicator, source_root, source, target_root, target);
  if (!status) return status;
  CompiledCasePlan source_plan, candidate;
  status = compile(communicator, source, source_root, source_plan);
  if (status) status = compile(communicator, target, target_root, candidate);
  if (!status) return status;
  auto &from = *source_plan.implementation_;
  auto &to = *candidate.implementation_;
  const bool solver_change = source.solver.pressure.algorithm != target.solver.pressure.algorithm;
  bool schema_matches = from.schema_fingerprint == to.schema_fingerprint;
  if (!schema_matches && solver_change && from.schema.size() == to.schema.size()) {
    schema_matches = true;
    for (std::size_t i=0; i<from.schema.size(); ++i) {
      const auto& a = from.schema[i];
      const auto& b = to.schema[i];
      const bool krylov_capacity = a.id == from.fields.krylov_vectors &&
          b.id == to.fields.krylov_vectors && a.stable_name == "krylov_vectors";
      schema_matches &= a.id == b.id && a.stable_name == b.stable_name &&
          a.ghost_width == b.ghost_width && (a.components == b.components || krylov_capacity);
    }
  }
  status = product_collective_status(communicator,
      out.implementation_ == nullptr && schema_matches &&
      from.geometry.fingerprint() == to.geometry.fingerprint() &&
      (solver_change || to.unity_lewis_enthalpy)
          ? Status{} : Status{StatusCode::invalid_plan,kProductInput});
  if (!status) return status;
  to.transport_source_plan = source_plan.fingerprint();
  to.transport_source_schema = from.schema_fingerprint;
  // Transport migration rebuilds method history explicitly. Bind each known
  // source revision to the validated source model, including its physics flags.
  constexpr std::array<detail::ColdHistoryRevision, 4> revisions{{
      detail::ColdHistoryRevision::quadratic_pressure,
      detail::ColdHistoryRevision::fluid_pressure,
      detail::ColdHistoryRevision::mach_tvd,
      detail::ColdHistoryRevision::pressure_coupled}};
  for (std::size_t i = 0; i < revisions.size(); ++i)
    to.transport_source_histories[i] = detail::product_method_history_signature(
        from.time.spec().scheme, !from.fields.scalars.empty(), from.reaction.enabled(),
        from.esf.enabled(), from.esf.tcr_history.enabled(), from.spray.enabled(),
        !from.patch_inlets.patches.empty(), from.unity_lewis_enthalpy, revisions[i], from.time.spec().convective_cfl_definition, from.reference_outer_iterations);
  to.transport_source_histories.back() = detail::product_method_history_signature(
      from.time.spec().scheme, !from.fields.scalars.empty(), from.reaction.enabled(),
      from.esf.enabled(), from.esf.tcr_history.enabled(), from.spray.enabled(),
      !from.patch_inlets.patches.empty(), from.unity_lewis_enthalpy,
      detail::ColdHistoryRevision::pressure_coupled, from.time.spec().convective_cfl_definition,
      from.reference_outer_iterations, from.midpoint_enthalpy,
      from.summary.passive_workspace_bytes != 0U, from.esf_history_mode);
  out = std::move(candidate);
  return {};
} catch (const std::bad_alloc&) {
  return {StatusCode::allocation_failure, kProductAllocation};
} catch (...) {
  return {StatusCode::invalid_plan, kProductInput};
}

Status ProductDriver::restart_expected(
    RestartExpected& out, RestartStorageCompatibility compatibility,
    RestartHistoryPolicy history_policy) noexcept {
  if (implementation_ == nullptr || implementation_->initialized ||
      (history_policy != RestartHistoryPolicy::require_compatible &&
       history_policy != RestartHistoryPolicy::rebuild_method_history &&
       history_policy != RestartHistoryPolicy::refine_chemistry) ||
      (history_policy != RestartHistoryPolicy::require_compatible &&
       compatibility != RestartStorageCompatibility::strict) ||
      (compatibility != RestartStorageCompatibility::strict &&
       compatibility != RestartStorageCompatibility::mg_bundle_ghost_v1))
    return {StatusCode::invalid_plan, kProductInput};
  const ProductDriver::Impl& runtime = *implementation_;
  const CompiledCasePlan::Impl& product = *runtime.plan.implementation_;
  out = {product.geometry.global_cells(),
         product.patch,
         runtime.plan.fingerprint(),
         product.schema_fingerprint,
         product.geometry.fingerprint(),
         {runtime.restart_expected_fields.data(),
          runtime.restart_expected_fields.size()},
         {runtime.restart_expected_rate_fields.data(),
          runtime.restart_expected_rate_fields.size()}};
  if (compatibility == RestartStorageCompatibility::mg_bundle_ghost_v1) {
    out.compatible_storage_plan = product.legacy_mg_fingerprint;
    out.compatible_storage_schema = product.legacy_mg_schema_fingerprint;
  }
  out.method_history_signature = detail::product_method_history_signature(
      product.time.spec().scheme, !product.fields.scalars.empty(),
      product.reaction.enabled(),
      product.esf.enabled(), product.esf.tcr_history.enabled(),
      product.spray.enabled(), !product.patch_inlets.patches.empty(),
      product.time.spec().scheme == TimeScheme::cn_be && product.unity_lewis_enthalpy,
      detail::ColdHistoryRevision::pressure_coupled,
      product.time.spec().convective_cfl_definition, product.reference_outer_iterations,
      product.midpoint_enthalpy, product.summary.passive_workspace_bytes != 0U,
      product.esf_history_mode);
  if (history_policy == RestartHistoryPolicy::rebuild_method_history) {
    out.compatible_method_schema = product.transport_source_schema;
    out.compatible_method_plan = product.transport_source_plan != 0U
        ? product.transport_source_plan
        : product.time.spec().scheme == TimeScheme::cn_be
            ? product.legacy_time_fingerprint : product.legacy_afc_v3_fingerprint;
  }
  if (history_policy == RestartHistoryPolicy::refine_chemistry) {
    if (!product.chemistry_source_plan) return {StatusCode::invalid_plan,kProductInput};
    out.compatible_method_plan=product.chemistry_source_plan;
    out.compatible_method_schema=product.schema_fingerprint;
  }
  const auto records = product.spray.enabled()
                           ? product.spray.history.snapshot()
                           : product.esf.tcr_history.snapshot();
  out.cell_record_identity = records.identity;
  out.cell_record_bytes = records.record_bytes;
  return {};
}

}  // namespace hundun
