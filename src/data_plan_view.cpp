// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "data_driver_detail.hpp"

namespace hundun {

CompiledCasePlan::~CompiledCasePlan() noexcept { release(); }

CompiledCasePlan::CompiledCasePlan(CompiledCasePlan&& other) noexcept
    : implementation_(std::exchange(other.implementation_, nullptr)) {}

CompiledCasePlan& CompiledCasePlan::operator=(CompiledCasePlan&& other) noexcept {
  if (this != &other) {
    release();
    implementation_ = std::exchange(other.implementation_, nullptr);
  }
  return *this;
}

void CompiledCasePlan::release() noexcept {
  delete std::exchange(implementation_, nullptr);
}

PlanFingerprint CompiledCasePlan::fingerprint() const noexcept {
  return implementation_ == nullptr ? 0U : implementation_->fingerprint;
}

PlanSummary CompiledCasePlan::summary() const noexcept {
  return implementation_ == nullptr ? PlanSummary{} : implementation_->summary;
}

Span<const ProductFreezePhase> CompiledCasePlan::freeze_order() const noexcept {
  return implementation_ == nullptr
             ? Span<const ProductFreezePhase>{}
             : Span<const ProductFreezePhase>{implementation_->phases.data(),
                                              implementation_->phases.size()};
}

Span<const std::int32_t> CompiledCasePlan::inlet_patch_indices(
    unsigned face) const noexcept {
  if (!implementation_ || face >= 6U) return {};
  const auto& indices = implementation_->patch_inlets.face_patch[face];
  return {indices.data(), indices.size()};
}

const FieldSchema* CompiledCasePlan::field_schema() const noexcept {
  return implementation_ == nullptr ? nullptr : &implementation_->schema;
}

const ArenaLayout* CompiledCasePlan::arena_layout() const noexcept {
  return implementation_ == nullptr ? nullptr : &implementation_->layout;
}

const FrozenExecutionGraph* CompiledCasePlan::execution_graph() const noexcept {
  return implementation_ == nullptr ? nullptr : &implementation_->graph;
}

const IoServicePlan* CompiledCasePlan::io_services() const noexcept {
  return implementation_ == nullptr ? nullptr : &implementation_->io;
}

const ContributionPlan* CompiledCasePlan::contribution_plan() const noexcept {
  return implementation_ == nullptr ? nullptr
                                    : implementation_->contributions.plan();
}

const CpuExecutionPlan* CompiledCasePlan::cpu_execution_plan() const noexcept {
  return implementation_ == nullptr ? nullptr : &implementation_->cpu;
}

PlanFingerprint CompiledCasePlan::cpu_plan_fingerprint() const noexcept {
  return implementation_ == nullptr ? 0U : implementation_->cpu_fingerprint;
}

PlanFingerprint CompiledCasePlan::stl_fingerprint() const noexcept {
  return implementation_ == nullptr ? 0U : implementation_->stl_fingerprint;
}

std::uintptr_t CompiledCasePlan::state_storage_address() const noexcept {
  return implementation_ == nullptr ? 0U : implementation_->state_address;
}

std::uintptr_t CompiledCasePlan::krylov_storage_address() const noexcept {
  return implementation_ == nullptr
             ? 0U
             : implementation_->krylov_workspace.vector_storage_address();
}

std::uintptr_t CompiledCasePlan::mg_storage_address() const noexcept {
  return implementation_ == nullptr
             ? 0U
             : implementation_->mg_workspace.storage_address();
}

}  // namespace hundun
