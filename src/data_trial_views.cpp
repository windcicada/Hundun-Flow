// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow_trial_detail.hpp"

namespace hundun {

using plan_detail::kProductBinding;
using plan_detail::kProductCommunication;
using plan_detail::product_double_bits;

namespace plan_detail {

std::uint64_t product_double_bits(double value) noexcept {
  std::uint64_t bits = 0U;
  static_assert(sizeof(bits) == sizeof(value));
  std::memcpy(&bits, &value, sizeof(bits));
  return bits;
}

}  // namespace plan_detail

Status ProductDriver::Impl::Trial::history(FieldId field, PrimitiveHistory& out) {
  return const_layers.view(StateRole::trial, field, out.trial) &&
                 const_layers.view(StateRole::accepted_n, field,
                                   out.accepted) &&
                 const_layers.view(StateRole::accepted_n_minus_one, field,
                                   out.previous)
             ? Status{}
             : Status{StatusCode::invalid_plan, kProductBinding};
}

Status ProductDriver::Impl::Trial::runtime_write_view(FieldId field, FieldView& out) {
  Status status = product.layers.revise_runtime(
      FieldLifetime::persistent_workspace, field);
  return status ? product.layers.runtime_view(
                      FieldLifetime::persistent_workspace, field, out)
                : status;
}

Status ProductDriver::Impl::Trial::copy_interior(ConstFieldView source, FieldView target) {
  if (source.interior.x != target.interior.x ||
      source.interior.y != target.interior.y ||
      source.interior.z != target.interior.z ||
      source.components != target.components)
    return Status{StatusCode::invalid_plan, kProductBinding};
  for (std::uint8_t component = 0U; component < source.components;
       ++component)
    for (std::int32_t z = 0; z < cells.z; ++z)
      for (std::int32_t y = 0; y < cells.y; ++y)
        for (std::int32_t x = 0; x < cells.x; ++x)
          target.unchecked({x, y, z}, component) =
              source.unchecked({x, y, z}, component);
  return Status{};
}

bool ProductDriver::Impl::Trial::same_interior_bits(ConstFieldView left, ConstFieldView right) noexcept {
  if (left.interior.x != right.interior.x ||
      left.interior.y != right.interior.y ||
      left.interior.z != right.interior.z ||
      left.components != right.components)
    return false;
  for (std::uint8_t component = 0U; component < left.components;
       ++component)
    for (std::int32_t z = 0; z < cells.z; ++z)
      for (std::int32_t y = 0; y < cells.y; ++y)
        for (std::int32_t x = 0; x < cells.x; ++x)
          if (product_double_bits(
                  left.unchecked({x, y, z}, component)) !=
              product_double_bits(
                  right.unchecked({x, y, z}, component)))
            return false;
  return true;
}

std::uint64_t ProductDriver::Impl::Trial::mix_field_numeric(std::uint64_t hash, ConstFieldView field) noexcept {
  hash = detail::product_mix(hash, field.components);
  for (std::uint8_t component = 0U; component < field.components;
       ++component)
    for (std::int32_t z = 0; z < cells.z; ++z)
      for (std::int32_t y = 0; y < cells.y; ++y)
        for (std::int32_t x = 0; x < cells.x; ++x)
          hash = detail::product_mix(
              hash, product_double_bits(
                        field.unchecked({x, y, z}, component)));
  return hash;
}

std::uint64_t ProductDriver::Impl::Trial::mix_flux_numeric(std::uint64_t hash, ConstFaceFluxView flux) noexcept {
  const std::array<ConstFaceFieldView, 3U> faces{flux.x, flux.y, flux.z};
  for (ConstFaceFieldView face : faces)
    for (std::int32_t z = 0; z < face.extents.z; ++z)
      for (std::int32_t y = 0; y < face.extents.y; ++y)
        for (std::int32_t x = 0; x < face.extents.x; ++x)
          hash = detail::product_mix(
              hash, product_double_bits(face.unchecked({x, y, z})));
  return hash;
}

Status ProductDriver::Impl::Trial::exchange(HaloEngine& halo, StageId stage, std::size_t count, Status prerequisite) {
  if (prerequisite && (count == 0U || count > run.halo_views.size()))
    prerequisite = {StatusCode::invalid_plan, kProductCommunication};
  HaloTicket ticket;
  Status status =
      halo.begin(stage, {run.halo_views.data(), count}, prerequisite, ticket);
  return status ? halo.finish(ticket, {run.halo_views.data(), count}) : status;
}

void ProductDriver::Impl::Trial::zero_field(FieldView field) {
  for (std::uint8_t component = 0U; component < field.components;
       ++component)
    for (std::int32_t z = -field.ghosts.z;
         z < field.interior.z + field.ghosts.z; ++z)
      for (std::int32_t y = -field.ghosts.y;
           y < field.interior.y + field.ghosts.y; ++y)
        for (std::int32_t x = -field.ghosts.x;
             x < field.interior.x + field.ghosts.x; ++x)
          field.unchecked({x, y, z}, component) = 0.0;
}

Status ProductDriver::Impl::Trial::publish_predictor_ghost_authority(HaloEngine& halo, ConstFieldView view, std::uint8_t reach, ThermophysicalGhostAuthority& authority) noexcept {
  if (halo.ghost_revision(view.field) != view.revision ||
      halo.instance_identity() == 0U || reach == 0U ||
      view.ghosts.x < reach || view.ghosts.y < reach ||
      view.ghosts.z < reach) {
    return Status{StatusCode::invalid_plan, kProductCommunication};
  }
  authority = {halo.instance_identity(),
               view.field,
               view.revision,
               view.storage_identity,
               view.revision_domain,
               product.geometry.topology_revision(),
               product.boundary.revision(),
               reach};
  return Status{};
}

FieldView ProductDriver::Impl::Trial::bundle_component(FieldView bundle, std::size_t component, FieldId semantic_field) noexcept {
  FieldView view = bundle;
  view.base += component * bundle.component_stride;
  view.components = 1U;
  view.field = semantic_field;
  return view;
}

}  // namespace hundun
