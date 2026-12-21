// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "thermo_predict_detail.hpp"

namespace hundun {

using namespace prediction;

Status ThermophysicalPredictorPlan::predict_high_local(
    const ThermophysicalPredictorInput& input,
    ThermophysicalPredictorOutput output,
    const IbmEquationInterfacePlan* immersed_interface,
    ThermophysicalPredictorCertificate& certificate,
    ThermophysicalPredictorFailure& failure) const noexcept {
  if (input.cell_activity.size != 0U &&
      (input.cell_activity.data == nullptr || input.cell_activity.size !=
          std::size_t(cells_.x) * cells_.y * cells_.z))
    return {StatusCode::invalid_plan, kPredictorPlan};
  for (std::size_t i = 0U; i < input.cell_activity.size; ++i)
    if (input.cell_activity.data[i] > 1U)
      return {StatusCode::invalid_plan, kPredictorPlan};
  if (input.passive_intervals.size != 0U &&
      (input.passive_intervals.size != passive_scalars_.size() ||
       input.passive_intervals.data == nullptr))
    return {StatusCode::invalid_plan, kPredictorPlan};
  for (std::size_t i=0U; i<input.passive_intervals.size; ++i)
    if (!std::isfinite(input.passive_intervals.data[i].lower) ||
        !std::isfinite(input.passive_intervals.data[i].upper) ||
        input.passive_intervals.data[i].lower > input.passive_intervals.data[i].upper)
      return {StatusCode::invalid_plan, kPredictorPlan};
  double extrapolate_accepted = 0.0;
  double extrapolate_previous = 0.0;
  const bool second_order = input.bdf.order == 2U;
  if (!detail::valid_mass_source(input.mass_source, mass_source_identity_, input.time, cells_) ||
      kernels_ == nullptr || fingerprint_ == 0U || input.time == 0U ||
      input.geometry != geometry_revision_ ||
      input.boundary != boundary_revision_ ||
      input.transport != transport_fingerprint_ ||
      !bdf_matches_dt(input.dt, input.bdf, extrapolate_accepted,
                      extrapolate_previous) ||
      input.species_accepted.size != species_.size() ||
      input.species_previous.size != species_.size() ||
      output.independent_species.size != species_.size() ||
      input.species_nonadvective_rhs.size != species_.size() ||
      input.passive_scalars_accepted.size != passive_scalars_.size() ||
      input.passive_scalars_previous.size != passive_scalars_.size() ||
      output.passive_scalars.size != passive_scalars_.size() ||
      input.passive_scalar_nonadvective_rhs.size !=
          passive_scalars_.size() ||
      (species_.size() != 0U &&
       (input.species_accepted.data == nullptr ||
        input.species_previous.data == nullptr ||
        output.independent_species.data == nullptr ||
        input.species_nonadvective_rhs.data == nullptr)) ||
      (passive_scalars_.size() != 0U &&
       (input.passive_scalars_accepted.data == nullptr ||
        input.passive_scalars_previous.data == nullptr ||
        output.passive_scalars.data == nullptr ||
        input.passive_scalar_nonadvective_rhs.data == nullptr)) ||
      input.density_accepted.field != density_ ||
      (second_order && input.density_previous.field != density_) ||
      input.enthalpy_accepted.field != enthalpy_ ||
      (second_order && input.enthalpy_previous.field != enthalpy_) ||
      output.enthalpy.field != enthalpy_ ||
      !detail::valid_cell_view(input.density_accepted, cells_, 0U, 1U, 0U) ||
      (second_order
           ? !detail::valid_cell_view(input.density_previous, cells_, 0U, 1U,
                                      0U)
           : !empty_field(input.density_previous)) ||
      !detail::valid_cell_view(input.enthalpy_accepted, cells_, 0U, 1U,
                               enthalpy_reach_) ||
      (second_order
           ? !detail::valid_cell_view(input.enthalpy_previous, cells_, 0U, 1U,
                                      enthalpy_reach_)
           : !empty_field(input.enthalpy_previous)) ||
      !detail::valid_cell_view(output.enthalpy, cells_, 0U, 1U) ||
      !detail::valid_cell_view(output.density_workspace, cells_, 0U, 1U) ||
      !detail::valid_cell_view(output.accepted_advection_workspace, cells_,
                               0U, 1U) ||
      !detail::valid_cell_view(output.previous_advection_workspace, cells_,
                               0U, 1U) ||
      !detail::valid_flux_view(output.paired_mass_flux, cells_) ||
      output.paired_mass_flux.revision == 0U ||
      output.paired_mass_flux.certificate.valid() ||
      !valid_flux(input.mass_flux_accepted, cells_) ||
      (second_order &&
       (!valid_flux(input.mass_flux_previous, cells_) ||
        input.mass_flux_previous.certificate.authority() !=
            input.mass_flux_accepted.certificate.authority() ||
        input.mass_flux_previous.certificate.storage() !=
            input.mass_flux_accepted.certificate.storage() ||
        input.mass_flux_previous.certificate.revision_domain() !=
            input.mass_flux_accepted.certificate.revision_domain() ||
        input.mass_flux_previous.revision ==
            input.mass_flux_accepted.revision)) ||
      !valid_rate(input.enthalpy_nonadvective_rhs.current, cells_, false) ||
      (mass_source_identity_ == 0U && !empty_field(input.enthalpy_nonadvective_rhs.current)) ||
      !valid_rate(input.enthalpy_nonadvective_rhs.accepted, cells_, false) ||
      (second_order
           ? !valid_rate(input.enthalpy_nonadvective_rhs.previous, cells_,
                         false)
           : !empty_field(input.enthalpy_nonadvective_rhs.previous))) {
    mark_failure(
        failure,
        ThermophysicalPredictorFailureReason::high_input_preflight,
        ThermophysicalPredictorFailureField::none, UINT32_MAX,
        ThermophysicalAdmissibilityConstraint::none, -1, {-1, -1, -1}, 0U,
        false, false, false);
    return {StatusCode::invalid_plan, kPredictorPlan};
  }

  if (input.mixture_transport) {
    if (second_order || input.implicit_scalar_seed ||
        input.mixture_transport->linearization != input.time ||
        input.mixture_transport->face_flux != input.mass_flux_accepted.revision ||
        !detail::valid_cell_view(input.mixture_mass_diffusivity,cells_,0U,1U,1U))
      return {StatusCode::invalid_plan,kPredictorPlan};
  } else if (!empty_field(input.mixture_mass_diffusivity)) {
    return {StatusCode::invalid_plan,kPredictorPlan};
  }
  const auto &post = input.post_source_transport;
  const bool source_first = post.source_identity != 0U;
  if (source_first) {
    if (second_order || post.source_identity != mass_source_identity_ ||
        post.time != input.time || post.species.size != species_.size() ||
        post.passive_scalars.size != passive_scalars_.size() ||
        post.species_ghosts.size != species_.size() ||
        post.passive_ghosts.size != passive_scalars_.size() ||
        (post.species.size &&
         (!post.species.data || !post.species_ghosts.data)) ||
        (post.passive_scalars.size &&
         (!post.passive_scalars.data || !post.passive_ghosts.data)))
      return {StatusCode::invalid_plan, kPredictorPlan};
    const auto valid_transport =
        [&](ConstFieldView view, ThermophysicalGhostAuthority ghosts,
            FieldId field, std::uint8_t reach) noexcept {
          return view.field == field &&
                 detail::valid_cell_view(view, cells_, 0U, 1U, reach) &&
                 ghost_authority_matches(ghosts, view, input.geometry,
                                         input.boundary, reach) &&
                 ghosts.exchange_plan == post.enthalpy_ghosts.exchange_plan;
        };
    if (!valid_transport(post.enthalpy, post.enthalpy_ghosts, enthalpy_,
                         enthalpy_reach_))
      return {StatusCode::invalid_plan, kPredictorPlan};
    for (std::size_t i = 0; i < post.species.size; ++i)
      if (!valid_transport(post.species.data[i], post.species_ghosts.data[i],
                           species_[i], species_reach_))
        return {StatusCode::invalid_plan, kPredictorPlan};
    for (std::size_t i = 0; i < post.passive_scalars.size; ++i)
      if (!valid_transport(post.passive_scalars.data[i],
                           post.passive_ghosts.data[i], passive_scalars_[i],
                           passive_scalar_reach_))
        return {StatusCode::invalid_plan, kPredictorPlan};
  } else if (post.time != 0U || !empty_field(post.enthalpy) ||
             post.species.size || post.passive_scalars.size ||
             post.enthalpy_ghosts.valid() || post.species_ghosts.size ||
             post.passive_ghosts.size) {
    return {StatusCode::invalid_plan, kPredictorPlan};
  }
  if(mixture_enthalpy_!=nullptr &&
      (!detail::MixtureEnthalpyConvection::valid_temperature(*mixture_enthalpy_,input.temperature_accepted) ||
       (second_order && !detail::MixtureEnthalpyConvection::valid_temperature(*mixture_enthalpy_,input.temperature_previous)) ||
       !detail::finite_face_neighbour_slabs(input.temperature_accepted,{{0,0,0},cells_},0U,1U) ||
       (second_order && !detail::finite_face_neighbour_slabs(input.temperature_previous,{{0,0,0},cells_},0U,1U))))
    return {StatusCode::invalid_plan,kPredictorPlan};

  for (std::size_t i = 0U; i < species_.size(); ++i) {
    const PredictorRateHistory rate =
        input.species_nonadvective_rhs.data[i];
    if (input.species_accepted.data[i].field != species_[i] ||
        (second_order &&
         input.species_previous.data[i].field != species_[i]) ||
        output.independent_species.data[i].field != species_[i] ||
        !detail::valid_cell_view(input.species_accepted.data[i], cells_, 0U,
                                 1U, species_reach_) ||
        (second_order
             ? !detail::valid_cell_view(input.species_previous.data[i],
                                        cells_, 0U, 1U, species_reach_)
             : !empty_field(input.species_previous.data[i])) ||
        !detail::valid_cell_view(output.independent_species.data[i], cells_,
                                 0U, 1U) ||
        !valid_rate(rate.current, cells_, false) ||
        (mass_source_identity_ == 0U && !empty_field(rate.current)) ||
        !valid_rate(rate.accepted, cells_, false) ||
        (second_order ? !valid_rate(rate.previous, cells_, false)
                      : !empty_field(rate.previous))) {
      mark_failure(
          failure,
          ThermophysicalPredictorFailureReason::high_input_preflight,
          ThermophysicalPredictorFailureField::independent_species,
          static_cast<std::uint32_t>(i),
          ThermophysicalAdmissibilityConstraint::none, -1, {-1, -1, -1}, 0U,
          false, false, false);
      return {StatusCode::invalid_plan, kPredictorPlan};
    }
  }
  for (std::size_t i = 0U; i < passive_scalars_.size(); ++i) {
    const PredictorRateHistory rate =
        input.passive_scalar_nonadvective_rhs.data[i];
    if (input.passive_scalars_accepted.data[i].field !=
            passive_scalars_[i] ||
        (second_order &&
         input.passive_scalars_previous.data[i].field !=
             passive_scalars_[i]) ||
        output.passive_scalars.data[i].field != passive_scalars_[i] ||
        !detail::valid_cell_view(input.passive_scalars_accepted.data[i],
                                 cells_, 0U, 1U,
                                 passive_scalar_reach_) ||
        (second_order
             ? !detail::valid_cell_view(
                   input.passive_scalars_previous.data[i], cells_, 0U, 1U,
                   passive_scalar_reach_)
             : !empty_field(input.passive_scalars_previous.data[i])) ||
        !detail::valid_cell_view(output.passive_scalars.data[i], cells_, 0U,
                                 1U) ||
        !valid_rate(rate.current, cells_, false) ||
        (mass_source_identity_ == 0U && !empty_field(rate.current)) ||
        !valid_rate(rate.accepted, cells_, false) ||
        (second_order ? !valid_rate(rate.previous, cells_, false)
                      : !empty_field(rate.previous))) {
      mark_failure(
          failure,
          ThermophysicalPredictorFailureReason::high_input_preflight,
          ThermophysicalPredictorFailureField::passive_scalar,
          static_cast<std::uint32_t>(i),
          ThermophysicalAdmissibilityConstraint::none, -1, {-1, -1, -1}, 0U,
          false, false, false);
      return {StatusCode::invalid_plan, kPredictorPlan};
    }
  }

  const std::array<FieldView, 4U> primary_outputs{
      output.enthalpy, output.density_workspace,
      output.accepted_advection_workspace,
      output.previous_advection_workspace};
  for (std::size_t left = 0U; left < primary_outputs.size(); ++left) {
    if (input.mixture_transport && detail::field_views_overlap(
            input.mixture_mass_diffusivity,as_const(primary_outputs[left])))
      return {StatusCode::invalid_plan,kPredictorPlan};
    for (std::size_t right = left + 1U; right < primary_outputs.size();
         ++right) {
      if (detail::field_views_overlap(as_const(primary_outputs[left]),
                                      as_const(primary_outputs[right]))) {
        return {StatusCode::invalid_plan, kPredictorPlan};
      }
    }
  }
  for (std::size_t i = 0U; i < species_.size(); ++i) {
    const FieldView species_output = output.independent_species.data[i];
    if (input.mixture_transport && detail::field_views_overlap(
            input.mixture_mass_diffusivity,as_const(species_output)))
      return {StatusCode::invalid_plan,kPredictorPlan};
    for (FieldView primary : primary_outputs) {
      if (detail::field_views_overlap(as_const(species_output),
                                      as_const(primary))) {
        return {StatusCode::invalid_plan, kPredictorPlan};
      }
    }
    for (std::size_t j = 0U; j < i; ++j) {
      if (detail::field_views_overlap(
              as_const(species_output),
              as_const(output.independent_species.data[j]))) {
        return {StatusCode::invalid_plan, kPredictorPlan};
      }
    }
  }
  for (std::size_t i = 0U; i < passive_scalars_.size(); ++i) {
    const FieldView scalar_output = output.passive_scalars.data[i];
    if (input.mixture_transport && detail::field_views_overlap(
            input.mixture_mass_diffusivity,as_const(scalar_output)))
      return {StatusCode::invalid_plan,kPredictorPlan};
    for (FieldView primary : primary_outputs) {
      if (detail::field_views_overlap(as_const(scalar_output),
                                      as_const(primary))) {
        return {StatusCode::invalid_plan, kPredictorPlan};
      }
    }
    for (std::size_t j = 0U; j < species_.size(); ++j) {
      if (detail::field_views_overlap(
              as_const(scalar_output),
              as_const(output.independent_species.data[j]))) {
        return {StatusCode::invalid_plan, kPredictorPlan};
      }
    }
    for (std::size_t j = 0U; j < i; ++j) {
      if (detail::field_views_overlap(
              as_const(scalar_output),
              as_const(output.passive_scalars.data[j]))) {
        return {StatusCode::invalid_plan, kPredictorPlan};
      }
    }
  }

  const auto aliases_any_output = [&](ConstFieldView view) noexcept {
    if (view.base == nullptr) {
      return false;
    }
    for (FieldView primary : primary_outputs) {
      if (output_aliases_input(primary, view)) {
        return true;
      }
    }
    for (std::size_t i = 0U; i < species_.size(); ++i) {
      if (output_aliases_input(output.independent_species.data[i], view)) {
        return true;
      }
    }
    for (std::size_t i = 0U; i < passive_scalars_.size(); ++i) {
      if (output_aliases_input(output.passive_scalars.data[i], view)) {
        return true;
      }
    }
    return false;
  };
  const auto source_aliases_output = [&](ConstFieldView view) noexcept {
    return aliases_any_output(view) || (view.base != nullptr &&
        (detail::cell_face_views_overlap(view, as_const(output.paired_mass_flux.x)) ||
         detail::cell_face_views_overlap(view, as_const(output.paired_mass_flux.y)) ||
         detail::cell_face_views_overlap(view, as_const(output.paired_mass_flux.z))));
  };
  if (source_first) {
    if (source_aliases_output(post.enthalpy))
      return {StatusCode::invalid_plan, kPredictorPlan};
    for (std::size_t i = 0; i < post.species.size; ++i)
      if (source_aliases_output(post.species.data[i]))
        return {StatusCode::invalid_plan, kPredictorPlan};
    for (std::size_t i = 0; i < post.passive_scalars.size; ++i)
      if (source_aliases_output(post.passive_scalars.data[i]))
        return {StatusCode::invalid_plan, kPredictorPlan};
  }
  if (source_aliases_output(input.mass_source.rate) ||
      source_aliases_output(input.enthalpy_nonadvective_rhs.current) ||
      aliases_any_output(input.density_accepted) ||
      aliases_any_output(input.enthalpy_accepted) ||
      aliases_any_output(input.enthalpy_nonadvective_rhs.accepted) ||
      (second_order &&
       (aliases_any_output(input.density_previous) ||
        aliases_any_output(input.enthalpy_previous) ||
        aliases_any_output(input.enthalpy_nonadvective_rhs.previous)))) {
    return {StatusCode::invalid_plan, kPredictorPlan};
  }
  if(mixture_enthalpy_!=nullptr && (aliases_any_output(input.temperature_accepted) ||
      (second_order && aliases_any_output(input.temperature_previous))))
    return {StatusCode::invalid_plan,kPredictorPlan};
  for (std::size_t i = 0U; i < species_.size(); ++i) {
    if (source_aliases_output(input.species_nonadvective_rhs.data[i].current) ||
        aliases_any_output(input.species_accepted.data[i]) ||
        aliases_any_output(
            input.species_nonadvective_rhs.data[i].accepted) ||
        (second_order &&
         (aliases_any_output(input.species_previous.data[i]) ||
          aliases_any_output(
              input.species_nonadvective_rhs.data[i].previous)))) {
      return {StatusCode::invalid_plan, kPredictorPlan};
    }
  }
  for (std::size_t i = 0U; i < passive_scalars_.size(); ++i) {
    if (source_aliases_output(input.passive_scalar_nonadvective_rhs.data[i].current) ||
        aliases_any_output(input.passive_scalars_accepted.data[i]) ||
        aliases_any_output(
            input.passive_scalar_nonadvective_rhs.data[i].accepted) ||
        (second_order &&
         (aliases_any_output(input.passive_scalars_previous.data[i]) ||
          aliases_any_output(
              input.passive_scalar_nonadvective_rhs.data[i].previous)))) {
      return {StatusCode::invalid_plan, kPredictorPlan};
    }
  }
  for (FieldView primary : primary_outputs) {
    if (output_aliases_flux(primary, input.mass_flux_accepted) ||
        (second_order &&
         output_aliases_flux(primary, input.mass_flux_previous))) {
      return {StatusCode::invalid_plan, kPredictorPlan};
    }
    const ConstFaceFluxView paired = as_const(output.paired_mass_flux);
    if (detail::cell_face_views_overlap(primary, paired.x) ||
        detail::cell_face_views_overlap(primary, paired.y) ||
        detail::cell_face_views_overlap(primary, paired.z)) {
      return {StatusCode::invalid_plan, kPredictorPlan};
    }
  }
  for (std::size_t i = 0U; i < species_.size(); ++i) {
    if (output_aliases_flux(output.independent_species.data[i],
                            input.mass_flux_accepted) ||
        (second_order &&
         output_aliases_flux(output.independent_species.data[i],
                             input.mass_flux_previous))) {
      return {StatusCode::invalid_plan, kPredictorPlan};
    }
  }
  for (std::size_t i = 0U; i < passive_scalars_.size(); ++i) {
    if (output_aliases_flux(output.passive_scalars.data[i],
                            input.mass_flux_accepted) ||
        (second_order &&
         output_aliases_flux(output.passive_scalars.data[i],
                             input.mass_flux_previous))) {
      return {StatusCode::invalid_plan, kPredictorPlan};
    }
  }
  const ConstFaceFluxView paired_read = as_const(output.paired_mass_flux);
  const ConstFaceFieldView paired_faces[]{paired_read.x, paired_read.y,
                                           paired_read.z};
  const ConstFaceFieldView accepted_faces[]{input.mass_flux_accepted.x,
                                             input.mass_flux_accepted.y,
                                             input.mass_flux_accepted.z};
  const ConstFaceFieldView previous_faces[]{input.mass_flux_previous.x,
                                             input.mass_flux_previous.y,
                                             input.mass_flux_previous.z};
  for (std::size_t axis = 0U; axis < 3U; ++axis) {
    if (detail::face_views_overlap(paired_faces[axis],
                                   accepted_faces[axis]) ||
        (second_order &&
         detail::face_views_overlap(paired_faces[axis],
                                    previous_faces[axis]))) {
      return {StatusCode::invalid_plan, kPredictorPlan};
    }
  }

  const KernelBox box{{0, 0, 0}, cells_};
  if (source_first) {
    bool finite = detail::finite_face_neighbour_slabs(post.enthalpy, box, 0U,
                                                      1U, enthalpy_reach_);
    for (std::size_t i = 0; i < post.species.size; ++i)
      finite &= detail::finite_face_neighbour_slabs(post.species.data[i], box,
                                                    0U, 1U, species_reach_);
    for (std::size_t i = 0; i < post.passive_scalars.size; ++i)
      finite &= detail::finite_face_neighbour_slabs(
          post.passive_scalars.data[i], box, 0U, 1U, passive_scalar_reach_);
    if (!finite)
      return {StatusCode::numerical_failure, kPredictorNumerical};
  }

  if ((input.mass_source.identity != 0U &&
       !detail::finite_field_box(input.mass_source.rate, box, 0U, 1U)) ||
      (!rate_is_zero(input.enthalpy_nonadvective_rhs.current) &&
       !detail::finite_field_box(input.enthalpy_nonadvective_rhs.current, box, 0U, 1U)) ||
      !detail::finite_field_box(input.density_accepted, box, 0U, 1U) ||
      (second_order &&
       !detail::finite_field_box(input.density_previous, box, 0U, 1U)) ||
      !detail::finite_face_flux(input.mass_flux_accepted, box) ||
      (second_order &&
       !detail::finite_face_flux(input.mass_flux_previous, box)) ||
      !detail::finite_face_neighbour_slabs(
          input.enthalpy_accepted, box, 0U, 1U, enthalpy_reach_) ||
      (second_order &&
       !detail::finite_face_neighbour_slabs(
           input.enthalpy_previous, box, 0U, 1U, enthalpy_reach_)) ||
      (!rate_is_zero(input.enthalpy_nonadvective_rhs.accepted) &&
       !detail::finite_field_box(
           input.enthalpy_nonadvective_rhs.accepted, box, 0U, 1U)) ||
       (second_order &&
       !rate_is_zero(input.enthalpy_nonadvective_rhs.previous) &&
       !detail::finite_field_box(
           input.enthalpy_nonadvective_rhs.previous, box, 0U, 1U))) {
    ThermophysicalPredictorFailureField field_kind =
        ThermophysicalPredictorFailureField::none;
    std::uint32_t field_index = UINT32_MAX;
    if (!detail::finite_field_box(input.density_accepted, box, 0U, 1U) ||
        (second_order &&
         !detail::finite_field_box(input.density_previous, box, 0U, 1U))) {
      field_kind = ThermophysicalPredictorFailureField::density;
      field_index = 0U;
    } else if (!detail::finite_face_flux(input.mass_flux_accepted, box) ||
               (second_order &&
                !detail::finite_face_flux(input.mass_flux_previous, box))) {
      field_kind = ThermophysicalPredictorFailureField::mass_flux;
      field_index = UINT32_MAX;
    } else if (!detail::finite_face_neighbour_slabs(
                   input.enthalpy_accepted, box, 0U, 1U,
                   enthalpy_reach_) ||
               (second_order &&
                !detail::finite_face_neighbour_slabs(
                    input.enthalpy_previous, box, 0U, 1U,
                    enthalpy_reach_))) {
      field_kind = ThermophysicalPredictorFailureField::enthalpy;
      field_index = 0U;
    } else {
      field_kind = ThermophysicalPredictorFailureField::nonadvective_rhs;
      field_index = 0U;
    }
    mark_failure(
        failure,
        ThermophysicalPredictorFailureReason::high_input_preflight,
        field_kind, field_index,
        ThermophysicalAdmissibilityConstraint::none, -1, {-1, -1, -1}, 0U,
        false, false, false);
    return {StatusCode::numerical_failure, kPredictorNumerical};
  }
  for (std::size_t i = 0U; i < species_.size(); ++i) {
    const PredictorRateHistory rate =
        input.species_nonadvective_rhs.data[i];
    if (!detail::finite_face_neighbour_slabs(
            input.species_accepted.data[i], box, 0U, 1U, species_reach_) ||
        (second_order &&
         !detail::finite_face_neighbour_slabs(
             input.species_previous.data[i], box, 0U, 1U,
             species_reach_)) ||
        (!rate_is_zero(rate.current) &&
         !detail::finite_field_box(rate.current, box, 0U, 1U)) ||
        (!rate_is_zero(rate.accepted) &&
         !detail::finite_field_box(rate.accepted, box, 0U, 1U)) ||
        (second_order && !rate_is_zero(rate.previous) &&
         !detail::finite_field_box(rate.previous, box, 0U, 1U))) {
      const bool species_state_bad =
          !detail::finite_face_neighbour_slabs(
              input.species_accepted.data[i], box, 0U, 1U,
              species_reach_) ||
          (second_order &&
           !detail::finite_face_neighbour_slabs(
               input.species_previous.data[i], box, 0U, 1U,
               species_reach_));
      mark_failure(
          failure,
          ThermophysicalPredictorFailureReason::high_input_preflight,
          species_state_bad
              ? ThermophysicalPredictorFailureField::independent_species
              : ThermophysicalPredictorFailureField::nonadvective_rhs,
          static_cast<std::uint32_t>(i),
          ThermophysicalAdmissibilityConstraint::none, -1, {-1, -1, -1}, 0U,
          false, false, false);
      return {StatusCode::numerical_failure, kPredictorNumerical};
    }
  }
  for (std::size_t i = 0U; i < passive_scalars_.size(); ++i) {
    const PredictorRateHistory rate =
        input.passive_scalar_nonadvective_rhs.data[i];
    if (!detail::finite_face_neighbour_slabs(
            input.passive_scalars_accepted.data[i], box, 0U, 1U,
            passive_scalar_reach_) ||
        (second_order &&
         !detail::finite_face_neighbour_slabs(
             input.passive_scalars_previous.data[i], box, 0U, 1U,
             passive_scalar_reach_)) ||
        (!rate_is_zero(rate.current) &&
         !detail::finite_field_box(rate.current, box, 0U, 1U)) ||
        (!rate_is_zero(rate.accepted) &&
         !detail::finite_field_box(rate.accepted, box, 0U, 1U)) ||
        (second_order && !rate_is_zero(rate.previous) &&
         !detail::finite_field_box(rate.previous, box, 0U, 1U))) {
      const bool passive_state_bad =
          !detail::finite_face_neighbour_slabs(
              input.passive_scalars_accepted.data[i], box, 0U, 1U,
              passive_scalar_reach_) ||
          (second_order &&
           !detail::finite_face_neighbour_slabs(
               input.passive_scalars_previous.data[i], box, 0U, 1U,
               passive_scalar_reach_));
      mark_failure(
          failure,
          ThermophysicalPredictorFailureReason::high_input_preflight,
          passive_state_bad
              ? ThermophysicalPredictorFailureField::passive_scalar
              : ThermophysicalPredictorFailureField::nonadvective_rhs,
          static_cast<std::uint32_t>(i),
          ThermophysicalAdmissibilityConstraint::none, -1, {-1, -1, -1}, 0U,
          false, false, false);
      return {StatusCode::numerical_failure, kPredictorNumerical};
    }
  }

  const Int3 end{cells_.x, cells_.y, cells_.z};
  const ConstFaceFieldView accepted_face_fields[]{
      input.mass_flux_accepted.x, input.mass_flux_accepted.y,
      input.mass_flux_accepted.z};
  const ConstFaceFieldView previous_face_fields[]{
      input.mass_flux_previous.x, input.mass_flux_previous.y,
      input.mass_flux_previous.z};
  const FaceFieldView paired_face_fields[]{output.paired_mass_flux.x,
                                           output.paired_mass_flux.y,
                                           output.paired_mass_flux.z};
  for (std::size_t axis = 0U; axis < 3U; ++axis) {
    const Int3 extents = paired_face_fields[axis].extents;
    for (std::int32_t z = 0; z < extents.z; ++z) {
      for (std::int32_t y = 0; y < extents.y; ++y) {
        for (std::int32_t x = 0; x < extents.x; ++x) {
          const Int3 face{x, y, z};
          const double value =
              extrapolate_accepted * accepted_face_fields[axis].unchecked(face) +
              extrapolate_previous *
                  (second_order ? previous_face_fields[axis].unchecked(face)
                                : 0.0);
          if (!std::isfinite(value)) {
            mark_failure(
                failure,
                ThermophysicalPredictorFailureReason::high_density_bdf,
                ThermophysicalPredictorFailureField::mass_flux, UINT32_MAX,
                ThermophysicalAdmissibilityConstraint::none, -1,
                {-1, -1, -1}, 0U, false, false, false);
            return {StatusCode::numerical_failure, kPredictorNumerical};
          }
          paired_face_fields[axis].unchecked(face) = value;
        }
      }
    }
  }
  for (std::int32_t z = 0; z < end.z; ++z) {
    for (std::int32_t y = 0; y < end.y; ++y) {
      for (std::int32_t x = 0; x < end.x; ++x) {
        const Int3 cell{x, y, z};
        const double rho_n = input.density_accepted.unchecked(cell, 0U);
        const double rho_nm1 =
            second_order ? input.density_previous.unchecked(cell, 0U) : 0.0;
        const std::size_t flat = std::size_t(x) + std::size_t(cells_.x) *
            (y + std::size_t(cells_.y) * z);
        if (input.cell_activity.size != 0U) {
          const auto active = input.cell_activity.data[flat];
          if (active == 0U) {
            output.density_workspace.unchecked(cell, 0U) = rho_n;
            continue;
          }
        }
        const double mass_rate_n = flux_divergence_density(
            *kernels_, input.mass_flux_accepted, cell);
        const double mass_rate_nm1 =
            second_order
                ? flux_divergence_density(*kernels_,
                                          input.mass_flux_previous, cell)
                : 0.0;
        const double rho_star =
            (-input.bdf.a1 * rho_n - input.bdf.a2 * rho_nm1 -
             extrapolate_accepted * mass_rate_n -
             extrapolate_previous * mass_rate_nm1 +
             detail::mass_source_rate(input.mass_source, cell)) /
            input.bdf.a0;
        if (!std::isfinite(rho_n) || rho_n <= 0.0 ||
            (second_order &&
             (!std::isfinite(rho_nm1) || rho_nm1 <= 0.0)) ||
            !std::isfinite(rho_star)) {
          mark_failure(
              failure,
              ThermophysicalPredictorFailureReason::high_density_bdf,
              ThermophysicalPredictorFailureField::density, 0U,
              ThermophysicalAdmissibilityConstraint::density, -1,
              {cell.x + patch_begin_.x, cell.y + patch_begin_.y,
               cell.z + patch_begin_.z},
              0U, true, false, false);
          if (failure.valid) {
            record_scalar(
                failure,
                ThermophysicalPredictorFailure::scalar_density_current,
                failure.density_current, rho_n);
            record_scalar(
                failure,
                ThermophysicalPredictorFailure::scalar_density_next,
                failure.density_next, rho_star);
            record_scalar(
                failure,
                ThermophysicalPredictorFailure::scalar_divergence,
                failure.divergence, mass_rate_n);
            record_scalar(
                failure,
                ThermophysicalPredictorFailure::scalar_observed_value,
                failure.observed_value, rho_star);
            record_scalar(
                failure,
                ThermophysicalPredictorFailure::scalar_allowed_lower,
                failure.allowed_lower, 0.0);
          }
          return {StatusCode::numerical_failure, kPredictorNumerical};
        }
        output.density_workspace.unchecked(cell, 0U) = rho_star;
      }
    }
  }

  const auto predict_quantity =
      [&](ConstFieldView accepted, ConstFieldView previous,
          PredictorRateHistory nonadvective_rhs, ConvectionScheme convection,
          FieldView predicted, const IbmInterfaceInletField* inlet_field,
          ThermophysicalPredictorFailureField field_kind,
          std::uint32_t field_index) noexcept -> Status {
    if (input.implicit_scalar_seed) {
      for (int z=0; z<cells_.z; ++z) for (int y=0; y<cells_.y; ++y)
        for (int x=0; x<cells_.x; ++x)
          predicted.unchecked({x,y,z},0U)=accepted.unchecked({x,y,z},0U);
      return {};
    }
    ConstFieldView transported = accepted;
    if (source_first) {
      if (field_kind == ThermophysicalPredictorFailureField::enthalpy)
        transported = post.enthalpy;
      else if (field_kind ==
               ThermophysicalPredictorFailureField::independent_species)
        transported = post.species.data[field_index];
      else
        transported = post.passive_scalars.data[field_index];
    }
    const std::array<ConstFieldView, 1U> accepted_reads{transported};
    const std::array<FieldView, 1U> accepted_writes{
        output.accepted_advection_workspace};
    const KernelInvocation accepted_call{
        {accepted_reads.data(), accepted_reads.size()},
        {accepted_writes.data(), accepted_writes.size()}, box, 0U, 0U, 1U,
        input.mass_flux_accepted.revision, input.counters};
    const bool common = input.mixture_transport &&
        field_kind != ThermophysicalPredictorFailureField::passive_scalar;
    Status status = common ? cartesian_mixture_transport(*kernels_,
        *input.mixture_transport,input.mixture_mass_diffusivity,
        input.mass_flux_accepted,accepted_call)
        : cartesian_convection(*kernels_, convection,
                               input.mass_flux_accepted, accepted_call);
    if (!status) {
      if (status.code == StatusCode::numerical_failure) {
        mark_failure(
            failure,
            ThermophysicalPredictorFailureReason::high_quantity_transport,
            field_kind, field_index,
            ThermophysicalAdmissibilityConstraint::none, -1, {-1, -1, -1},
            0U, false, false, false);
      }
      return status;
    }
    if (immersed_interface != nullptr && inlet_field != nullptr) {
      if (common && inlet_field->kind==IbmInterfaceInletFieldKind::independent_species) {
        status = detail::IbmScalarTransport::transport(*immersed_interface,
            inlet_field->component,transported,input.mixture_mass_diffusivity,
            input.mass_flux_accepted,box,output.accepted_advection_workspace,
            *input.mixture_transport);
      } else {
        status = (inlet_field->kind==IbmInterfaceInletFieldKind::independent_species ||
                  inlet_field->kind==IbmInterfaceInletFieldKind::passive_scalar)
          ? detail::IbmScalarTransport::convection(*immersed_interface,
              {inlet_field->kind==IbmInterfaceInletFieldKind::passive_scalar
                  ? detail::IbmScalarTransport::Quantity::passive_scalar
                  : detail::IbmScalarTransport::Quantity::independent_species, inlet_field->component},
              convection,common ? transported : accepted,
              input.mass_flux_accepted, box,output.accepted_advection_workspace,
              common ? input.mixture_transport : nullptr)
          : immersed_interface->add_source_convection_correction(
          *inlet_field, common ? ConvectionScheme::central2 : convection,
          common ? transported : accepted, 1.0,
          output.accepted_advection_workspace, box);
      }
      if (!status) return status;
    }
    if(!common && mixture_enthalpy_!=nullptr && field_kind==ThermophysicalPredictorFailureField::enthalpy) {
      status=detail::MixtureEnthalpyConvection::add_predictor_correction(
          *mixture_enthalpy_,accepted,input.temperature_accepted,input.species_accepted,
          input.mass_flux_accepted,immersed_interface,box,output.accepted_advection_workspace);
      if(!status) return status;
    }
    if (common) {
      // The fused operator already contains Cartesian physical diffusion.
      // Remove that same rate from the accepted nonadvective ledger, leaving
      // wall/IBM corrections and every other physical contribution intact.
      // BE leaves the previous-advection workspace available for this rate.
      const auto diffusion_output = output.previous_advection_workspace;
      const KernelInvocation diffusion_call{{accepted_reads.data(),1},
          {&diffusion_output,1},box,0U,0U,1U,0U,input.counters};
      status = cartesian_diffusion(*kernels_,input.mixture_mass_diffusivity,diffusion_call);
      if (status && immersed_interface &&
          field_kind==ThermophysicalPredictorFailureField::independent_species)
        status = detail::IbmScalarTransport::diffusion(*immersed_interface,
            transported,input.mixture_mass_diffusivity,box,diffusion_output);
      if (!status) return status;
    }
    if (second_order) {
      const std::array<ConstFieldView, 1U> previous_reads{previous};
      const std::array<FieldView, 1U> previous_writes{
          output.previous_advection_workspace};
      const KernelInvocation previous_call{
          {previous_reads.data(), previous_reads.size()},
          {previous_writes.data(), previous_writes.size()}, box, 0U, 0U, 1U,
          input.mass_flux_previous.revision, input.counters};
      status = cartesian_convection(*kernels_, convection,
                                    input.mass_flux_previous,
                                    previous_call);
      if (!status) {
        if (status.code == StatusCode::numerical_failure) {
          mark_failure(
              failure,
              ThermophysicalPredictorFailureReason::high_quantity_transport,
              field_kind, field_index,
              ThermophysicalAdmissibilityConstraint::none, -1,
              {-1, -1, -1}, 0U, false, false, false);
        }
        return status;
      }
      if (immersed_interface != nullptr && inlet_field != nullptr) {
        status = (inlet_field->kind==IbmInterfaceInletFieldKind::independent_species ||
                  inlet_field->kind==IbmInterfaceInletFieldKind::passive_scalar)
            ? detail::IbmScalarTransport::convection(*immersed_interface,
                {inlet_field->kind==IbmInterfaceInletFieldKind::passive_scalar
                    ? detail::IbmScalarTransport::Quantity::passive_scalar
                    : detail::IbmScalarTransport::Quantity::independent_species, inlet_field->component},
                convection,previous,input.mass_flux_previous,
                box,output.previous_advection_workspace)
            : immersed_interface->add_source_convection_correction(
            *inlet_field, convection, previous, 1.0,
            output.previous_advection_workspace, box);
        if (!status) return status;
      }
      if(mixture_enthalpy_!=nullptr && field_kind==ThermophysicalPredictorFailureField::enthalpy) {
        status=detail::MixtureEnthalpyConvection::add_predictor_correction(
            *mixture_enthalpy_,previous,input.temperature_previous,input.species_previous,
            input.mass_flux_previous,immersed_interface,box,output.previous_advection_workspace);
        if(!status) return status;
      }
    }

    for (std::int32_t z = 0; z < end.z; ++z) {
      for (std::int32_t y = 0; y < end.y; ++y) {
        for (std::int32_t x = 0; x < end.x; ++x) {
          const Int3 cell{x, y, z};
          const double rho_n = input.density_accepted.unchecked(cell, 0U);
          const double rho_nm1 =
              second_order ? input.density_previous.unchecked(cell, 0U) : 0.0;
          const double rho_star =
              output.density_workspace.unchecked(cell, 0U);
          const std::size_t flat = std::size_t(x) + std::size_t(cells_.x) *
              (y + std::size_t(cells_.y) * z);
          if (input.cell_activity.size != 0U && input.cell_activity.data[flat] == 0U) {
            predicted.unchecked(cell, 0U) = accepted.unchecked(cell, 0U);
            continue;
          }
          const double rhs_n = rate_is_zero(nonadvective_rhs.accepted)
                                   ? 0.0
                                   : nonadvective_rhs.accepted.unchecked(cell,
                                                                          0U);
          const double rhs_nm1 =
              !second_order || rate_is_zero(nonadvective_rhs.previous)
                  ? 0.0
                  : nonadvective_rhs.previous.unchecked(cell, 0U);
          const double remaining_rhs = common ?
              rhs_n-output.previous_advection_workspace.unchecked(cell,0U) : rhs_n;
          const double transport_n =
              output.accepted_advection_workspace.unchecked(cell, 0U) - remaining_rhs;
          const double transport_nm1 =
              second_order
                  ? output.previous_advection_workspace.unchecked(cell, 0U) -
                        rhs_nm1
                  : 0.0;
          const double previous_quantity =
              second_order ? previous.unchecked(cell, 0U) : 0.0;
          const double rho_q_star =
              (-input.bdf.a1 * rho_n * accepted.unchecked(cell, 0U) -
               input.bdf.a2 * rho_nm1 * previous_quantity -
               extrapolate_accepted * transport_n -
               extrapolate_previous * transport_nm1 +
               (rate_is_zero(nonadvective_rhs.current) ? 0.0 :
                nonadvective_rhs.current.unchecked(cell, 0U))) /
              input.bdf.a0;
          // An exactly zero high density cannot represent an intensive
          // quantity.  Store its conserved numerator as a slow-path-only
          // marker; the wrapper reconstructs the common conservative blend.
          const double value =
              rho_star == 0.0 ? rho_q_star : rho_q_star / rho_star;
          if (!std::isfinite(rho_star) || !std::isfinite(rho_q_star) ||
              !std::isfinite(value)) {
            mark_failure(
                failure,
                ThermophysicalPredictorFailureReason::high_quantity_bdf,
                field_kind, field_index,
                ThermophysicalAdmissibilityConstraint::none, -1,
                {cell.x + patch_begin_.x, cell.y + patch_begin_.y,
                 cell.z + patch_begin_.z},
                0U, true, false, false);
            if (failure.valid) {
              record_scalar(
                  failure,
                  ThermophysicalPredictorFailure::scalar_density_current,
                  failure.density_current, rho_n);
              record_scalar(
                  failure,
                  ThermophysicalPredictorFailure::scalar_density_next,
                  failure.density_next, rho_star);
              record_scalar(
                  failure,
                  ThermophysicalPredictorFailure::scalar_quantity_current,
                  failure.quantity_current,
                  accepted.unchecked(cell, 0U));
              if (second_order) {
                record_scalar(
                    failure,
                    ThermophysicalPredictorFailure::scalar_quantity_previous,
                    failure.quantity_previous, previous_quantity);
              }
              record_scalar(
                  failure,
                  ThermophysicalPredictorFailure::
                      scalar_nonadvective_rhs,
                  failure.nonadvective_rhs, rhs_n);
              record_scalar(
                  failure,
                  ThermophysicalPredictorFailure::scalar_conserved_next,
                  failure.conserved_next, rho_q_star);
              record_scalar(
                  failure,
                  ThermophysicalPredictorFailure::scalar_observed_value,
                  failure.observed_value, value);
            }
            return {StatusCode::numerical_failure, kPredictorNumerical};
          }
          predicted.unchecked(cell, 0U) = value;
        }
      }
    }
    return {};
  };

  const IbmInterfaceInletField enthalpy_inlet{
      IbmInterfaceInletFieldKind::enthalpy, 0U};
  Status status = predict_quantity(
      input.enthalpy_accepted, input.enthalpy_previous,
      input.enthalpy_nonadvective_rhs, enthalpy_convection_, output.enthalpy,
      &enthalpy_inlet,
      ThermophysicalPredictorFailureField::enthalpy, 0U);
  if (!status) {
    return status;
  }
  for (std::size_t i = 0U; i < species_.size(); ++i) {
    const IbmInterfaceInletField species_inlet{
        IbmInterfaceInletFieldKind::independent_species, i};
    status = predict_quantity(input.species_accepted.data[i],
                              input.species_previous.data[i],
                              input.species_nonadvective_rhs.data[i],
                              species_convection_,
                              output.independent_species.data[i],
                              &species_inlet,
                              ThermophysicalPredictorFailureField::
                                  independent_species,
                              static_cast<std::uint32_t>(i));
    if (!status) {
      return status;
    }
  }
  for (std::size_t i = 0U; i < passive_scalars_.size(); ++i) {
    const IbmInterfaceInletField passive_inlet{IbmInterfaceInletFieldKind::passive_scalar, i};
    status = predict_quantity(
        input.passive_scalars_accepted.data[i],
        input.passive_scalars_previous.data[i],
        input.passive_scalar_nonadvective_rhs.data[i],
        passive_scalar_convection_, output.passive_scalars.data[i],
        &passive_inlet,
        ThermophysicalPredictorFailureField::passive_scalar,
        static_cast<std::uint32_t>(i));
    if (!status) {
      return status;
    }
  }

  ThermophysicalPredictorCertificate candidate;
  candidate.plan = fingerprint_;
  candidate.time = input.time;
  candidate.geometry = input.geometry;
  candidate.accepted_face_flux = input.mass_flux_accepted.revision;
  candidate.previous_face_flux =
      second_order ? input.mass_flux_previous.revision : 0U;
  candidate.committed_face_flux_authority =
      input.mass_flux_accepted.certificate.authority();
  candidate.committed_face_flux_storage =
      input.mass_flux_accepted.certificate.storage();
  candidate.committed_face_flux_revision_domain =
      input.mass_flux_accepted.certificate.revision_domain();
  candidate.predicted_density = output.density_workspace.revision;
  candidate.predicted_density_storage =
      output.density_workspace.storage_identity;
  candidate.predicted_density_revision_domain =
      output.density_workspace.revision_domain;
  candidate.paired_face_flux = output.paired_mass_flux.revision;
  candidate.paired_face_flux_storage = output.paired_mass_flux.x.storage_identity;
  candidate.paired_face_flux_revision_domain =
      output.paired_mass_flux.x.revision_domain;
  candidate.state = predictor_state_hash(input, output);
  if (immersed_interface != nullptr &&
      immersed_interface->has_inlet_sources()) {
    candidate.state =
        hash_mix(candidate.state, immersed_interface->fingerprint());
    if (candidate.state == 0U) candidate.state = 1U;
  }
  candidate.order = input.bdf.order;
  certificate = candidate;
  return {};
}

}  // namespace hundun
