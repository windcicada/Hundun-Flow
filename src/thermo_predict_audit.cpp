// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "thermo_predict_detail.hpp"

namespace hundun::prediction {

namespace {

double bits_double(std::uint64_t bits) noexcept {
  double value = 0.0;
  static_assert(sizeof(bits) == sizeof(value),
                "predictor failure provenance requires binary64");
  std::memcpy(&value, &bits, sizeof(value));
  return value;
}

}  // namespace

void mark_failure(
    ThermophysicalPredictorFailure& failure,
    ThermophysicalPredictorFailureReason reason,
    ThermophysicalPredictorFailureField field, std::uint32_t field_index,
    ThermophysicalAdmissibilityConstraint constraint, std::int32_t rank,
    Int3 global_index, std::uint32_t substep, bool has_cell,
    bool has_substep, bool has_margins, double low_margin,
    double high_margin) noexcept {
  if (failure.valid) return;
  failure = ThermophysicalPredictorFailure{};
  failure.valid = true;
  failure.reason = reason;
  failure.field = field;
  failure.constraint = constraint;
  failure.field_index = field_index;
  failure.rank = rank;
  failure.global_index = global_index;
  failure.substep = substep;
  failure.has_cell = has_cell;
  failure.has_substep = has_substep;
  failure.has_margins = has_margins;
  failure.low_margin = low_margin;
  failure.high_margin = high_margin;
}

ThermophysicalPredictorFailureField failure_field_for_constraint(
    ThermophysicalAdmissibilityConstraint constraint) noexcept {
  switch (constraint) {
    case ThermophysicalAdmissibilityConstraint::density:
      return ThermophysicalPredictorFailureField::density;
    case ThermophysicalAdmissibilityConstraint::independent_species:
      return ThermophysicalPredictorFailureField::independent_species;
    case ThermophysicalAdmissibilityConstraint::enthalpy_lower:
    case ThermophysicalAdmissibilityConstraint::enthalpy_upper:
      return ThermophysicalPredictorFailureField::enthalpy;
    case ThermophysicalAdmissibilityConstraint::passive_lower:
    case ThermophysicalAdmissibilityConstraint::passive_upper:
      return ThermophysicalPredictorFailureField::passive_scalar;
    case ThermophysicalAdmissibilityConstraint::dependent_species:
    case ThermophysicalAdmissibilityConstraint::none:
      return ThermophysicalPredictorFailureField::none;
  }
  return ThermophysicalPredictorFailureField::none;
}

namespace {

constexpr std::size_t kFailureWireWords = 23U;

std::uint64_t signed_bits(std::int32_t value) noexcept {
  return static_cast<std::uint64_t>(static_cast<std::int64_t>(value));
}

std::int32_t bits_signed(std::uint64_t value) noexcept {
  return static_cast<std::int32_t>(static_cast<std::int64_t>(value));
}

std::array<std::uint64_t, kFailureWireWords> pack_failure(
    const ThermophysicalPredictorFailure& failure) noexcept {
  std::array<std::uint64_t, kFailureWireWords> wire{};
  wire[0U] = (failure.valid ? 1U : 0U) |
             (static_cast<std::uint64_t>(failure.reason) << 8U) |
             (static_cast<std::uint64_t>(failure.field) << 16U) |
             (static_cast<std::uint64_t>(failure.constraint) << 24U) |
             (failure.has_cell ? UINT64_C(1) << 32U : 0U) |
             (failure.has_substep ? UINT64_C(1) << 33U : 0U) |
             (failure.has_margins ? UINT64_C(1) << 34U : 0U);
  wire[1U] = failure.field_index;
  wire[2U] = signed_bits(failure.rank);
  wire[3U] = signed_bits(failure.global_index.x);
  wire[4U] = signed_bits(failure.global_index.y);
  wire[5U] = signed_bits(failure.global_index.z);
  wire[6U] = failure.substep;
  wire[7U] = failure.scalar_mask;
  wire[8U] = double_bits(failure.low_margin);
  wire[9U] = double_bits(failure.high_margin);
  wire[10U] = double_bits(failure.dt_substep);
  wire[11U] = double_bits(failure.maximum_cfl);
  wire[12U] = double_bits(failure.local_cfl);
  wire[13U] = double_bits(failure.density_current);
  wire[14U] = double_bits(failure.density_next);
  wire[15U] = double_bits(failure.quantity_current);
  wire[16U] = double_bits(failure.quantity_previous);
  wire[17U] = double_bits(failure.divergence);
  wire[18U] = double_bits(failure.nonadvective_rhs);
  wire[19U] = double_bits(failure.conserved_next);
  wire[20U] = double_bits(failure.observed_value);
  wire[21U] = double_bits(failure.allowed_lower);
  wire[22U] = double_bits(failure.allowed_upper);
  return wire;
}

void unpack_failure(const std::array<std::uint64_t, kFailureWireWords>& wire,
                    ThermophysicalPredictorFailure& failure) noexcept {
  failure = ThermophysicalPredictorFailure{};
  failure.valid = (wire[0U] & 1U) != 0U;
  failure.reason = static_cast<ThermophysicalPredictorFailureReason>(
      (wire[0U] >> 8U) & 0xffU);
  failure.field = static_cast<ThermophysicalPredictorFailureField>(
      (wire[0U] >> 16U) & 0xffU);
  failure.constraint = static_cast<ThermophysicalAdmissibilityConstraint>(
      (wire[0U] >> 24U) & 0xffU);
  failure.has_cell = (wire[0U] & (UINT64_C(1) << 32U)) != 0U;
  failure.has_substep = (wire[0U] & (UINT64_C(1) << 33U)) != 0U;
  failure.has_margins = (wire[0U] & (UINT64_C(1) << 34U)) != 0U;
  failure.field_index = static_cast<std::uint32_t>(wire[1U]);
  failure.rank = bits_signed(wire[2U]);
  failure.global_index = {bits_signed(wire[3U]), bits_signed(wire[4U]),
                          bits_signed(wire[5U])};
  failure.substep = static_cast<std::uint32_t>(wire[6U]);
  failure.scalar_mask = static_cast<std::uint32_t>(wire[7U]);
  failure.low_margin = bits_double(wire[8U]);
  failure.high_margin = bits_double(wire[9U]);
  failure.dt_substep = bits_double(wire[10U]);
  failure.maximum_cfl = bits_double(wire[11U]);
  failure.local_cfl = bits_double(wire[12U]);
  failure.density_current = bits_double(wire[13U]);
  failure.density_next = bits_double(wire[14U]);
  failure.quantity_current = bits_double(wire[15U]);
  failure.quantity_previous = bits_double(wire[16U]);
  failure.divergence = bits_double(wire[17U]);
  failure.nonadvective_rhs = bits_double(wire[18U]);
  failure.conserved_next = bits_double(wire[19U]);
  failure.observed_value = bits_double(wire[20U]);
  failure.allowed_lower = bits_double(wire[21U]);
  failure.allowed_upper = bits_double(wire[22U]);
}

}  // namespace

std::uint64_t predictor_state_hash(
    const ThermophysicalPredictorInput& input,
    ThermophysicalPredictorOutput output) noexcept {
  std::uint64_t hash = kFnvOffset;
  hash = hash_mix(hash, double_bits(input.bdf.a0));
  hash = hash_mix(hash, double_bits(input.bdf.a1));
  hash = hash_mix(hash, double_bits(input.bdf.a2));
  hash = hash_mix(hash, input.bdf.order);
  if (input.implicit_scalar_seed) hash=hash_mix(hash,0x494d504c53454544ULL);
  if (input.cell_activity.size != 0U) {
    hash = hash_mix(hash, input.cell_activity.size);
    hash = hash_mix(hash, reinterpret_cast<std::uintptr_t>(input.cell_activity.data));
  }
  const auto mix_view = [&](ConstFieldView view) noexcept {
    hash = hash_mix(hash, view.field);
    hash = hash_mix(hash, view.revision);
    hash = hash_mix(hash, view.storage_identity);
    hash = hash_mix(hash, view.revision_domain);
  };
  if (input.mass_source.identity != 0U) {
    hash = hash_mix(hash, input.mass_source.identity);
    hash = hash_mix(hash, input.mass_source.time);
    mix_view(input.mass_source.rate);
    mix_view(input.enthalpy_nonadvective_rhs.current);
    for (std::size_t i = 0; i < input.species_nonadvective_rhs.size; ++i)
      mix_view(input.species_nonadvective_rhs.data[i].current);
    for (std::size_t i = 0; i < input.passive_scalar_nonadvective_rhs.size; ++i)
      mix_view(input.passive_scalar_nonadvective_rhs.data[i].current);
  }
  if (input.post_source_transport.source_identity != 0U) {
    const auto &post = input.post_source_transport;
    hash = hash_mix(hash, post.source_identity);
    hash = hash_mix(hash, post.time);
    mix_view(post.enthalpy);
    for (std::size_t i = 0; i < post.species.size; ++i)
      mix_view(post.species.data[i]);
    for (std::size_t i = 0; i < post.passive_scalars.size; ++i)
      mix_view(post.passive_scalars.data[i]);
  }
  mix_view(input.density_accepted);
  mix_view(input.enthalpy_accepted);
  if(input.temperature_accepted.base!=nullptr) mix_view(input.temperature_accepted);
  if (input.bdf.order == 2U) {
    mix_view(input.density_previous);
    mix_view(input.enthalpy_previous);
    if(input.temperature_previous.base!=nullptr) mix_view(input.temperature_previous);
  }
  for (std::size_t i = 0U; i < input.species_accepted.size; ++i) {
    mix_view(input.species_accepted.data[i]);
    if (input.bdf.order == 2U) {
      mix_view(input.species_previous.data[i]);
    }
  }
  for (std::size_t i = 0U; i < input.passive_scalars_accepted.size; ++i) {
    mix_view(input.passive_scalars_accepted.data[i]);
    if (input.bdf.order == 2U) {
      mix_view(input.passive_scalars_previous.data[i]);
    }
  }
  mix_view(input.enthalpy_nonadvective_rhs.accepted);
  hash = hash_mix(hash, input.passive_intervals.size);
  for (std::size_t i=0U; i<input.passive_intervals.size; ++i) {
    hash = hash_mix(hash, double_bits(input.passive_intervals.data[i].lower));
    hash = hash_mix(hash, double_bits(input.passive_intervals.data[i].upper));
  }
  if (input.bdf.order == 2U) {
    mix_view(input.enthalpy_nonadvective_rhs.previous);
  }
  for (std::size_t i = 0U; i < input.species_nonadvective_rhs.size; ++i) {
    mix_view(input.species_nonadvective_rhs.data[i].accepted);
    if (input.bdf.order == 2U) {
      mix_view(input.species_nonadvective_rhs.data[i].previous);
    }
  }
  for (std::size_t i = 0U;
       i < input.passive_scalar_nonadvective_rhs.size; ++i) {
    mix_view(input.passive_scalar_nonadvective_rhs.data[i].accepted);
    if (input.bdf.order == 2U) {
      mix_view(input.passive_scalar_nonadvective_rhs.data[i].previous);
    }
  }
  mix_view(as_const(output.enthalpy));
  mix_view(as_const(output.density_workspace));
  for (std::size_t i = 0U; i < output.independent_species.size; ++i) {
    mix_view(as_const(output.independent_species.data[i]));
  }
  for (std::size_t i = 0U; i < output.passive_scalars.size; ++i) {
    mix_view(as_const(output.passive_scalars.data[i]));
  }
  hash = hash_mix(hash, input.mass_flux_accepted.certificate.authority());
  hash = hash_mix(hash, input.mass_flux_accepted.certificate.storage());
  hash = hash_mix(
      hash, input.mass_flux_accepted.certificate.revision_domain());
  if (input.bdf.order == 2U) {
    hash = hash_mix(hash, input.mass_flux_previous.certificate.authority());
    hash = hash_mix(hash, input.mass_flux_previous.certificate.storage());
    hash = hash_mix(
        hash, input.mass_flux_previous.certificate.revision_domain());
  }
  const auto mix_face_view = [&](ConstFaceFieldView view) noexcept {
    hash = hash_mix(hash, view.storage_identity);
    hash = hash_mix(hash, view.revision_domain);
    hash = hash_mix(hash,
                    static_cast<std::uint64_t>(
                        reinterpret_cast<std::uintptr_t>(view.base)));
  };
  const ConstFaceFluxView paired = as_const(output.paired_mass_flux);
  hash = hash_mix(hash, paired.revision);
  mix_face_view(paired.x);
  mix_face_view(paired.y);
  mix_face_view(paired.z);
  return hash == 0U ? 1U : hash;
}

bool valid_rate(ConstFieldView view, Int3 cells, bool required) noexcept {
  if (view.base == nullptr) {
    return !required && view.field == 0U && view.revision == 0U &&
           view.storage_identity == 0U && view.revision_domain == 0U;
  }
  return detail::valid_cell_view(view, cells, 0U, 1U, 0U);
}

bool output_aliases_flux(FieldView output, ConstFaceFluxView flux) noexcept {
  return detail::cell_face_views_overlap(output, flux.x) ||
         detail::cell_face_views_overlap(output, flux.y) ||
         detail::cell_face_views_overlap(output, flux.z);
}

bool output_aliases_input(FieldView output, ConstFieldView input) noexcept {
  return input.base != nullptr &&
         detail::field_views_overlap(as_const(output), input);
}

bool bdf_matches_dt(double dt, BdfCoefficients bdf,
                    double& extrapolate_accepted,
                    double& extrapolate_previous) noexcept {
  if (!std::isfinite(dt) || dt <= 0.0 ||
      !detail::valid_bdf_coefficients(bdf)) {
    return false;
  }
  const double scale =
      std::max({1.0, std::abs(bdf.a0), std::abs(bdf.a1), std::abs(bdf.a2)});
  const double tolerance =
      256.0 * std::numeric_limits<double>::epsilon() * scale;
  if (bdf.order == 1U) {
    if (std::abs(bdf.a0 - 1.0 / dt) > tolerance ||
        std::abs(bdf.a1 + 1.0 / dt) > tolerance || bdf.a2 != 0.0) {
      return false;
    }
    extrapolate_accepted = 1.0;
    extrapolate_previous = 0.0;
    return true;
  }
  const double ratio = -bdf.a1 * dt - 1.0;
  if (!std::isfinite(ratio) || ratio <= 0.0) {
    return false;
  }
  const double denominator = dt * (1.0 + ratio);
  const double expected_a0 = (1.0 + 2.0 * ratio) / denominator;
  const double expected_a2 = ratio * ratio / denominator;
  if (std::abs(bdf.a0 - expected_a0) > tolerance ||
      std::abs(bdf.a2 - expected_a2) > tolerance) {
    return false;
  }
  extrapolate_accepted = 1.0 + ratio;
  extrapolate_previous = -ratio;
  return true;
}

bool valid_flux(ConstFaceFluxView flux, Int3 cells) noexcept {
  return detail::valid_flux_view(flux, cells, flux.revision) &&
         flux.certificate.valid() && flux.certificate.matches(flux);
}

bool ghost_authority_matches(ThermophysicalGhostAuthority authority,
                             ConstFieldView view, RevisionToken geometry,
                             RevisionToken boundary,
                             std::uint8_t required_reach) noexcept {
  return authority.valid() && authority.field == view.field &&
         authority.state == view.revision &&
         authority.storage == view.storage_identity &&
         authority.revision_domain == view.revision_domain &&
         authority.geometry == geometry && authority.boundary == boundary &&
         authority.reach >= required_reach;
}

Status broadcast_failure(MPI_Comm communicator, int root, int rank,
                          ThermophysicalPredictorFailure& failure) noexcept {
  std::array<std::uint64_t, kFailureWireWords> wire{};
  if (rank == root) wire = pack_failure(failure);
  if (MPI_Bcast(wire.data(), static_cast<int>(wire.size()), MPI_UINT64_T, root,
                communicator) != MPI_SUCCESS) {
    return {StatusCode::mpi_failure, kPredictorPlan};
  }
  unpack_failure(wire, failure);
  return {};
}

Status collective_status(MPI_Comm communicator, Status local, int rank,
                         int size,
                         ThermophysicalPredictorFailure& local_failure,
                         ThermophysicalPredictorFailure& selected_failure) noexcept {
  const int candidate = local ? size : rank;
  int lowest = size;
  if (MPI_Allreduce(&candidate, &lowest, 1, MPI_INT, MPI_MIN, communicator) !=
      MPI_SUCCESS) {
    return {StatusCode::mpi_failure, kPredictorPlan};
  }
  if (lowest == size) return {};
  std::uint64_t encoded = 0U;
  if (rank == lowest) {
    encoded = (static_cast<std::uint64_t>(local.code) << 32U) | local.detail;
  }
  if (MPI_Bcast(&encoded, 1, MPI_UINT64_T, lowest, communicator) !=
      MPI_SUCCESS) {
    return {StatusCode::mpi_failure, kPredictorPlan};
  }
  const Status published{static_cast<StatusCode>(encoded >> 32U),
                         static_cast<std::uint32_t>(encoded)};
  if (!published && published.code == StatusCode::numerical_failure) {
    Status status = broadcast_failure(communicator, lowest, rank,
                                      local_failure);
    if (!status) return status;
    selected_failure = local_failure;
  }
  return published;
}

Status collective_high_state(
    MPI_Comm communicator, Status local, bool locally_admissible, int rank,
    int size, PlanFingerprint source_identity, RevisionToken source_time,
    RevisionToken mixture_time,
    bool &globally_admissible, ThermophysicalPredictorFailure &local_failure,
    ThermophysicalPredictorFailure &selected_failure) noexcept {
  // Pack source-state agreement into the existing high-state collective.
  // Complemented lanes recover both extrema without another MPI operation.
  std::array<std::uint64_t, 8U> values{
      {std::uint64_t(local ? size : rank),
       locally_admissible ? UINT64_C(1) : UINT64_C(0), source_identity,
       UINT64_MAX - source_identity, source_time, UINT64_MAX - source_time,
       mixture_time, UINT64_MAX - mixture_time}};
  if (MPI_Allreduce(MPI_IN_PLACE, values.data(),
                    static_cast<int>(values.size()), MPI_UINT64_T, MPI_MIN,
                    communicator) != MPI_SUCCESS) {
    return {StatusCode::mpi_failure, kPredictorPlan};
  }
  if (values[0U] != size) {
    std::uint64_t encoded = 0U;
    if (rank == values[0U]) {
      encoded = (static_cast<std::uint64_t>(local.code) << 32U) | local.detail;
    }
    if (MPI_Bcast(&encoded, 1, MPI_UINT64_T, values[0U], communicator) !=
        MPI_SUCCESS) {
      return {StatusCode::mpi_failure, kPredictorPlan};
    }
    const Status published{static_cast<StatusCode>(encoded >> 32U),
                           static_cast<std::uint32_t>(encoded)};
    if (!published && published.code == StatusCode::numerical_failure) {
      Status status = broadcast_failure(communicator, values[0U], rank,
                                        local_failure);
      if (!status) return status;
      selected_failure = local_failure;
    }
    return published;
  }
  if (values[2] != UINT64_MAX - values[3] ||
      values[4] != UINT64_MAX - values[5] ||
      values[6] != UINT64_MAX - values[7])
    return {StatusCode::invalid_plan, kPredictorPlan};
  globally_admissible = values[1U] != 0;
  return {};
}

}  // namespace hundun::prediction
