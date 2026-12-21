// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "thermo_predict_detail.hpp"

namespace hundun {

using namespace prediction;

namespace {

constexpr std::uint64_t kClosedGaugePrepareSchema =
    UINT64_C(0x7630346367707265);

std::uint64_t nonzero_hash(std::uint64_t hash) noexcept {
  return hash == 0U ? UINT64_C(0x9e3779b97f4a7c15) : hash;
}

bool same_pressure_reference_certificate(
    const PressureReferenceCertificate& left,
    const PressureReferenceCertificate& right) noexcept {
  return left.plan == right.plan && left.predictor == right.predictor &&
         left.thermodynamics == right.thermodynamics &&
         left.closure == right.closure && left.time == right.time &&
         left.pressure_reference == right.pressure_reference &&
         left.kind == right.kind;
}

std::size_t gauge_cell_count(Int3 cells) noexcept {
  return static_cast<std::size_t>(cells.x) *
         static_cast<std::size_t>(cells.y) *
         static_cast<std::size_t>(cells.z);
}

std::size_t gauge_cell_offset(Int3 cells, Int3 cell) noexcept {
  return static_cast<std::size_t>(cell.x) +
         static_cast<std::size_t>(cells.x) *
             (static_cast<std::size_t>(cell.y) +
              static_cast<std::size_t>(cells.y) *
                  static_cast<std::size_t>(cell.z));
}

bool valid_gauge_activity(PressureEnergyCellActivity activity,
                          Int3 cells) noexcept {
  if (activity.cells.size == 0U) {
    return activity.cells.data == nullptr &&
           activity.local_fingerprint == 0U &&
           activity.collective_fingerprint == 0U;
  }
  if (activity.cells.data == nullptr ||
      activity.cells.size != gauge_cell_count(cells) ||
      activity.local_fingerprint == 0U ||
      activity.collective_fingerprint == 0U) {
    return false;
  }
  for (std::size_t cell = 0U; cell < activity.cells.size; ++cell) {
    if (activity.cells.data[cell] > 1U) return false;
  }
  return true;
}

bool gauge_cell_is_active(PressureEnergyCellActivity activity, Int3 cells,
                          Int3 cell) noexcept {
  return activity.cells.size == 0U ||
         activity.cells.data[gauge_cell_offset(cells, cell)] == 1U;
}

std::uint64_t mix_gauge_collective_field(std::uint64_t hash,
                                         ConstFieldView field) noexcept {
  hash = hash_mix(hash, field.field);
  return hash_mix(hash, field.revision != 0U);
}

std::uint64_t mix_gauge_local_field(std::uint64_t hash,
                                    ConstFieldView field) noexcept {
  hash = hash_mix(
      hash, static_cast<std::uint64_t>(
                reinterpret_cast<std::uintptr_t>(field.base)));
  hash = hash_mix(hash, static_cast<std::uint32_t>(field.interior.x));
  hash = hash_mix(hash, static_cast<std::uint32_t>(field.interior.y));
  hash = hash_mix(hash, static_cast<std::uint32_t>(field.interior.z));
  hash = hash_mix(hash, static_cast<std::uint32_t>(field.ghosts.x));
  hash = hash_mix(hash, static_cast<std::uint32_t>(field.ghosts.y));
  hash = hash_mix(hash, static_cast<std::uint32_t>(field.ghosts.z));
  hash = hash_mix(hash, field.components);
  hash = hash_mix(hash, field.stride_y);
  hash = hash_mix(hash, field.stride_z);
  hash = hash_mix(hash, field.component_stride);
  hash = hash_mix(hash, field.replica);
  hash = hash_mix(hash, field.field);
  hash = hash_mix(hash, field.revision);
  hash = hash_mix(hash, field.storage_identity);
  return hash_mix(hash, field.revision_domain);
}

class GaugeCompensatedSum {
 public:
  void add(double value) noexcept {
    const double next = sum_ + value;
    correction_ += std::abs(sum_) >= std::abs(value)
                       ? (sum_ - next) + value
                       : (value - next) + sum_;
    sum_ = next;
  }

  double value() const noexcept { return sum_ + correction_; }

 private:
  double sum_{};
  double correction_{};
};

struct ClosedGaugeLocalEvaluation {
  double moment{};
  double weight{};
  std::size_t active_cells{};
  RevisionToken content{};
};

struct ClosedGaugePostShiftEvaluation {
  double moment{};
  double absolute_moment{};
};

Status evaluate_closed_gauge_local(
    const ClosedGaugeCorrectionPrepareInput& input,
    const CartesianKernelPlan& kernels, Int3 cells,
    ClosedGaugeLocalEvaluation& evaluation) noexcept {
  GaugeCompensatedSum moment;
  GaugeCompensatedSum weight;
  std::size_t active_cells = 0U;
  std::uint64_t content = hash_mix(kFnvOffset, kClosedGaugePrepareSchema);
  content = mix_gauge_local_field(content, input.pressure_perturbation);
  content = mix_gauge_local_field(content, input.raw_pressure_correction);
  content = mix_gauge_local_field(
      content, input.candidate_pressure_compressibility);
  content = hash_mix(content, input.activity.local_fingerprint);

  for (std::int32_t z = 0; z < cells.z; ++z) {
    for (std::int32_t y = 0; y < cells.y; ++y) {
      for (std::int32_t x = 0; x < cells.x; ++x) {
        const Int3 cell{x, y, z};
        const double pi = input.pressure_perturbation.unchecked(cell, 0U);
        const double correction =
            input.raw_pressure_correction.unchecked(cell, 0U);
        const double compressibility =
            input.candidate_pressure_compressibility.unchecked(cell, 0U);
        const double corrected_pi = pi + correction;
        const double absolute_pressure =
            input.pressure_reference + corrected_pi;
        const bool active =
            gauge_cell_is_active(input.activity, cells, cell);
        content = hash_mix(content, double_bits(pi));
        content = hash_mix(content, double_bits(correction));
        content = hash_mix(content, double_bits(compressibility));
        content = hash_mix(content, active ? 1U : 0U);
        if (!std::isfinite(pi) || !std::isfinite(correction) ||
            !std::isfinite(corrected_pi) ||
            !std::isfinite(absolute_pressure) || absolute_pressure <= 0.0) {
          return {StatusCode::numerical_failure, kPredictorNumerical};
        }
        if (!active) continue;

        const double volume = detail::cell_volume(kernels, cell);
        const double cell_weight = volume * compressibility;
        const double cell_moment = cell_weight * corrected_pi;
        content = hash_mix(content, double_bits(volume));
        if (!std::isfinite(compressibility) || compressibility <= 0.0 ||
            !std::isfinite(volume) || volume <= 0.0 ||
            !std::isfinite(cell_weight) || cell_weight <= 0.0 ||
            !std::isfinite(cell_moment)) {
          return {StatusCode::numerical_failure, kPredictorNumerical};
        }
        weight.add(cell_weight);
        moment.add(cell_moment);
        ++active_cells;
      }
    }
  }
  const double local_moment = moment.value();
  const double local_weight = weight.value();
  if (!std::isfinite(local_moment) || !std::isfinite(local_weight) ||
      local_weight < 0.0 ||
      (active_cells != 0U && local_weight <= 0.0) ||
      (active_cells == 0U &&
       (local_moment != 0.0 || local_weight != 0.0))) {
    return {StatusCode::numerical_failure, kPredictorNumerical};
  }
  evaluation = {local_moment, local_weight, active_cells,
                nonzero_hash(content)};
  return {};
}

Status evaluate_closed_gauge_post_shift_local(
    const ClosedGaugeCorrectionPrepareInput& input,
    const CartesianKernelPlan& kernels, Int3 cells, double shift,
    double next_pressure_reference,
    ClosedGaugePostShiftEvaluation& evaluation) noexcept {
  GaugeCompensatedSum moment;
  GaugeCompensatedSum absolute_moment;
  for (std::int32_t z = 0; z < cells.z; ++z) {
    for (std::int32_t y = 0; y < cells.y; ++y) {
      for (std::int32_t x = 0; x < cells.x; ++x) {
        const Int3 cell{x, y, z};
        const double pi = input.pressure_perturbation.unchecked(cell, 0U);
        const double correction =
            input.raw_pressure_correction.unchecked(cell, 0U);
        // Match the required no-fail write expression exactly.
        const double next_pi = (pi + correction) - shift;
        const double next_absolute_pressure =
            next_pressure_reference + next_pi;
        if (!std::isfinite(next_pi) ||
            !std::isfinite(next_absolute_pressure) ||
            next_absolute_pressure <= 0.0) {
          return {StatusCode::numerical_failure, kPredictorNumerical};
        }
        if (!gauge_cell_is_active(input.activity, cells, cell)) continue;
        const double compressibility =
            input.candidate_pressure_compressibility.unchecked(cell, 0U);
        const double volume = detail::cell_volume(kernels, cell);
        const double weighted_pi = volume * compressibility * next_pi;
        if (!std::isfinite(weighted_pi)) {
          return {StatusCode::numerical_failure, kPredictorNumerical};
        }
        moment.add(weighted_pi);
        absolute_moment.add(std::abs(weighted_pi));
      }
    }
  }
  const double local_moment = moment.value();
  const double local_absolute_moment = absolute_moment.value();
  if (!std::isfinite(local_moment) ||
      !std::isfinite(local_absolute_moment) ||
      local_absolute_moment < 0.0) {
    return {StatusCode::numerical_failure, kPredictorNumerical};
  }
  evaluation = {local_moment, local_absolute_moment};
  return {};
}

PlanFingerprint closed_gauge_collective_contract(
    PlanFingerprint plan_fingerprint,
    const ClosedGaugeCorrectionPrepareInput& input) noexcept {
  std::uint64_t hash = hash_mix(kFnvOffset, kClosedGaugePrepareSchema);
  hash = hash_mix(hash, plan_fingerprint);
  hash = hash_mix(hash, input.predecessor.plan);
  hash = hash_mix(hash, input.predecessor.predictor);
  hash = hash_mix(hash, input.predecessor.thermodynamics);
  hash = hash_mix(hash, input.predecessor.closure);
  // A predecessor pressure-reference revision is a rank-local state token.
  // Its exact value is mixed below into rank_local_transaction only.
  hash = hash_mix(hash, input.predecessor.pressure_reference != 0U);
  hash = hash_mix(hash, static_cast<std::uint8_t>(input.predecessor.kind));
  hash = hash_mix(hash, double_bits(input.pressure_reference));
  hash = hash_mix(hash, input.corrector);
  hash = hash_mix(hash, input.time);
  hash = hash_mix(hash, input.geometry);
  hash = hash_mix(hash, input.pressure_correction_authority != 0U);
  hash = hash_mix(hash, input.target_thermodynamic_closure != 0U);
  hash = mix_gauge_collective_field(hash, input.pressure_perturbation);
  hash = mix_gauge_collective_field(hash, input.raw_pressure_correction);
  hash = mix_gauge_collective_field(
      hash, input.candidate_pressure_compressibility);
  hash = hash_mix(hash, input.activity.collective_fingerprint);
  return nonzero_hash(hash);
}

PlanFingerprint closed_gauge_collective_transaction(
    PlanFingerprint contract, double shift, double next_pressure_reference,
    double global_moment, double global_weight,
    double global_post_shift_moment,
    double global_post_shift_absolute_moment,
    double post_shift_gauge_residual,
    double post_shift_gauge_tolerance) noexcept {
  std::uint64_t hash = hash_mix(contract, double_bits(global_moment));
  hash = hash_mix(hash, double_bits(global_weight));
  hash = hash_mix(hash, double_bits(shift));
  hash = hash_mix(hash, double_bits(next_pressure_reference));
  hash = hash_mix(hash, double_bits(global_post_shift_moment));
  hash = hash_mix(hash, double_bits(global_post_shift_absolute_moment));
  hash = hash_mix(hash, double_bits(post_shift_gauge_residual));
  hash = hash_mix(hash, double_bits(post_shift_gauge_tolerance));
  return nonzero_hash(hash);
}

double closed_gauge_post_shift_tolerance(
    double shift, double global_weight,
    double global_post_shift_absolute_moment) noexcept {
  const double absolute_mean =
      global_post_shift_absolute_moment / global_weight;
  const double scale = std::max({1.0, std::abs(shift), absolute_mean});
  return 512.0 * std::numeric_limits<double>::epsilon() * scale;
}

RevisionToken closed_gauge_rank_local_transaction(
    PlanFingerprint collective_transaction,
    const ClosedGaugeCorrectionPrepareInput& input,
    const ClosedGaugeLocalEvaluation& local,
    const ClosedGaugePostShiftEvaluation& post_shift) noexcept {
  std::uint64_t hash = hash_mix(collective_transaction,
                                input.predecessor.pressure_reference);
  hash = hash_mix(hash, input.predecessor.time);
  hash = hash_mix(hash, input.pressure_correction_authority);
  hash = hash_mix(hash, input.target_thermodynamic_closure);
  hash = hash_mix(hash, input.activity.local_fingerprint);
  hash = hash_mix(hash, local.content);
  hash = hash_mix(hash, double_bits(local.moment));
  hash = hash_mix(hash, double_bits(local.weight));
  hash = hash_mix(hash, local.active_cells);
  hash = hash_mix(hash, double_bits(post_shift.moment));
  hash = hash_mix(hash, double_bits(post_shift.absolute_moment));
  return nonzero_hash(hash);
}

bool closed_gauge_structural_input_valid(
    const ClosedGaugeCorrectionPrepareInput& input, Int3 cells,
    PlanFingerprint plan_fingerprint, PlanFingerprint predictor_fingerprint,
    PlanFingerprint thermodynamics_fingerprint,
    RevisionToken geometry_revision,
    FieldId pressure_perturbation_field,
    FieldId compressibility_field) noexcept {
  return input.predecessor.valid() &&
         input.predecessor.plan == plan_fingerprint &&
         input.predecessor.predictor == predictor_fingerprint &&
         input.predecessor.thermodynamics == thermodynamics_fingerprint &&
         input.predecessor.kind == PressureReferenceKind::closed_mass &&
         input.predecessor.time == input.time &&
         std::isfinite(input.pressure_reference) &&
         input.pressure_reference > 0.0 &&
         (input.corrector == 1U || input.corrector == 2U) &&
         input.time != 0U && input.geometry == geometry_revision &&
         input.pressure_correction_authority != 0U &&
         input.target_thermodynamic_closure != 0U &&
         detail::valid_cell_view(input.pressure_perturbation, cells, 0U, 1U,
                                 0U) &&
         input.pressure_perturbation.field == pressure_perturbation_field &&
         detail::valid_cell_view(input.raw_pressure_correction, cells, 0U, 1U,
                                 0U) &&
         detail::valid_cell_view(input.candidate_pressure_compressibility,
                                 cells, 0U, 1U, 0U) &&
         input.candidate_pressure_compressibility.field ==
             compressibility_field &&
         !detail::field_views_overlap(input.pressure_perturbation,
                                      input.raw_pressure_correction) &&
         !detail::field_views_overlap(
             input.pressure_perturbation,
             input.candidate_pressure_compressibility) &&
         !detail::field_views_overlap(
             input.raw_pressure_correction,
             input.candidate_pressure_compressibility) &&
         valid_gauge_activity(input.activity, cells);
}

}  // namespace

Status PressureReferencePlan::solve_closed_mass(
    MPI_Comm communicator, const ClosedMassPlan& closed_mass,
    const ThermodynamicsPlan& thermodynamics,
    const ThermophysicalPredictorCertificate& predictor, StageId stage,
    const ClosedMassCellView& cells, double target_mass,
    double current_pressure_reference, ClosedMassResult& result,
    PressureReferenceCertificate& certificate) const noexcept {
  if (kind_ != PressureReferenceKind::closed_mass ||
      gauge_ != PressureGauge::compressibility_weighted_zero_mean ||
      service_stage_ == 0U || stage != service_stage_ ||
      fingerprint_ == 0U || predictor_fingerprint_ == 0U ||
      !predictor.valid() || predictor.plan != predictor_fingerprint_ ||
      cells.predictor_state != predictor.state ||
      thermodynamics.fingerprint() != thermodynamics_fingerprint_ ||
      closed_mass.authority() != PressureReferenceKind::closed_mass ||
      closed_mass.fingerprint() == 0U) {
    return {StatusCode::invalid_plan, kPredictorPlan};
  }
  ClosedMassResult candidate_result;
  const Status status = closed_mass.solve(
      communicator, thermodynamics, cells, target_mass,
      current_pressure_reference, candidate_result);
  if (!status) {
    return status;
  }
  std::uint64_t revision = kFnvOffset;
  revision = hash_mix(revision, fingerprint_);
  revision = hash_mix(revision, predictor.state);
  revision = hash_mix(revision, predictor.time);
  revision = hash_mix(revision, closed_mass.fingerprint());
  revision = hash_mix(revision, double_bits(candidate_result.pressure_reference));
  revision = hash_mix(revision, double_bits(candidate_result.mass));
  revision = hash_mix(revision, double_bits(candidate_result.residual));
  revision = revision == 0U ? 1U : revision;
  PressureReferenceCertificate candidate_certificate;
  candidate_certificate.plan = fingerprint_;
  candidate_certificate.predictor = predictor.plan;
  candidate_certificate.thermodynamics = thermodynamics_fingerprint_;
  candidate_certificate.closure = closed_mass.fingerprint();
  candidate_certificate.time = predictor.time;
  candidate_certificate.pressure_reference = revision;
  candidate_certificate.kind = kind_;
  result = candidate_result;
  certificate = candidate_certificate;
  return {};
}

Status PressureReferencePlan::solve_closed_mass_fields(
    MPI_Comm communicator, const ClosedMassPlan& closed_mass,
    const ThermodynamicsPlan& thermodynamics,
    const ThermophysicalPredictorCertificate& predictor, StageId stage,
    const ClosedMassFieldView& cells, double target_mass,
    double current_pressure_reference, ClosedMassResult& result,
    PressureReferenceCertificate& certificate) const noexcept {
  if (kind_ != PressureReferenceKind::closed_mass ||
      gauge_ != PressureGauge::compressibility_weighted_zero_mean ||
      service_stage_ == 0U || stage != service_stage_ ||
      fingerprint_ == 0U || predictor_fingerprint_ == 0U ||
      !predictor.valid() || predictor.plan != predictor_fingerprint_ ||
      cells.predictor_state != predictor.state ||
      thermodynamics.fingerprint() != thermodynamics_fingerprint_ ||
      closed_mass.authority() != PressureReferenceKind::closed_mass ||
      closed_mass.fingerprint() == 0U) {
    return {StatusCode::invalid_plan, kPredictorPlan};
  }
  ClosedMassResult candidate_result;
  const Status status = closed_mass.solve_fields(
      communicator, thermodynamics, cells, target_mass,
      current_pressure_reference, candidate_result);
  if (!status) return status;
  std::uint64_t revision = kFnvOffset;
  revision = hash_mix(revision, fingerprint_);
  revision = hash_mix(revision, predictor.state);
  revision = hash_mix(revision, predictor.time);
  revision = hash_mix(revision, closed_mass.fingerprint());
  revision = hash_mix(revision,
                      double_bits(candidate_result.pressure_reference));
  revision = hash_mix(revision, double_bits(candidate_result.mass));
  revision = hash_mix(revision, double_bits(candidate_result.residual));
  revision = revision == 0U ? 1U : revision;
  const PressureReferenceCertificate candidate_certificate{
      fingerprint_, predictor.plan, thermodynamics_fingerprint_,
      closed_mass.fingerprint(), predictor.time, revision, kind_};
  result = candidate_result;
  certificate = candidate_certificate;
  return {};
}

Status PressureReferencePlan::certify_closed_mass_density_fields(
    MPI_Comm communicator, const ClosedMassPlan& closed_mass,
    const ThermodynamicsPlan& thermodynamics,
    const ThermophysicalPredictorCertificate& predictor, StageId stage,
    const ClosedMassDensityFieldView& cells, double target_mass,
    double current_pressure_reference, ClosedMassResult& result,
    PressureReferenceCertificate& certificate) const noexcept {
  if (kind_ != PressureReferenceKind::closed_mass ||
      gauge_ != PressureGauge::compressibility_weighted_zero_mean ||
      service_stage_ == 0U || stage != service_stage_ ||
      fingerprint_ == 0U || predictor_fingerprint_ == 0U ||
      !predictor.valid() || predictor.plan != predictor_fingerprint_ ||
      cells.predictor_state != predictor.state ||
      thermodynamics.fingerprint() != thermodynamics_fingerprint_ ||
      closed_mass.authority() != PressureReferenceKind::closed_mass ||
      closed_mass.fingerprint() == 0U) {
    return {StatusCode::invalid_plan, kPredictorPlan};
  }
  ClosedMassResult candidate_result;
  const Status status = closed_mass.certify_density_fields(
      communicator, cells, target_mass, current_pressure_reference,
      candidate_result);
  if (!status) return status;
  std::uint64_t revision = kFnvOffset;
  revision = hash_mix(revision, fingerprint_);
  revision = hash_mix(revision, predictor.state);
  revision = hash_mix(revision, predictor.time);
  revision = hash_mix(revision, closed_mass.fingerprint());
  revision = hash_mix(revision, cells.pressure_perturbation.revision);
  revision = hash_mix(revision, cells.density.revision);
  revision = hash_mix(revision, cells.pressure_compressibility.revision);
  revision = hash_mix(revision,
                      double_bits(candidate_result.pressure_reference));
  revision = hash_mix(revision, double_bits(candidate_result.mass));
  revision = hash_mix(revision, double_bits(candidate_result.residual));
  revision = revision == 0U ? 1U : revision;
  const PressureReferenceCertificate candidate_certificate{
      fingerprint_, predictor.plan, thermodynamics_fingerprint_,
      closed_mass.fingerprint(), predictor.time, revision, kind_};
  result = candidate_result;
  certificate = candidate_certificate;
  return {};
}

Status PressureReferencePlan::normalize_closed_gauge(
    FieldView pressure_perturbation, ConstFieldView drho_dp_h_y,
    ReductionEngine& reductions, double& pressure_reference) const noexcept {
  if (kind_ != PressureReferenceKind::closed_mass ||
      gauge_ != PressureGauge::compressibility_weighted_zero_mean ||
      kernels_ == nullptr || fingerprint_ == 0U ||
      !std::isfinite(pressure_reference) || pressure_reference <= 0.0 ||
      !detail::valid_cell_view(pressure_perturbation, cells_, 0U, 1U) ||
      !detail::valid_cell_view(drho_dp_h_y, cells_, 0U, 1U, 0U) ||
      detail::field_views_overlap(as_const(pressure_perturbation),
                                  drho_dp_h_y)) {
    return {StatusCode::invalid_plan, kPredictorPlan};
  }
  double local[2]{};
  for (std::int32_t z = 0; z < cells_.z; ++z) {
    for (std::int32_t y = 0; y < cells_.y; ++y) {
      for (std::int32_t x = 0; x < cells_.x; ++x) {
        const Int3 cell{x, y, z};
        const double pi = pressure_perturbation.unchecked(cell, 0U);
        const double compressibility = drho_dp_h_y.unchecked(cell, 0U);
        const double volume = detail::cell_volume(*kernels_, cell);
        if (!std::isfinite(pi) || !std::isfinite(compressibility) ||
            compressibility <= 0.0 || !std::isfinite(volume) ||
            volume <= 0.0 || !std::isfinite(pressure_reference + pi) ||
            pressure_reference + pi <= 0.0) {
          return {StatusCode::numerical_failure, kPredictorNumerical};
        }
        local[0U] += volume * compressibility * pi;
        local[1U] += volume * compressibility;
      }
    }
  }
  double global[2]{};
  Status status = reductions.checked_sum({local, 2U}, {global, 2U});
  if (!status) return status;
  if (!std::isfinite(global[0U]) || !std::isfinite(global[1U]) ||
      global[1U] <= 0.0) {
    return {StatusCode::numerical_failure, kPredictorNumerical};
  }
  const double shift = global[0U] / global[1U];
  const double next_reference = pressure_reference + shift;
  if (!std::isfinite(shift) || !std::isfinite(next_reference) ||
      next_reference <= 0.0) {
    return {StatusCode::numerical_failure, kPredictorNumerical};
  }
  for (std::int32_t z = 0; z < cells_.z; ++z) {
    for (std::int32_t y = 0; y < cells_.y; ++y) {
      for (std::int32_t x = 0; x < cells_.x; ++x) {
        const Int3 cell{x, y, z};
        pressure_perturbation.unchecked(cell, 0U) -= shift;
      }
    }
  }
  pressure_reference = next_reference;
  return {};
}

Status PressureReferencePlan::prepare_closed_gauge_correction(
    const ClosedGaugeCorrectionPrepareInput& input,
    ReductionEngine& reductions,
    ClosedGaugeCorrectionCertificate& certificate) const noexcept {
  const bool local_structure =
      kind_ == PressureReferenceKind::closed_mass &&
      gauge_ == PressureGauge::compressibility_weighted_zero_mean &&
      kernels_ != nullptr && fingerprint_ != 0U &&
      predictor_fingerprint_ != 0U && thermodynamics_fingerprint_ != 0U &&
      geometry_revision_ != 0U &&
      closed_gauge_structural_input_valid(
          input, cells_, fingerprint_, predictor_fingerprint_,
          thermodynamics_fingerprint_, geometry_revision_,
          pressure_perturbation_field_,
          compressibility_field_);
  const PlanFingerprint contract =
      local_structure
          ? closed_gauge_collective_contract(fingerprint_, input)
          : 0U;
  Status status = reductions.consensus_contract(contract);
  if (!status) return status;

  ClosedGaugeLocalEvaluation local_evaluation;
  Status local = evaluate_closed_gauge_local(input, *kernels_, cells_,
                                             local_evaluation);
  const double local_values[2U]{local_evaluation.moment,
                                local_evaluation.weight};
  double global_values[2U]{};
  status = reductions.checked_sum({local_values, 2U}, {global_values, 2U},
                                  local);
  if (!status) return status;

  const double global_moment = global_values[0U];
  const double global_weight = global_values[1U];
  if (!std::isfinite(global_moment) || !std::isfinite(global_weight) ||
      global_weight <= 0.0) {
    return {StatusCode::numerical_failure, kPredictorNumerical};
  }
  const double shift = global_moment / global_weight;
  const double next_pressure_reference = input.pressure_reference + shift;
  if (!std::isfinite(shift) || !std::isfinite(next_pressure_reference) ||
      next_pressure_reference <= 0.0) {
    return {StatusCode::numerical_failure, kPredictorNumerical};
  }

  ClosedGaugePostShiftEvaluation local_post_shift;
  local = evaluate_closed_gauge_post_shift_local(
      input, *kernels_, cells_, shift, next_pressure_reference,
      local_post_shift);
  const double local_post_shift_values[2U]{local_post_shift.moment,
                                           local_post_shift.absolute_moment};
  double global_post_shift_values[2U]{};
  status = reductions.checked_sum({local_post_shift_values, 2U},
                                  {global_post_shift_values, 2U}, local);
  if (!status) return status;
  const double global_post_shift_moment = global_post_shift_values[0U];
  const double global_post_shift_absolute_moment =
      global_post_shift_values[1U];
  const double post_shift_gauge_residual =
      std::abs(global_post_shift_moment) / global_weight;
  const double post_shift_gauge_tolerance =
      closed_gauge_post_shift_tolerance(
          shift, global_weight, global_post_shift_absolute_moment);
  if (!std::isfinite(global_post_shift_moment) ||
      !std::isfinite(global_post_shift_absolute_moment) ||
      global_post_shift_absolute_moment < 0.0 ||
      !std::isfinite(post_shift_gauge_residual) ||
      !std::isfinite(post_shift_gauge_tolerance) ||
      post_shift_gauge_tolerance <= 0.0 ||
      post_shift_gauge_residual > post_shift_gauge_tolerance) {
    return {StatusCode::numerical_failure, kPredictorNumerical};
  }

  const PlanFingerprint collective_transaction =
      closed_gauge_collective_transaction(
          contract, shift, next_pressure_reference, global_moment,
          global_weight, global_post_shift_moment,
          global_post_shift_absolute_moment, post_shift_gauge_residual,
          post_shift_gauge_tolerance);
  const RevisionToken rank_local_transaction =
      closed_gauge_rank_local_transaction(collective_transaction, input,
                                          local_evaluation,
                                          local_post_shift);
  PressureReferenceCertificate output = input.predecessor;
  output.time = input.time;
  output.pressure_reference = rank_local_transaction;

  ClosedGaugeCorrectionCertificate candidate;
  candidate.shift = shift;
  candidate.next_pressure_reference = next_pressure_reference;
  candidate.local_moment = local_evaluation.moment;
  candidate.local_weight = local_evaluation.weight;
  candidate.global_moment = global_moment;
  candidate.global_weight = global_weight;
  candidate.local_post_shift_moment = local_post_shift.moment;
  candidate.local_post_shift_absolute_moment =
      local_post_shift.absolute_moment;
  candidate.global_post_shift_moment = global_post_shift_moment;
  candidate.global_post_shift_absolute_moment =
      global_post_shift_absolute_moment;
  candidate.post_shift_gauge_residual = post_shift_gauge_residual;
  candidate.post_shift_gauge_tolerance = post_shift_gauge_tolerance;
  candidate.output_pressure_reference = output;
  candidate.predecessor_pressure_reference =
      input.predecessor.pressure_reference;
  candidate.time = input.time;
  candidate.geometry = input.geometry;
  candidate.pressure_correction_authority =
      input.pressure_correction_authority;
  candidate.target_thermodynamic_closure =
      input.target_thermodynamic_closure;
  candidate.activity_local_fingerprint = input.activity.local_fingerprint;
  candidate.activity_collective_fingerprint =
      input.activity.collective_fingerprint;
  candidate.collective_transaction = collective_transaction;
  candidate.rank_local_transaction = rank_local_transaction;
  candidate.local_active_cells = local_evaluation.active_cells;
  candidate.corrector = input.corrector;
  if (!candidate.valid()) {
    return {StatusCode::numerical_failure, kPredictorNumerical};
  }
  certificate = candidate;
  return {};
}

bool PressureReferencePlan::matches_closed_gauge_correction(
    const ClosedGaugeCorrectionPrepareInput& input,
    const ClosedGaugeCorrectionCertificate& certificate) const noexcept {
  if (kind_ != PressureReferenceKind::closed_mass ||
      gauge_ != PressureGauge::compressibility_weighted_zero_mean ||
      kernels_ == nullptr || fingerprint_ == 0U ||
      predictor_fingerprint_ == 0U || thermodynamics_fingerprint_ == 0U ||
      geometry_revision_ == 0U || !certificate.valid() ||
      !closed_gauge_structural_input_valid(
          input, cells_, fingerprint_, predictor_fingerprint_,
          thermodynamics_fingerprint_, geometry_revision_,
          pressure_perturbation_field_,
          compressibility_field_)) {
    return false;
  }
  ClosedGaugeLocalEvaluation local;
  if (!evaluate_closed_gauge_local(input, *kernels_, cells_, local)) {
    return false;
  }
  if (!std::isfinite(certificate.global_moment) ||
      !std::isfinite(certificate.global_weight) ||
      certificate.global_weight <= 0.0) {
    return false;
  }
  const double expected_shift =
      certificate.global_moment / certificate.global_weight;
  const double expected_reference =
      input.pressure_reference + expected_shift;
  if (!std::isfinite(expected_shift) || !std::isfinite(expected_reference) ||
      expected_reference <= 0.0 ||
      double_bits(certificate.shift) != double_bits(expected_shift) ||
      double_bits(certificate.next_pressure_reference) !=
          double_bits(expected_reference) ||
      double_bits(certificate.local_moment) != double_bits(local.moment) ||
      double_bits(certificate.local_weight) != double_bits(local.weight) ||
      certificate.local_active_cells != local.active_cells) {
    return false;
  }
  ClosedGaugePostShiftEvaluation local_post_shift;
  if (!evaluate_closed_gauge_post_shift_local(
          input, *kernels_, cells_, expected_shift, expected_reference,
          local_post_shift)) {
    return false;
  }
  const double expected_post_shift_gauge_residual =
      std::abs(certificate.global_post_shift_moment) /
      certificate.global_weight;
  const double expected_post_shift_gauge_tolerance =
      closed_gauge_post_shift_tolerance(
          expected_shift, certificate.global_weight,
          certificate.global_post_shift_absolute_moment);
  if (!std::isfinite(certificate.global_post_shift_moment) ||
      !std::isfinite(certificate.global_post_shift_absolute_moment) ||
      certificate.global_post_shift_absolute_moment < 0.0 ||
      !std::isfinite(expected_post_shift_gauge_residual) ||
      !std::isfinite(expected_post_shift_gauge_tolerance) ||
      expected_post_shift_gauge_tolerance <= 0.0 ||
      expected_post_shift_gauge_residual >
          expected_post_shift_gauge_tolerance ||
      double_bits(certificate.local_post_shift_moment) !=
          double_bits(local_post_shift.moment) ||
      double_bits(certificate.local_post_shift_absolute_moment) !=
          double_bits(local_post_shift.absolute_moment) ||
      double_bits(certificate.post_shift_gauge_residual) !=
          double_bits(expected_post_shift_gauge_residual) ||
      double_bits(certificate.post_shift_gauge_tolerance) !=
          double_bits(expected_post_shift_gauge_tolerance)) {
    return false;
  }
  const PlanFingerprint contract =
      closed_gauge_collective_contract(fingerprint_, input);
  const PlanFingerprint collective_transaction =
      closed_gauge_collective_transaction(
          contract, expected_shift, expected_reference,
          certificate.global_moment, certificate.global_weight,
          certificate.global_post_shift_moment,
          certificate.global_post_shift_absolute_moment,
          expected_post_shift_gauge_residual,
          expected_post_shift_gauge_tolerance);
  const RevisionToken rank_local_transaction =
      closed_gauge_rank_local_transaction(collective_transaction, input,
                                          local, local_post_shift);
  PressureReferenceCertificate expected_output = input.predecessor;
  expected_output.time = input.time;
  expected_output.pressure_reference = rank_local_transaction;
  return certificate.predecessor_pressure_reference ==
             input.predecessor.pressure_reference &&
         certificate.time == input.time &&
         certificate.geometry == input.geometry &&
         certificate.corrector == input.corrector &&
         certificate.pressure_correction_authority ==
             input.pressure_correction_authority &&
         certificate.target_thermodynamic_closure ==
             input.target_thermodynamic_closure &&
         certificate.activity_local_fingerprint ==
             input.activity.local_fingerprint &&
         certificate.activity_collective_fingerprint ==
             input.activity.collective_fingerprint &&
         certificate.collective_transaction == collective_transaction &&
         certificate.rank_local_transaction == rank_local_transaction &&
         same_pressure_reference_certificate(
             certificate.output_pressure_reference, expected_output);
}

Status PressureReferencePlan::certify_open_boundary(
    double pressure_reference, RevisionToken boundary_value_revision,
    const ThermophysicalPredictorCertificate& predictor,
    PressureReferenceCertificate& certificate) const noexcept {
  if (kind_ != PressureReferenceKind::boundary_absolute ||
      gauge_ != PressureGauge::absolute_boundary_dirichlet ||
      service_stage_ != 0U || fingerprint_ == 0U ||
      predictor_fingerprint_ == 0U || !predictor.valid() ||
      predictor.plan != predictor_fingerprint_ ||
      !std::isfinite(pressure_reference) || pressure_reference <= 0.0 ||
      boundary_value_revision == 0U) {
    return {StatusCode::invalid_plan, kPredictorPlan};
  }
  std::uint64_t revision = kFnvOffset;
  revision = hash_mix(revision, fingerprint_);
  revision = hash_mix(revision, predictor.state);
  revision = hash_mix(revision, predictor.time);
  revision = hash_mix(revision, boundary_value_revision);
  revision = hash_mix(revision, double_bits(pressure_reference));
  revision = revision == 0U ? 1U : revision;
  PressureReferenceCertificate candidate;
  candidate.plan = fingerprint_;
  candidate.predictor = predictor.plan;
  candidate.thermodynamics = thermodynamics_fingerprint_;
  candidate.closure = boundary_value_revision;
  candidate.time = predictor.time;
  candidate.pressure_reference = revision;
  candidate.kind = kind_;
  certificate = candidate;
  return {};
}

}  // namespace hundun
