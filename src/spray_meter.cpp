// SPDX-License-Identifier: Apache-2.0
#include "spray_parcel_detail.hpp"

#include <limits>
#include <new>

namespace hundun::spray::detail {

Status DeterministicInjector::configure_number(meter::Spec law,
                                                std::vector<meter::Knot> knots) noexcept {
  constexpr Status invalid{StatusCode::invalid_case,
      static_cast<std::uint32_t>(ParcelOperationDetail::invalid_injector)};
  if (!configured_ || !spec_.by_number || !candidate_capacity_ || table_ ||
      trial_active_ || !(law.multiplicity > 0.) || !std::isfinite(law.multiplicity) ||
      !(law.density_kg_per_m3 > 0.) || !std::isfinite(law.density_kg_per_m3) ||
      (sites_.empty() && (law.repeats != meter::RepeatLaw::independent ||
                          law.sites != meter::SiteLaw::uniform)))
    return invalid;
  law.site_count = sites_.empty() ? 1 : sites_.size();
  try {
    meter::NumberTable distribution(std::move(knots));
    work_ = meter::Workspace(candidate_capacity_,
        law.repeats == meter::RepeatLaw::last_at_site ? law.site_count : 0);
    table_.emplace(std::move(distribution));
  } catch (const std::bad_alloc&) {
    return {StatusCode::allocation_failure,
            static_cast<std::uint32_t>(ParcelOperationDetail::capacity_exceeded)};
  } catch (...) {
    return invalid;
  }
  law_ = law;
  return {};
}

std::size_t DeterministicInjector::sampling_bytes() const noexcept {
  return table_ ? table_->bytes() + work_.samples.capacity()*sizeof(meter::Sample) +
                  work_.bins.capacity()*sizeof(meter::Workspace::Bin) : 0;
}

InjectionReport DeterministicInjector::sample_interval(std::uint64_t step,
                                                        double duration_s) noexcept {
  InjectionReport r;
  r.model_id = "number_cdf_injector_v1";
  r.injector_id = spec_.injector_id;
  r.accepted_step = step;
  r.first_ordinal = r.next_ordinal = committed_.next_ordinal;
  r.residual_mass_before_kg = r.residual_mass_after_kg = committed_.residual_mass_kg;
  if (!table_ || !std::isfinite(duration_s) || duration_s < 0.) return r;
  r.requested_mass_kg = spec_.mass_flow_rate_kg_per_s * duration_s;
  const auto draw = [&](std::size_t i) {
    ParcelRandomAddress address{spec_.seed,step,spec_.injector_id,r.first_ordinal+i,
                                ParcelRandomPurpose::injection_direction};
    const double site = sites_.empty() ? 0. : parcel_uniform_01(address,0);
    address.purpose = ParcelRandomPurpose::injection_diameter;
    return meter::Draw{site,parcel_uniform_01(address,0)};
  };
  const auto planned = meter::plan(*table_,law_,-r.residual_mass_before_kg,
                                   r.requested_mass_kg,draw,work_);
  if (planned.status != meter::Status::ok) {
    r.status = planned.status == meter::Status::capacity
        ? InjectionStatus::capacity_exceeded : InjectionStatus::non_finite_output;
    return r;
  }
  if (planned.count > std::numeric_limits<std::uint64_t>::max() - r.first_ordinal) {
    r.status = InjectionStatus::counter_overflow;
    return r;
  }
  if (!std::isfinite(committed_.delivered_kg + planned.injected_mass_kg)) {
    r.status = InjectionStatus::non_finite_output;
    return r;
  }
  r.next_ordinal += planned.count;
  r.parcel_count = planned.count;
  r.injected_mass_kg = planned.injected_mass_kg;
  r.residual_mass_after_kg = -planned.excess_mass_kg;
  r.status = InjectionStatus::success;
  return r;
}
}  // namespace hundun::spray::detail
