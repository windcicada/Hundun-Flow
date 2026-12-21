// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "data_driver_detail.hpp"

namespace hundun {

using plan_detail::kProductBinding;

void ProductDriver::Impl::clear_pending_attempt_side_state() noexcept {
  plan.implementation_->esf.discard();
  plan.implementation_->spray.discard();
  pending_closed_mass_target = 0;
  pending_pressure_reference = {};
  pending_force_cache = false;
  trial_enthalpy_ghost = {};
  boundary_thermo_certificate = {};
  std::fill(trial_species_ghosts.begin(), trial_species_ghosts.end(),
            ThermophysicalGhostAuthority{});
  std::fill(trial_passive_ghosts.begin(), trial_passive_ghosts.end(),
            ThermophysicalGhostAuthority{});
}

void ProductDriver::Impl::discard_pending_attempt_side_state() noexcept {
  // A failed solve may have overwritten the persistent pressure-correction
  // workspace.  Its warm-start bit is therefore an accepted-state authority,
  // not an attempt-local convergence hint, and must be retired on every
  // rejected transaction.
  pressure_correction_warm_start_valid = false;
  clear_pending_attempt_side_state();
}

void ProductDriver::Impl::finalize_pending_force_cache() noexcept {
  if (!pending_force_cache) return;
  const Status finalized =
      final_force_cache.has_value()
          ? final_force_cache->finalize(transaction)
          : Status{StatusCode::invalid_plan, kProductBinding};
  // A prepared transaction freezes the pending cache identity.  Once its
  // no-fail commit/reject has run, FinalForceCache::finalize is therefore a
  // mechanical publication/discard and cannot legitimately fail.
  assert(static_cast<bool>(finalized));
  static_cast<void>(finalized);
  pending_force_cache = false;
}

void ProductDriver::Impl::commit_pending_attempt_side_state() noexcept {
  // The pressure-reference scalar is part of the same accepted physical
  // state as p, h, rho, T, U, and the final mass flux.  A successful
  // transaction must therefore have carried the terminal audit authority,
  // rather than rotating an unbound side-channel double.
  assert(pending_pressure_reference.valid());
  enthalpy_ghosts.previous = enthalpy_ghosts.accepted;
  enthalpy_ghosts.accepted = trial_enthalpy_ghost;
  // The old accepted T halo rotates with that exact state. The newly
  // accepted T is exchanged and authorized at the next stage 10.
  temperature_ghosts.previous = temperature_ghosts.accepted;
  temperature_ghosts.accepted = {};
  for (std::size_t index = 0U; index < species_ghosts.size(); ++index) {
    species_ghosts[index].previous = species_ghosts[index].accepted;
    species_ghosts[index].accepted = trial_species_ghosts[index];
  }
  for (std::size_t index = 0U; index < passive_ghosts.size(); ++index) {
    passive_ghosts[index].previous = passive_ghosts[index].accepted;
    passive_ghosts[index].accepted = trial_passive_ghosts[index];
  }
  previous_pressure_reference = pressure_reference;
  pressure_reference = pending_pressure_reference.value;
  pressure_correction_warm_start_valid =
      plan.implementation_->time.spec().scheme != TimeScheme::cn_be;
  balance_history = pending_balance;
  plan.implementation_->esf.commit();
  if (plan.implementation_->spray.enabled()) {
    plan.implementation_->spray.commit();
    closed_mass_target = pending_closed_mass_target;
  }
  clear_pending_attempt_side_state();
}

// Only a reviewed, matching pair of certificates reaches this no-fail boundary.
void ProductDriver::Impl::commit_step(PreparedAttemptFinish& attempt,
                                      PreparedTimeFinish& clock) noexcept {
  transaction.commit_accept(attempt);
  time.commit_accept(clock);
  finalize_pending_force_cache();
  commit_pending_attempt_side_state();
}

void ProductDriver::Impl::discard_step(PreparedAttemptFinish& attempt) noexcept {
  transaction.commit_reject(attempt);
  finalize_pending_force_cache();
  discard_pending_attempt_side_state();
}

bool ProductDriver::initialized() const noexcept {
  return implementation_ != nullptr && implementation_->initialized;
}

double ProductDriver::pressure_reference() const noexcept {
  return implementation_ == nullptr ? 0.0
                                    : implementation_->pressure_reference;
}

double ProductDriver::closed_mass_target() const noexcept {
  return implementation_ == nullptr ? 0.0
                                    : implementation_->closed_mass_target;
}

}  // namespace hundun
