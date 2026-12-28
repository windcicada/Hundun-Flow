// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "supersonic_step.hpp"

namespace hundun::detail {
// The last RK stage is still a candidate. A source gets native gas faces
// and can change its conserved state before the second chemical half-step.
// Only the driver of an accepted step can publish its own history.
class GasSource {
public:
  virtual ~GasSource() = default;
  virtual Status prepare(Span<const GasFace>, Span<GasConserved>,
                         double dt, GasStepReport &) noexcept = 0;
  virtual void discard() noexcept = 0;
  virtual void commit() noexcept = 0;
};

class GasSourceTrial {
public:
  explicit GasSourceTrial(GasSource *source) : source_(source) {}
  GasSourceTrial(const GasSourceTrial &) = delete;
  GasSourceTrial &operator=(const GasSourceTrial &) = delete;
  ~GasSourceTrial() { if (source_) source_->discard(); }
  void commit() noexcept {
    if (source_) source_->commit();
    source_ = nullptr;
  }
private:
  GasSource *source_;
};
} // namespace hundun::detail
