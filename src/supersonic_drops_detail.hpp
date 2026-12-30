// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "supersonic_case_detail.hpp"
#include "supersonic_source_detail.hpp"
#include "spray_detail.hpp"
#include "spray_block_detail.hpp"

namespace hundun::detail {
// Fixed-mesh adapter. All injection, motion, event, film, deposition and
// migration work belongs to ProductSpray, as in the pressure-based driver.
class GasDrops final : public GasSource {
public:
  explicit GasDrops(GasRun &flow) : run_(flow) {}
  Status configure(const std::filesystem::path &);
  Status bind();
  Status prepare(Span<const GasFace>, Span<GasConserved>,
                 double, GasStepReport &) noexcept override;
  void discard() noexcept override { parcels.discard(); }
  void commit() noexcept override;
  metric::BlockCloud blocks;
  ProductSpray parcels;
  std::uint64_t step{};
private:
  GasRun &run_;
  std::vector<double> data_, fractions_;
  std::vector<FieldView> fields_;
  std::vector<RemoteDonorFieldSpec> halo_;
  double reference_{};
  std::uint64_t sequence_{};
};
} // namespace hundun::detail
