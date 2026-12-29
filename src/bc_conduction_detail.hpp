// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "bc_solid_detail.hpp"
#include "flow.hpp"

namespace hundun::detail {

// Pressure-based energy operator on gas-owned Cartesian contacts. Only
// the geometric weights persist. Recompute the thermal state on recovery.
class SolidHeat {
 public:
  WallMap walls;
  Status bind(const CartesianGeometryPlan& geometry, const MeshPatch& patch,
              std::size_t species);
  Status evaluate(const TransportPlan& transport, ConstFieldView temperature,
                  Span<const PrimitiveHistory> mass) noexcept;
  void assemble(FieldView residual, FieldView diagonal, ConstFieldView cp,
                double response) const noexcept;
  void add_rate(FieldView rate) const noexcept;
  double power() const noexcept;
  std::size_t bytes() const noexcept;

 private:
  struct Contact {
    Int3 cell;
    double area{}, distance{}, volume{}, watts{}, slope{};
  };
  std::vector<Contact> contacts_;
  std::vector<double> mass_;
};
}  // namespace hundun::detail
