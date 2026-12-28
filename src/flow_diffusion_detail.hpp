// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "chem_material_detail.hpp"
#include "flow.hpp"

#include <array>
#include <vector>

namespace hundun {
class EBTopology;

namespace detail {

// One snapshot of the physical species fluxes at the transport target.
// The CN/BE solver keeps this snapshot across reaction and energy assembly.
// Its molecular/SGS matrix is a search operator, never a second flux.
class GasDiffusion {
 public:
  static bool workspace_bytes(std::size_t face_count, std::size_t independent,
                              std::size_t& bytes) noexcept;
  Status bind(GasPhaseView gas, const SpeciesEquationPlan& species,
              const CartesianKernelPlan& kernels, Int3 global,
              const std::array<bool,3>& periodic, const EBTopology* topology);
  Status update(const EquationStateView& state, const EquationMaterialView& material) noexcept;
  bool matches(const CartesianKernelPlan& kernels, std::size_t count) const noexcept {
    return ready_ && kernels_==&kernels && composition_.size()==count;
  }
  std::array<ConstFaceFieldView,3> faces(std::size_t k) const noexcept {
    std::array<ConstFaceFieldView,3> result{};
    for (unsigned a=0; a<3; ++a) result[a]=as_const(view_[a][k]);
    return result;
  }
  double flux(std::size_t k, CartesianAxis axis, Int3 face) const noexcept {
    return view_[static_cast<unsigned>(axis)][k].unchecked(face);
  }
  // Net inflow of species k, kg/(m^3 s).
  double source(std::size_t k, Int3 cell) const noexcept;
  double temperature(CartesianAxis axis, int normal, double lo, double hi) const noexcept;

  struct Summary {
    double max_raw_sum{}, max_defect{}, max_mass_flux{};
    std::uint64_t faces{};
  };
  const Summary& summary() const noexcept { return summary_; }

 private:
  Status evaluate(const EquationStateView& state, const EquationMaterialView& material,
                  unsigned a, Int3 face) noexcept;

  GasPhaseView gas_{};
  const CartesianKernelPlan* kernels_{};
  double sc_t_{};
  bool ready_{};
  Summary summary_{};
  std::array<std::vector<Int3>,3> fluid_;
  std::array<std::vector<double>,3> mass_;
  std::array<std::vector<FaceFieldView>,3> view_;
  std::vector<ConstFieldView> composition_;
  std::vector<double> weights_, left_, right_, mean_, raw_, diffusion_, query_y_, query_d_;
};

}  // namespace detail
}  // namespace hundun
