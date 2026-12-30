// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "supersonic_step.hpp"
#include "bc_solid_detail.hpp"

#include <optional>

namespace hundun::detail {
class GasMechanism;

// Difference across a face along its positive physical normal. Each
// stored scalar occupies a pair of physical derivatives (x, y).
struct GasDerivative {
  double spacing{},weight{},gx{},gy{};
  const double* left{};
  const double* right{};
  bool mapped() const noexcept { return left!=nullptr; }
  double operator()(std::size_t k,double jump) const noexcept {
    double slope=jump/spacing;
    if(!left) return slope;
    auto mean=[&](std::size_t i) { return (1.-weight)*left[i]+weight*right[i]; };
    return slope+gx*mean(2*k)+gy*mean(2*k+1);
  }
};

struct GasNeighbor {
  Real3 velocity{};
  double width{};
  std::size_t index{};
  const GasPort* port{};
};

double mean_mass(const GasFace& q,const std::vector<double>& weights) noexcept;

struct GasWallFace {
  Real3 traction{}; // shear on the gas in Cartesian coordinates
  double heat{},rate{},stress{},friction{},y_plus{},temperature{},height{};
  unsigned iterations{};
};

// One per domain. All states use the independent species order and closure last.
struct GasTransport {
  TransportPlan material;
  GasMechanism* mechanism{};
  TurbulencePlanSpec turbulence{TurbulenceKind::none};
  bool track_energy{};
  std::vector<double> eddy;
  // Fixed species table and real mechanism use different property
  // providers. A common Sc can also be used with local mixture mu and k.
  std::vector<double> inverse_sc;
  std::optional<double> molecular_schmidt;
  std::vector<double> composition, mass_flux;
  std::vector<std::array<double,9>> gradient;
  std::vector<double> scalar_slopes; // T, X (mixture) or Y (Schmidt), p
  std::vector<double> mass_slopes;   // Y only for mixture diffusion with SGS
  std::array<std::vector<GasWallFace>,6> wall_faces;
  bool wall_model{};
  GasDiffusionReport stage{};
  WallMap internal;
  std::vector<double> stage_heat_w;
  std::vector<bool> on_wall;

  bool mixture_diffusion() const noexcept {return mechanism && !molecular_schmidt;}
  Status properties(double p,double t,Span<const double> y,
                    MolecularTransportState& value,double& rho) const noexcept;
  bool les() const noexcept {return turbulence.kind!=TurbulenceKind::none;}
  bool before_cfl() const noexcept {return les() || wall_model;}
  Status allocate_walls(const GasGrid& grid,std::size_t count);
  Status sample_walls(const SupersonicGas& gas,const GasGrid& grid,
                      const GasFace* cells) noexcept;
  double wall_rate(const GasGrid& grid,std::size_t i) const noexcept;
  const GasWallFace& wall_at(const GasGrid& grid,std::size_t i,unsigned side) const noexcept;
  Status rate(const GasGrid& grid,const GasFace& q,double& result,std::size_t i) noexcept;
  Status subgrid(const GasGrid& grid,const GasFace* cells,
                 Span<const std::size_t> selected={}) noexcept;
  double eddy_limit(const GasGrid& grid,std::size_t i) const noexcept;
  void power(double area,const GasFace& a,const GasFace& b,Real3 normal,
             int side,const GasFlux& flux) noexcept;
  void channel_slopes(const GasGrid& grid,const GasFace* cells,std::size_t i,
                      unsigned d,const GasNeighbor& left,const GasNeighbor& right) noexcept;
  GasDerivative channel_flux(const GasGrid& grid,const GasFace* cells,std::size_t l,
                             std::size_t r,unsigned d,int side,const GasPort& port,
                             Real3 n,double* velocity,double* strain) const noexcept;
  // An overlapping Cartesian block can restrict gradients to its cells
  // plus their face neighbours. The caller supplies all adjacent states.
  Status prepare(const GasGrid& grid,const GasFace* cells,unsigned level,
                 Span<const std::size_t> selected={}) noexcept;
  Status add(const SupersonicGas& gas,const GasGrid& grid,const GasFace* cells,
             std::size_t l,std::size_t r,unsigned axis,int side,GasFlux& flux,
             const GasPort* solid) noexcept;
  void integrate(double weight,GasDiffusionReport& result) const noexcept;
};

}  // namespace hundun::detail
