// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "mesh_block_detail.hpp"
#include "discrete_inline_detail.hpp"

namespace hundun::detail {

// Ordered cell traces along +axis. The face lies between left and left+1.
// The owner supplies the halo. Higher-order flux splitting can consume a
// wider stencil without changing the RK update or conservative accounting.
struct GasStencil {
  Span<const GasFace> cells;
  std::size_t left{};
  unsigned axis{};
  double spacing{};
  const double* widths{};  // optional, same ordering as cells
  double limiter_length{};
};

HUNDUN_POINT double component(Real3 v, unsigned d) noexcept {
  return d == 0 ? v.x : d == 1 ? v.y : v.z;
}

unsigned muscl_trace(const SupersonicGas& gas, const GasStencil& stencil,
                     bool from_left, Span<double> fractions, GasFace& out) noexcept;

// A caller supplies ordered cell averages and scratch for the two traces.
// The returned per-area flux is final, including a failed-star replay.
struct GasTraces {
  GasFace left, right;
  unsigned cuts{};
  bool first_order{};
  unsigned left_cuts{};
};
inline GasTraces gas_traces(const SupersonicGas& gas,const GasStencil& stencil,
                            Span<double> yl,Span<double> yr) noexcept {
  const auto i=stencil.left;
  const auto* q=stencil.cells.data;
  GasTraces t{q[i],q[i+1]};
  const auto l=muscl_trace(gas,stencil,true,yl,t.left);
  const auto r=muscl_trace(gas,stencil,false,yr,t.right);
  if(l==8 || r==8) return {q[i],q[i+1],l+r,true};
  t.cuts=l+r;
  t.left_cuts=l;
  return t;
}

inline GasWave gas_wave(const GasControl& c,bool physical,bool marked) noexcept {
  if(marked || c.scheme==GasScheme::hlle) return GasWave::hlle;
  return c.all_speed && !physical?GasWave::all_speed:GasWave::hllc;
}

inline Status gas_interface(const SupersonicGas& gas,GasWave wave,Real3 normal,
                            const GasFace& l,const GasFace& r,bool reconstructed,
                            const GasFace& base_l,const GasFace& base_r,GasFlux& flux) noexcept {
  auto status=gas_flux(gas,wave,normal,l,r,flux);
  if(reconstructed && flux.fallback!=GasFallback::none) {
    const auto reason=flux.fallback;
    status=gas_flux(gas,GasWave::hlle,normal,base_l,base_r,flux);
    flux.fallback=reason;
  }
  return status;
}

bool sweep_contact(const GasStencil& initial, double dt, GasFlux& flux, double& pressure) noexcept;

// Linearized Euler eigensystem at one common mixture state. The entropy,
// acoustic, tangential and composition waves all have density units.
struct GasBasis {
  unsigned axis{};
  Real3 velocity{};
  double sound{}, h{}, scale{};
  Span<double> y{}, beta{};

  bool build(const ThermodynamicsPlan& plan,const GasFace& l,const GasFace& r,
             unsigned d,Span<double> work) noexcept;
  void project(double* values) const noexcept;
  void restore(double* values) const noexcept;
};

enum class TenoChoice { smooth, selected, compression, material, outflow, invalid };
// A scalar characteristic wave and a normalized vector of state
// variables use the same TENO criterion. The latter sums indicators
// before selection to avoid isolated extrema switching the entire face.
struct TenoSensor {
  double left{},middle{},right{};
  void add(const double* samples,double reference,std::size_t stride=1) noexcept;
  unsigned mask() const noexcept;
};
inline std::size_t teno_storage(std::size_t ns) noexcept { return 11*(5+ns); }
TenoChoice teno_flux(const SupersonicGas& gas,const GasStencil& line,
                     Span<double> work,GasFlux& flux,const double* correction=nullptr) noexcept;

}  // namespace hundun::detail
