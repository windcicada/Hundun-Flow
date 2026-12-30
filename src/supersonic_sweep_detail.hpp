// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "mesh_block_detail.hpp"
#include "discrete_inline_detail.hpp"

#include <cmath>

namespace hundun::detail {

HUNDUN_POINT bool gas_wall(GasPortKind kind) noexcept {
  return kind==GasPortKind::slip || kind==GasPortKind::no_slip;
}

Status drive_port(const ThermodynamicsPlan& gas,double time_s,GasPort& port) noexcept;

bool imposed_inlet(const GasPort& port,unsigned axis,int side) noexcept;

HUNDUN_POINT GasFace reflect_normal(GasFace face,unsigned d) noexcept {
  auto& v=face.velocity;
  (d==0?v.x:d==1?v.y:v.z)*=-1.;
  return face;
}

Status wall_flux(const ThermodynamicsPlan* gas,const GasFace& trace,unsigned axis,
                 int side,GasFlux& flux,std::uint64_t& tails) noexcept;

// Outward unit normal from gas into a stationary wall. The global momentum
// flux already points outward. The gas update subtracts area * flux / volume.
Status wall_flux(const ThermodynamicsPlan* gas,const GasFace& trace,Real3 outward,
                 GasFlux& flux,std::uint64_t& tails) noexcept;

// Source of convected material on the two boundary traces. A prescribed
// inlet supplies both. Re-entry uses the reference only on the exterior.
enum class PortMaterial { interior, prescribed, split };
Status gas_boundary(const SupersonicGas& gas, const GasPort& port, unsigned axis,
                    int side, const GasFace& cell, GasFace& left, GasFace& right,
                    PortMaterial* origin=nullptr) noexcept;

// Physical flux per unit area along the positive axis. The impedance
// estimate is used only by the symmetric pressure correction.
struct GasOpening {
  GasFlux flux{};
  Real3 donor{};
  double response{};  // rho*a^2 du_n / dp_i [m/s]
  double velocity{};  // interior normal component along the positive axis
  PortMaterial origin{PortMaterial::interior};
  GasFace* traces{};  // optional ordered pair for collocated pressure and stage bounds
};
// Stage density and outward momentum density before this port acts.
struct PortBalance {
  double density, momentum, scale;  // kg/m^3, kg/(m^2 s), theta dt A/V
};
Status gas_opening(const SupersonicGas&,const GasPort&,unsigned axis,int side,
                   const GasFace&,Real3 velocity,double pressure_change,GasOpening&,
                   const PortBalance* balance=nullptr) noexcept;
inline bool fixed_static(const GasPort& port) noexcept {
  return port.kind==GasPortKind::pressure_outlet && port.isentropic;
}

// Check only the incident state. This is never an extra transport update.
Status check_static(const SupersonicGas&,const GasPort&,unsigned,int,const GasConserved&,
                    Span<double>,double slope=0.) noexcept;
Status static_planes(const SupersonicGas&,const GasGrid&,const GasConserved*,Span<double>) noexcept;
Status acoustic_rate(const SupersonicGas&,const GasGrid&,const GasFace*,
                     Span<double> work,double& rate) noexcept;

inline void accumulate_flux(double* to,double scale,const GasFlux& f) noexcept {
  to[0] += scale*f.mass;
  to[1] += scale*f.momentum.x;
  to[2] += scale*f.momentum.y;
  to[3] += scale*f.momentum.z;
  to[4] += scale*f.energy;
  for(std::size_t k=0;k<f.species.size;++k)
    to[5+k] += scale*f.species.data[k];
}

inline double gas_volume(const GasGrid& grid, std::size_t i) noexcept {
  const auto h=grid.size(i);
  const auto a=grid.area_m2.data;
  return a ? h.x*0.5*(a[i]+a[i+1]) : h.x*h.y*h.z;
}

// Use the same two widths on both sides of an internal face. Dividing
// each cell's volume by its normal width can round differently.
inline double gas_area(const GasGrid& grid,std::size_t i,unsigned d) noexcept {
  const auto h=grid.size(i);
  if(!grid.widths.data) return MeshBlock{{},grid.cells,{},grid.cells,{},h}.area(d);
  return d==0?h.y*h.z:d==1?h.x*h.z:h.x*h.y;
}

// A mapped y face has positive area vector (-s,1,0)*dx*dz. Work in
// its orthonormal frame for the characteristic traces and Riemann solve.
struct GasFrame {
  double c{1.},s{};
  explicit GasFrame(double slope) noexcept {
    if(slope!=0.) {
      c=1./std::sqrt(1.+slope*slope);
      s=slope*c;
    }
  }
  Real3 local(Real3 v) const noexcept {
    return {c*v.x+s*v.y,c*v.y-s*v.x,v.z};
  }
  Real3 world(Real3 v) const noexcept {
    return {c*v.x-s*v.y,c*v.y+s*v.x,v.z};
  }
  GasFace trace(GasFace q) const noexcept {
    if(s) q.velocity=local(q.velocity);
    return q;
  }
};

inline double channel_area(const GasGrid& grid,std::size_t i,unsigned d,unsigned upper) noexcept {
  const auto h=grid.size(i);
  if(d==0) {
    const auto& col=grid.columns.data[i%grid.cells.x];
    const auto j=i/grid.cells.x%grid.cells.y;
    const auto dt=grid.eta.data[j+1]-grid.eta.data[j];
    return dt*(upper?col.right:col.left)*h.z;
  }
  if(d==2) return h.x*h.y;
  const double s=grid.slope(i,upper);
  return h.x*std::sqrt(1.+s*s)*h.z;
}

struct GasSweep {
  const SupersonicGas& gas;
  const GasGrid& grid;
  const GasControl& control;
  GasStepReport& report;
  const GasFace* cells;
  const unsigned char* troubled;
  double* rates;
  double* boundary;
  Span<double> yl, yr;
  GasFlux flux;
  double* outgoing;
  double* incoming;
  unsigned stage{};
  bool replay{};
  const GasFace* initial{};
  double dt{}, wall_force{}, time_s{};
  bool reduced{};
  Span<double> stencil_work{};
  double* quadrature{};
  double* line_work{};
  GasSurfaceBudget surfaces{};
  GasWallProfiles* profiles{};
  Span<PortFlow> ports{};
  PortExchange* port_exchange{};
  double face_pressure{};
  std::uint64_t wall_tails{};

  Status run() noexcept;
  Status integrate_faces(unsigned d) noexcept;

 private:
  struct Line {
    unsigned axis;
    int count;
    std::size_t first, stride, row;
    bool periodic, lower, upper;
    const GasExchange* exchange;
    const std::uint16_t* labels;

    std::size_t at(int pos) const noexcept;
    bool full(int pos) const noexcept;
  };
  Line line_at(unsigned d,std::size_t row) const noexcept;
  Status convert_faces(unsigned d,bool to_point) noexcept;
  Status face(const Line& line,int pos,int side,const GasPort* solid=nullptr) noexcept;
  Status surface(const Line& line,int pos,int side,double area,const GasPort* solid) noexcept;
  void collect(std::size_t cell,double sign,double area) noexcept;
};

}  // namespace hundun::detail
