// SPDX-License-Identifier: Apache-2.0
#include "supersonic_transport_detail.hpp"
#include "mpi_supersonic_detail.hpp"
#include "supersonic_face_detail.hpp"
#include "supersonic_gas_detail.hpp"
#include "supersonic_sweep_detail.hpp"
#include "turb_equilibrium_detail.hpp"

#include <algorithm>
#include <cmath>

namespace hundun::detail {
namespace {
constexpr Status kWall{StatusCode::invalid_plan,879U};

struct Axis {
  std::size_t n{},stride{};
  Axis(Int3 cells,unsigned d) noexcept
      : n(d==0?cells.x:d==1?cells.y:cells.z),
        stride(d==0?1:d==1?std::size_t(cells.x):std::size_t(cells.x)*cells.y) {}
  std::size_t first(std::size_t row) const noexcept {
    return row/stride*stride*n+row%stride;
  }
  std::size_t line(std::size_t i) const noexcept {
    return i/stride/n*stride+i%stride;
  }
};

Status solve_face(GasTransport& tr,const SupersonicGas& gas,const GasPort& port,
                  unsigned side,double dx,double h,const GasFace& cell,const GasFace& sample,
                  GasWallFace& out) noexcept {
  const unsigned d=side/2;
  const auto u=sample.velocity,v=port.wall_velocity;
  const Real3 relative{d==0?0.:u.x-v.x,d==1?0.:u.y-v.y,d==2?0.:u.z-v.z};
  const double speed=std::hypot(relative.x,relative.y,relative.z);
  const auto t=sample.temperature_k,p=sample.pressure_pa;
  const auto& plan=tr.turbulence;
  const auto material=[&](double temp,WallMaterial& state) noexcept -> Status {
    double enthalpy{},cp{},r{};
    auto ok=gas.thermo().mixture_enthalpy(temp,sample.fractions,enthalpy,cp,r);
    if(!ok) return ok;
    double rho=p/(r*temp);
    MolecularTransportState m;
    ok=tr.mechanism?tr.mechanism->evaluate(p,temp,sample.fractions,m,rho):
                    tr.material.evaluate(temp,sample.fractions,m);
    if(!ok) return ok;
    state={rho,m.viscosity,m.conductivity,cp};
    return {};
  };
  WallSolution result;
  if(port.wall_law==GasWallLaw::equilibrium) {
    const WallLayer layer{h,speed,t,port.wall_temperature,plan.turbulent_prandtl};
    const auto status=equilibrium_wall(layer,material,result);
    if(!status) return status;
  } else {
    WallMaterial m;
    auto status=material(t,m);
    if(!status) return status;
    WallFunctionSample input;
    const double sign=side%2?-1.:1.;
    input.solid_to_fluid_normal={d==0?sign:0.,d==1?sign:0.,d==2?sign:0.};
    input.fluid_velocity=u;
    input.wall_velocity=v;
    input.wall_distance=h;
    input.density=m.rho;
    input.molecular_viscosity=m.mu;
    input.molecular_conductivity=m.lambda;
    input.heat_capacity=m.cp;
    input.fluid_temperature=t;
    input.wall_temperature=port.wall_temperature?port.wall_temperature:t;
    WallFunctionResult w;
    status=algebraic_wall_flux(input,plan.turbulent_prandtl,plan.turbulent_schmidt,w);
    if(!status) return status;
    const double stress=m.rho*w.friction_velocity*w.friction_velocity;
    const double lambda=m.lambda+m.rho*m.cp*w.wall_kinematic_viscosity/plan.turbulent_prandtl;
    result={stress,w.heat_flux_into_fluid,input.wall_temperature,w.friction_velocity,w.y_plus,
            speed?stress/speed:m.mu/h,port.wall_temperature?lambda/h:0.,0};
  }
  const double scale=speed?-result.stress/speed:0.;
  out.traction={scale*relative.x,scale*relative.y,scale*relative.z};
  out.heat=result.heat;
  out.stress=result.stress;
  out.friction=result.friction;
  out.y_plus=result.y_plus;
  out.temperature=result.temperature;
  out.height=h;
  out.iterations=result.iterations;
  // Estimate explicit wall response relative to the cell receiving the
  // flux, even if the matching location is farther from the wall.
  const double cv=cell.pressure_pa/((cell.gamma-1.)*cell.temperature_k*cell.density);
  out.rate=2.*std::max(result.momentum_rate,result.thermal_rate/cv)/(cell.density*dx);
  return std::isfinite(out.rate)?Status{}:Status{StatusCode::numerical_failure,879U};
}
}  // namespace

Status GasTransport::allocate_walls(const GasGrid& grid,std::size_t count) {
  wall_model=false;
  for(unsigned side=0;side<6;++side) {
    const auto& port=grid.ports[side];
    auto& plane=wall_faces[side];
    if(port.wall_law==GasWallLaw::resolved) {
      plane.clear();
      continue;
    }
    wall_model=true; // even ranks without wall faces participate in collectives
    if(port.kind!=GasPortKind::no_slip || grid.boundary[side/2]==GasBoundary::periodic ||
       (port.wall_law!=GasWallLaw::equilibrium && port.wall_law!=GasWallLaw::algebraic) ||
       !port.sample_cell || port.sample_cell>3) return kWall;
    if(grid.exchange && grid.exchange->peer(side)) {
      plane.clear();
      continue;
    }
    const Axis axis(grid.cells,side/2);
    if(axis.n<2 || (port.sample_cell>axis.n &&
       !(grid.exchange && grid.exchange->peer(side^1U)))) return kWall;
    plane.resize(count/axis.n);
  }
  return {};
}

Status GasTransport::sample_walls(const SupersonicGas& gas,const GasGrid& grid,
                                  const GasFace* cells) noexcept {
  Status status;
  for(unsigned side=0;side<6 && status;++side) {
    auto& plane=wall_faces[side];
    if(plane.empty()) continue;
    const Axis axis(grid.cells,side/2);
    for(std::size_t row=0;row<plane.size();++row) {
      const auto i=axis.first(row)+(side%2?(axis.n-1)*axis.stride:0);
      if(grid.solid(i)) {plane[row]={};continue;}
      const auto& port=grid.port(side,i);
      const auto offset=(port.sample_cell-1)*axis.stride;
      // At least two local cells on any split axis, so the third cell
      // requires at most the nearest halo of the opposite boundary.
      const auto j=port.sample_cell>axis.n?grid.exchange->ghost(side^1U,row,0):
                   side%2?i-offset:i+offset;
      if(grid.solid(j) || (port.sample_cell==3 && grid.solid(side%2?i-axis.stride:i+axis.stride))) {
        status=kWall;
        break;
      }
      const auto dx=component(grid.size(i),side/2);
      double h=(port.sample_cell-.5)*dx;
      if(grid.widths.data && port.sample_cell>1) {
        h=dx+.5*component(grid.size(j),side/2);
        if(port.sample_cell==3)
          h+=component(grid.size(side%2?i-axis.stride:i+axis.stride),side/2);
      }
      if(grid.columns.data && side/2==1) {
        // Samples lie on a logical column. Project its length onto the
        // local wall normal. The receiving volume per area is dx*cos.
        const GasFrame frame(grid.slope(i,side%2));
        auto local=port;
        local.wall_velocity=frame.local(port.wall_velocity);
        status=solve_face(*this,gas,local,side,dx*frame.c,h*frame.c,
                          cells[i],frame.trace(cells[j]),plane[row]);
        if(status) plane[row].traction=frame.world(plane[row].traction);
      } else {
        const auto width=grid.columns.data && side/2==0?
            gas_volume(grid,i)/channel_area(grid,i,0,side%2):dx;
        status=solve_face(*this,gas,port,side,width,h,cells[i],cells[j],plane[row]);
      }
      if(!status) break;
    }
  }
  return grid.exchange?grid.exchange->agree(status):status;
}

double GasTransport::wall_rate(const GasGrid& grid,std::size_t i) const noexcept {
  double rate{};
  for(unsigned side=0;side<6;++side) {
    const auto& plane=wall_faces[side];
    if(plane.empty()) continue;
    const Axis axis(grid.cells,side/2);
    if(i/axis.stride%axis.n==(side%2?axis.n-1:0))
      rate+=plane[axis.line(i)].rate;
  }
  return rate;
}

const GasWallFace& GasTransport::wall_at(const GasGrid& grid,std::size_t i,
                                        unsigned side) const noexcept {
  return wall_faces[side][Axis(grid.cells,side/2).line(i)];
}

}  // namespace hundun::detail
