// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "flow_block_flux_detail.hpp"

namespace hundun::detail {

// All trial state is member-owned. The solver, halo topology and Krylov
// vectors live as long as the grid. A rejected time step cannot update
// the accepted conserved fields, boundary ledger or chemistry sources.
struct BlockProjection {
  metric::BlockLinear matrix;
  metric::PressureSlopes slopes;
  metric::GradientAxes axes;
  std::vector<metric::BlockRow> rows;
  std::vector<double> p,rhs,increment,y,stage;
  std::vector<Real3> grad,load;
  std::vector<metric::Predictor> velocity;
  metric::Workspace work;
  std::vector<metric::Signal> advective;

  explicit BlockProjection(MPI_Comm comm,const BlockRun& s,std::size_t ns,bool observe,bool midpoint)
    :matrix(comm,s.mesh.grid,s.mesh.join,s.wet),axes(s.mesh.grid),
     rows(s.wet.size()),p(s.face.size()),
     rhs(rows.size()),increment(rows.size()),y(ns),stage(midpoint?p.size():0),
     grad(p.size()),load(rows.size()),
     velocity(p.size()),advective(observe?rows.size():0) {}

  // Extra storage is allocated only for the multistage pressure method.
  GasBuffer known;
  std::vector<double> first;
  // One signed transport divergence per wet cell, in integrated units.
  // Component zero holds the unsigned diffusion bound (zero mass flux).
  std::vector<double> deferred;
  std::vector<unsigned char> reduced;
  std::uint64_t wave_faces{},blended_faces{},low_faces{},shared_waves{},tails{};
  bool failed{};
  std::array<unsigned long long,4> exits{};

  Status integrate(GasRun& a,const GasConserved* from,double dt);
  PortExchange accepted;
  std::vector<PortFlow> ports;

  Status stages(GasRun& a,const GasConserved* from,double dt);
  Status predict(GasRun& a,double h);
  Status correct(GasRun& a);
  bool assemble(GasRun& a,double dt,bool corrected=false,bool inner=false);
  Status trial(GasRun& a,const GasConserved* base,double h,double dt,unsigned index,
               bool* rebuild=nullptr);
};

}  // namespace hundun::detail
