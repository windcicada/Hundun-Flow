// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "flow_block_flux_detail.hpp"
#include "flow_block_wall_detail.hpp"
#include "flow_block_defect_detail.hpp"
#include "flow_inlet_schur_detail.hpp"

namespace hundun::detail {

// Stack-owned by a single implicit stage. Only valid complete residuals
// supply the denominator. A predictor never reads or changes this history.
struct BlockForcing {
  double previous{},recent{};
  bool full{};
};

struct OpeningAudit;
class IntervalGuard;
Status check_segment(GasRun&,double,unsigned);

// All trial state is member-owned. The solver, halo topology and Krylov
// vectors live as long as the grid. A rejected time step cannot update
// the accepted conserved fields, boundary ledger or chemistry sources.
struct BlockProjection {
  metric::BlockLinear matrix;
  metric::PressureSlopes slopes;
  metric::WallTraces walls;
  metric::GradientAxes axes;
  std::vector<metric::BlockRow> rows;
  std::vector<double> p,rhs,increment,y,stage;
  std::vector<Real3> grad,load;
  std::vector<metric::Predictor> velocity;
  metric::Workspace work;
  std::vector<metric::Signal> advective;
  // Owned by the projection only during an enlarged step with fixed
  // supply. Empty on every ordinary attempt, including smaller retries.
  std::vector<unsigned char> opening_band;
  bool opening_veto{};
  OpeningAudit* passive{};

  explicit BlockProjection(MPI_Comm comm,const BlockRun& s,std::size_t ns,bool observe,bool midpoint)
    :matrix(comm,s.mesh.grid,s.mesh.join,s.wet),axes(s.mesh.grid),
     rows(s.wet.size()),p(s.face.size()),
     rhs(rows.size()),increment(rows.size()),y(ns),stage(midpoint?p.size():0),
     grad(p.size()),load(rows.size()),
     velocity(p.size()),advective(observe?rows.size():0) {}

  // Extra storage is allocated only for the multistage pressure method.
  GasBuffer known,endpoint;
  IntervalGuard* interval{};
  std::vector<double> first;
  // The slow arrays hold signed high-order advective excesses. Reuse
  // slot zero at level two only after building the fixed right hand side.
  std::vector<double> second,slow[2],implicit;
  unsigned level_id{};
  BlockDefect defect;
  block_tangent::InletSchur inlet;
  std::size_t columns{};
  double guard{};
  bool replaying{};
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
  Status correct(GasRun& a,bool seed=false,BlockForcing* forcing=nullptr);
  // A non-null lifted_prepare_s defers the donor halo and reconstruction
  // until the cell velocities carry the same impulse as the face predictor.
  bool assemble(GasRun& a,double dt,bool corrected=false,bool inner=false,
                double* excess=nullptr,double* lifted_prepare_s=nullptr,
                bool prepared_seed=false);
  Status combine(GasRun& a,const GasConserved* from,double dt);
  Status trial(GasRun& a,const GasConserved* base,double h,double dt,unsigned index,
               bool* rebuild=nullptr,double* excess=nullptr);
};

}  // namespace hundun::detail
