// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "supersonic_case_detail.hpp"
#include "mesh_block_detail.hpp"
#include "supersonic_stage_detail.hpp"

#include <AMReX_AmrCore.H>
#include <AMReX_BoxIterator.H>
#include <AMReX_MultiFab.H>
#include <AMReX_FluxRegister.H>
#include <AMReX_iMultiFab.H>

namespace hundun::detail {
namespace ax=amrex;
static_assert(AMREX_SPACEDIM==3 && sizeof(ax::Real)==sizeof(double));

inline Int3 tuple(const ax::IntVect& v) { return {v[0],v[1],v[2]}; }
inline Real3 spacing(const ax::Geometry& g) {
  return {g.CellSize(0),g.CellSize(1),g.CellSize(2)};
}
inline MeshBlock block_view(const ax::Box& valid,const ax::Box& storage,const ax::Geometry& g) {
  return {tuple(valid.smallEnd()),tuple(valid.size()),tuple(storage.smallEnd()),tuple(storage.size()),
          {g.ProbLo(0),g.ProbLo(1),g.ProbLo(2)},spacing(g)};
}
inline GasConserved cell(const ax::Array4<const double>& a,const ax::IntVect& i,
                         Span<double> species) {
  for(std::size_t k=0;k<species.size;++k) species.data[k]=a(i,5+int(k));
  return {a(i,0),{a(i,1),a(i,2),a(i,3)},a(i,4),species};
}

struct GasLevel {
  ax::MultiFab state,work[2],flux[3],reacted;
  bool after_reaction{};
  ax::iMultiFab bad;
  std::array<std::unique_ptr<ax::iMultiFab>,3> owner;
  ax::MultiFab& stage(unsigned s) { return s?work[(s-1)%2]:(after_reaction?reacted:state); }
  void define(const ax::BoxArray&,const ax::DistributionMapping&,const ax::Geometry&,int,int);
};

class GasHierarchy final : public ax::AmrCore {
 public:
  explicit GasHierarchy(GasRun&);
  Status start();
  Status restore(const std::filesystem::path& path,ApplicationRunReport& report);
  Status checkpoint(const std::filesystem::path& path,ApplicationRunReport& report) const;
  Status advance(double,std::uint64_t);
  Status write(const ApplicationRunOptions&,ApplicationRunReport&,bool,bool,bool,bool);
  std::vector<double> inventory(unsigned stage=0);

 private:
  GasRun& run;
  GasCase& input;
  const int width,halo;
  std::array<GasLevel,2> levels;
  ax::iMultiFab leaf;
  std::unique_ptr<ax::FluxRegister> correction;
  double sync_seconds{};
  std::vector<double> before_sync, after_sync;
  std::vector<GasConserved> reactors;
  std::vector<double> composition;
  bool chemistry(double dt,bool first);
  void interfaces();
  bool synchronize();
  void accumulate(int lev,GasStage clock);
  void average(unsigned stage);
  double ceiling(unsigned stage);
  std::vector<GasFace> traces;
  std::vector<double> fractions,scratch;
  std::uint64_t attempts{}, replays{};
  std::uint64_t revision{};
  std::vector<unsigned> retention;
  double regrid_seconds{},collective_seconds{},max_reduce_seconds{},peak_batch_seconds{};
  double leaf_steps{},cell_steps{};
  void reduction(double started);
  std::string changes;
  Status adapt(std::uint64_t step,double time);
  ax::MultiFab previous;
  bool indicators(ax::MultiFab& features,ax::MultiFab& mean_pressure);
  void allocate(GasLevel&,int,const ax::BoxArray&,const ax::DistributionMapping&);
  double communication{}, flux_seconds{}, advance_seconds{}, io_seconds{};
  void MakeNewLevelFromScratch(int,double,const ax::BoxArray&,const ax::DistributionMapping&) override;
  void MakeNewLevelFromCoarse(int,double,const ax::BoxArray&,const ax::DistributionMapping&) override;
  void RemakeLevel(int,double,const ax::BoxArray&,const ax::DistributionMapping&) override;
  void ClearLevel(int lev) override;
  void ErrorEst(int,ax::TagBoxArray&,double,int) override {}
  double rate(int,unsigned);
  void fill(int,unsigned,double);
  bool faces(int,unsigned,bool,GasStage);
  bool update(int,unsigned,GasStage,bool&);
  void integrate(int,GasStage);
  void plot(const std::filesystem::path&,const ApplicationRunReport&) const;
};

}  // namespace hundun::detail
