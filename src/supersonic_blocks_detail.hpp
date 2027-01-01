// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "discrete_gradient_detail.hpp"
#include "flow_block_limit_detail.hpp"
#include "io_block_plan_detail.hpp"
#include "io_mesh_blocks_detail.hpp"
#include "supersonic_case_detail.hpp"
#include "supersonic_metric_detail.hpp"
#include "supersonic_sweep_detail.hpp"
#include "supersonic_viscous_detail.hpp"

#include <utility>

namespace hundun::detail {

void allocate_block_ledger(GasRun& run);
Status load_block_values(GasRun& run);
struct PhysicalPart;
Status load_block_physical(GasRun& run,const PhysicalPart& part);
struct PhysicalManifest;
Status load_block_parcels(GasRun& run,const PhysicalManifest& source);
Status seed_blocks(GasRun& run,IoFailureContext& failure);

// Keep local states dense, with the same species order and units as the
// Cartesian solver. Only reconstructed face data occupy the halo slots.
struct GasBuffer {
  std::vector<GasConserved> cells;
  std::vector<double> partial;

  void allocate(std::size_t size,std::size_t ns) {
    cells.resize(size);
    partial.resize(size*ns);
    for(std::size_t i=0;i<size;++i)
      cells[i].species_density={ns?partial.data()+i*ns:nullptr,ns};
  }
  void commit(GasRun& a) noexcept {
    cells.swap(a.states);
    partial.swap(a.densities);
  }
};

struct BlockRun;
struct BlockProjection;
struct BlockSamples;

Status restore_blocks(GasRun& a,const GasConserved* src,bool initial=false);
Status restore_iterate(GasRun& a,bool thermal);
void exchange_block_states(GasRun& a);
void prepare_block_convection(GasRun& a);
bool reconstruct_blocks(GasRun& a,bool transport=true);
Status allocate_projection(GasRun& a);
Status project_blocks(GasRun& a,const GasConserved* from,double dt);

inline void block_inward(GasStepReport& step,std::size_t slot,const GasFlux& f,double area,double weight) {
  const double scale=-area*weight;
  step.ports[slot].add(area*weight,scale*f.mass);
  accumulate_flux(step.port_exchange.row(slot),scale,f);
}

struct BlockSlopes {
  // Local wet cells followed only by the wet neighbours of shared faces.
  std::vector<metric::Stencil> stencil;
  std::vector<Real3> gradients;
  std::vector<double> bound,molar_mass,eddy;
  metric::Workspace halo;
  std::size_t width{}; // velocity, T, p, independent X or Y, optional LES Y
  bool mixture{};
  bool allocate(BlockRun& s,const GasTransport& tr,std::size_t ns);
  bool mixing(MPI_Comm comm,BlockRun& s,const GasTransport& tr,const GasConserved* state);
  bool prepare(MPI_Comm comm,const BlockRun& s,const GasTransport& tr,bool velocity_only=false);
  metric::ViscousCell view(const BlockRun& s,int p) const noexcept;
  bool estimate(const BlockRun& s,const GasTransport& tr,int p,double& rate) const noexcept;
  bool interior(const BlockRun& s,const SupersonicGas& gas,GasTransport& tr,
                const metric::Panel& f,GasFlux& flux,double& rate) const noexcept;
  bool wall(const BlockRun& s,GasTransport& tr,const metric::Panel& f,
            Real3 n,GasFlux& flux,double& rate) const noexcept;
};

// Independent maxima. Always combine transport and diffusion in the
// SAME cell before reducing: their fastest cells need not coincide.
struct BlockRates {
  double full{},transport{},wave{},diffusion{},guard{};

  void observe(double sound_and_flow,double flow,double diff) noexcept {
    full=std::max(full,sound_and_flow+diff);
    transport=std::max(transport,flow+diff);
    wave=std::max(wave,sound_and_flow);
    diffusion=std::max(diffusion,diff);
  }
};

// Local work for all attempts at one step. Report after the advance
// clock stops. A collective wait is included in the elapsed half-step.
struct BlockCost {
  struct Half {
    double local{},sync{};
    std::uint64_t active{},below{},calls{},equal{},hits{};
    ProgressWork progress{};

    // Count actual fresh evaluations on the rank doing the integration,
    // including failed batches. extra_rhs is a subset of calls.
    void observe(const GasReaction& r) noexcept {
      if(!r.progress()) return;
      const auto work=r.progress_work();
      progress.checked+=work.checked;
      progress.accepted+=work.accepted;
      progress.retried+=work.retried;
      progress.extra_rhs+=work.extra_rhs;
    }

    void add(const GasReactionReport& before,const GasReactionReport& after) noexcept {
      active+=after.active-before.active;
      below+=after.low-before.low;
      calls+=after.evaluations-before.evaluations;
      equal+=after.reused-before.reused;
    }
  };
  Half chemistry[2]{};
  double prepare{},full{},inner{},trial{},linear{};
  std::uint64_t hits{};
  std::uint64_t eos_checked{},eos_reused{};
  std::uint64_t thermal_guesses{},thermal_fallbacks{};
};

struct BlockChemistry;
struct BlockEndpoint;
// Owner wet slots selected by screen(), valid until the next chemical half.
Span<const std::size_t> reaction_sites(const BlockChemistry& batch) noexcept;
Status distribute_reaction(GasRun& a,const GasConserved* from,GasBuffer& into,double dt,
                           Span<const double> eddy,unsigned half);
struct BlockRun {
  BlockCost cost{};
  std::shared_ptr<BlockChemistry> chemistry;
  BlockRates projected{};
  std::vector<double> step_pressure;  // last accepted absolute Pa, wet slots, unchanged on retry
  metric::Mesh mesh;
  metric::Selection ports;
  std::vector<int> wet,slot;
  std::size_t slots{};
  std::vector<GasFace> face;
  std::vector<double> fractions,rates;
  std::vector<metric::Signal> signals;
  metric::GasWork work;
  std::array<unsigned long long,4> exits{};
  BlockSlopes slopes;
  std::shared_ptr<BlockProjection> projection;
  std::shared_ptr<BlockSamples> pdf;
  GasBuffer stage,split;
  std::shared_ptr<BlockEndpoint> endpoint; // single-use spatial rates, never checkpointed
  explicit BlockRun(metric::Mesh grid) : mesh(std::move(grid)) {}
};
inline ReactionSite block_reaction_site(const GasRun& a,std::size_t i) {
  const auto& mu=a.blocks->slopes.eddy;
  return {a.input.grid.transport,a.volumes[i],a.states[i].density,mu.empty()?0.:mu[i]};
}
}  // namespace hundun::detail
