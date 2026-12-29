// SPDX-License-Identifier: Apache-2.0
#include "supersonic_blocks_detail.hpp"
#include "data_case_hash_detail.hpp"
#include "io_output_detail.hpp"

#include <algorithm>
#include <cstdio>

namespace hundun::detail {
namespace {
constexpr Status kBlocks{StatusCode::invalid_case,880U};

void allocate(GasRun& a) {
  auto& state=*a.blocks;
  const auto& grid=state.mesh.grid;
  const auto& c=a.input;
  const auto ns=c.gas.thermo().independent_species_count();
  const auto& n=grid.n;
  a.patch.cells={n[0],n[1],n[2]};
  state.slot.resize(grid.node.size(),-1);
  state.face.resize(grid.node.size());
  case_input::Hash64 hash;
  grid.each([&](int p,int,int,int) {
    if(!grid.wet[p]) return;
    hash.integer(p);
    state.slot[p]=int(state.wet.size());
    state.wet.push_back(p);
    a.volumes.push_back(grid.volume[p]);
  });
  a.wet_identity=hash.finish();
  const auto count=state.wet.size();
  state.stage.allocate(count,ns);
  state.stage.commit(a);
  state.stage.allocate(count,ns);
  if(c.grid.reaction) state.split.allocate(count,ns);
  state.fractions.resize(ns*count);
  state.signals.resize(count);
  state.rates.resize((5+ns)*count);
  const auto& source=c.regions.front().state;
  for(auto& cell:a.states) {
    const auto partial=cell.species_density;
    cell=source;
    cell.species_density=partial;
    if(ns) std::copy_n(source.species_density.data,ns,partial.data);
  }
  auto& ledger=a.ledger;
  ledger.boundary.resize(5+ns);
  if(c.grid.reaction) ledger.production.resize(ns);
  ledger.roundoff.resize(ledger.boundary.size()+1+ledger.production.size());
  integrate_gas(a,ledger.initial);
}

Status describe(const GasRun& a) {
  const auto& s=*a.blocks;
  std::uint64_t wet=s.wet.size();
  if(MPI_Allreduce(MPI_IN_PLACE,&wet,1,MPI_UINT64_T,MPI_SUM,a.comm)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,880U};
  if(!wet) return kBlocks;
  if(a.rank) return {};
  std::fprintf(stdout,"GAS mesh=decomp ranks=%d wet=%llu order=1 wall_flux=thermal\n",
               a.size,static_cast<unsigned long long>(wet));
  for(std::size_t i=0;i<s.ports.totals.size();++i) {
    const auto& t=s.ports.totals[i];
    std::fprintf(stdout,"GAS zone=%s wet=%llu active=%llu area_m2=%.17g reference_kg_s=%.17g\n",
                 a.input.blocks->zones[i].name.c_str(),
                 static_cast<unsigned long long>(t.candidates),
                 static_cast<unsigned long long>(t.active),t.area,t.reference_in_kg_s);
  }
  return {};
}
}  // namespace

Status initialize_blocks(GasRun& a,const ApplicationRunOptions& options,
                         ApplicationRunReport& report) {
  if(options.visit_format!=VisitFormat::legacy_binary) {
    if(!a.rank) std::fprintf(stderr,"GAS decomp grids require legacy binary VisIt output\n");
    return kBlocks;
  }
  const auto& plan=*a.input.blocks;
  if(!plan.matches(a.comm)) {
    if(!a.rank) std::fprintf(stderr,"GAS check partition count, grid files and surface against prepared inputs\n");
    return kBlocks;
  }
  report.failure_phase=ApplicationFailurePhase::initialize;
  auto status=output_collective_stage(a.comm,[&]() -> Status {
    try {
      auto grid=metric::read_blocks(a.comm,plan.files.decomp,plan.files.surface);
      a.blocks=std::make_shared<BlockRun>(std::move(grid));
    } catch(const std::runtime_error& e) {
      if(!a.rank) std::fprintf(stderr,"GAS mesh: %s\n",e.what());
      return kBlocks;
    }
    return {};
  });
  if(!status) return status;
  status=output_collective_stage(a.comm,[&]() -> Status {
    try {
      auto& b=*a.blocks;
      b.wall=plan.wall;
      b.ports.bind(a.comm,b.mesh.grid,plan.zones);
    } catch(const std::exception& e) {
      if(!a.rank) std::fprintf(stderr,"GAS zones: %s\n",e.what());
      return kBlocks;
    }
    // Reserve the usual six Cartesian codes; all physical markers and
    // the remaining walls get distinct names after these entries.
    a.input.grid.port_count=7+plan.zones.size();
    allocate(a);
    const auto* tr=a.input.grid.transport;
    if(tr && !a.blocks->slopes.allocate(*a.blocks,*tr,a.input.names.size()-1)) return kBlocks;
    return {};
  });
  if(!status) return status;
  status=describe(a);
  if(!status) return status;
  if(!options.restart_directory.empty()) {
    report.failure_phase=ApplicationFailurePhase::restart_load;
    status=read_gas_restart(a,options.restart_directory,report);
    if(!status) return status;
  }
  return output_create_directory(a.comm,a.rank,options.run_directory,&report.io_failure);
}
}  // namespace hundun::detail
