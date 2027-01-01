// SPDX-License-Identifier: Apache-2.0
#include "supersonic_blocks_detail.hpp"
#include "pdf_blocks_detail.hpp"
#include "data_case_hash_detail.hpp"
#include "io_output_detail.hpp"
#include "io_gas_field_detail.hpp"
#include "io_physical_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string_view>

namespace hundun::detail {

void allocate_block_ledger(GasRun& a) {
  auto& ledger=a.ledger;
  const auto ns=a.input.gas.thermo().independent_species_count();
  ledger.initial.resize(5+ns);
  ledger.boundary.resize(5+ns);
  if(a.input.grid.reaction) ledger.production.resize(ns);
  ledger.roundoff.resize(ledger.boundary.size()+1+ledger.production.size());
}

namespace {
constexpr Status kBlocks{StatusCode::invalid_case,880U};

struct ProfileTotals {
  std::uint64_t active{};
  double peak{};
};

Status allocate(GasRun& a,ProfileTotals* initial,bool from_file) {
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
  if(c.grid.transport || c.blocks->linear) {
    state.slots=count;
    for(const auto& link:state.mesh.join.links) {
      const int q=link.cell+grid.step(link.side);
      if(grid.wet[link.cell] && grid.wet[q] && state.slot[q]<0)
        state.slot[q]=int(state.slots++);
    }
    if(c.blocks->linear)
      state.work.convection.allocate(state.slot.data(),state.slots,ns,staged(c.blocks->time));
  }
  state.stage.allocate(count,ns);
  state.stage.commit(a);
  state.stage.allocate(count,ns);
  if(c.grid.reaction) state.split.allocate(count,ns);
  state.fractions.resize(ns*count);
  state.signals.resize(count);
  state.rates.resize((5+ns)*count);
  allocate_block_ledger(a);
  if(from_file) return {};
  const auto& source=c.regions.front().state;
  const auto* profile=initial?&*c.blocks->profile:nullptr;
  std::vector<double> y(profile?ns:0);
  for(std::size_t i=0;i<count;++i) {
    auto& cell=a.states[i];
    if(profile) {
      const auto& p=*profile;
      const double w=p.weight(grid.centre[state.wet[i]]);
      if(w>0.) {
        const double t=p.sample(w,p.background_k,p.base.data(),p.feed.data(),ns,y.data());
        const GasPrimitive q{p.pressure_pa,t,p.velocity,{y.data(),ns}};
        if(!c.gas.conserve(q,cell)) return kBlocks;
        ++initial->active;
        initial->peak=std::max(initial->peak,w);
        continue;
      }
    }
    const auto partial=cell.species_density;
    cell=source;
    cell.species_density=partial;
    if(ns) std::copy_n(source.species_density.data,ns,partial.data);
  }
  integrate_gas(a,a.ledger.initial);
  return {};
}

Status describe(const GasRun& a,ProfileTotals* initial) {
  const auto& s=*a.blocks;
  std::uint64_t wet=s.wet.size();
  if(MPI_Allreduce(MPI_IN_PLACE,&wet,1,MPI_UINT64_T,MPI_SUM,a.comm)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,880U};
  if(!wet) return kBlocks;
  if(initial) {
    auto& q=*initial;
    double total[]{a.ledger.initial[0],a.ledger.initial[4]};
    if(MPI_Allreduce(MPI_IN_PLACE,&q.active,1,MPI_UINT64_T,MPI_SUM,a.comm)!=MPI_SUCCESS ||
       MPI_Allreduce(MPI_IN_PLACE,&q.peak,1,MPI_DOUBLE,MPI_MAX,a.comm)!=MPI_SUCCESS ||
       MPI_Allreduce(MPI_IN_PLACE,total,2,MPI_DOUBLE,MPI_SUM,a.comm)!=MPI_SUCCESS)
      return {StatusCode::mpi_failure,880U};
    if(!q.active || !(total[0]>0.) || !std::isfinite(total[0]) || !std::isfinite(total[1])) {
      if(!a.rank) std::fprintf(stderr,"GAS no resolved initial_profile or invalid inventory\n");
      return kBlocks;
    }
    if(!a.rank)
      std::fprintf(stdout,"GAS profile active=%llu peak=%.17g mass_kg=%.17g energy_j=%.17g\n",
                   static_cast<unsigned long long>(q.active),q.peak,total[0],total[1]);
  }
  if(a.rank) return {};
  std::fprintf(stdout,"GAS mesh=decomp ranks=%d wet=%llu order=%d wall_flux=%s\n",
               a.size,static_cast<unsigned long long>(wet),a.input.blocks->linear?2:1,
               a.input.control.scheme==GasScheme::pressure_correction?"pressure":"thermal");
  for(std::size_t i=0;i<s.ports.totals.size();++i) {
    const auto& t=s.ports.totals[i];
    std::fprintf(stdout,"GAS zone=%s wet=%llu active=%llu area_m2=%.17g reference_kg_s=%.17g\n",
                 a.input.blocks->zones[i].name.c_str(),
                 static_cast<unsigned long long>(t.candidates),
                 static_cast<unsigned long long>(t.active),t.area,t.reference_in_kg_s);
    const auto& zone=a.input.blocks->zones[i];
    if(zone.response==OutletResponse::transonic)
      std::fprintf(stdout,"GAS static-pressure zone=%s response=transonic\n",zone.name.c_str());
    if(zone.response==OutletResponse::isentropic)
      std::fprintf(stdout,"GAS subsonic static-pressure zone=%s response=isentropic\n",zone.name.c_str());
    if(zone.response==OutletResponse::characteristic)
      std::fprintf(stdout,"GAS subsonic far-field zone=%s response=characteristic reference_pa=%.17g\n",
                   zone.name.c_str(),zone.port.reference.pressure_pa);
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
  const bool restart=!options.restart_directory.empty();
  const bool physical=!restart && plan.physical.has_value();
  PhysicalManifest source;
  ProfileTotals totals;
  auto* initial=plan.profile && !restart && !physical?&totals:nullptr;
  if(!plan.matches(a.comm,true)) {
    if(!a.rank) std::fprintf(stderr,"GAS check partition count, grid files, mask and face lists against prepared inputs\n");
    return kBlocks;
  }
  report.failure_phase=ApplicationFailurePhase::initialize;
  auto status=output_collective_stage(a.comm,[&]() -> Status {
    try {
      auto grid=metric::read_blocks(a.comm,plan.files.decomp,plan.files.surface,plan.files.masks,
                                    plan.files.internal);
      a.blocks=std::make_shared<BlockRun>(std::move(grid));
    } catch(const std::runtime_error& e) {
      if(!a.rank || std::string_view(e.what()).find("another rank")==std::string_view::npos)
        std::fprintf(stderr,"GAS mesh rank %d: %s\n",a.rank,e.what());
      return kBlocks;
    }
    return {};
  });
  if(!status) return status;
  status=output_collective_stage(a.comm,[&]() -> Status {
    try {
      auto& b=*a.blocks;
      b.ports.bind(a.comm,b.mesh.grid,plan.zones,plan.walls);
    } catch(const std::exception& e) {
      if(!a.rank) std::fprintf(stderr,"GAS zones: %s\n",e.what());
      return kBlocks;
    }
    // Reserve the usual six Cartesian codes; all physical markers and
    // the remaining walls get distinct names after these entries.
    a.input.grid.port_count=7+plan.zones.size()+plan.walls.zones.size();
    if(physical) a.ledger=GasLedger{};
    const auto initialized=allocate(a,initial,restart || physical || plan.seed ||
                                                !plan.files.initial.species.empty());
    if(!initialized) return initialized;
    const auto* tr=a.input.grid.transport;
    if(tr && !a.blocks->slopes.allocate(*a.blocks,*tr,a.input.names.size()-1)) return kBlocks;
    if(a.input.block_pdf.fields) {
      a.blocks->pdf=std::make_shared<BlockSamples>();
      a.blocks->pdf->allocate(a);
    }
    return {};
  });
  if(!status) return status;
  if(a.input.control.scheme==GasScheme::pressure_correction) {
    status=allocate_projection(a);
    if(!status) return status;
  }
  if(a.input.drops) {
    status=initialize_gas_drops(a,options.case_root);
    if(!status) return status;
    if(!a.rank && a.input.drops->reversible)
      std::fprintf(stdout,"GAS spray=blocks vapor=%s evaporation=abramzon_sirignano reversible=true\n",
                   a.input.names[a.input.vapor_slot].c_str());
  }
  status=describe(a,initial);
  if(!status) return status;
  if(restart) {
    report.failure_phase=ApplicationFailurePhase::restart_load;
    status=read_gas_restart(a,options.restart_directory,report);
    if(!status) return status;
  } else if(physical) {
    status=output_collective_stage(a.comm,[&]() -> Status {
      if(!read_physical(a.input,source) || source.parts.size()!=std::size_t(a.size)) {
        std::fprintf(stderr,"PHYSICAL rank=%d incompatible manifest\n",a.rank);
        return kBlocks;
      }
      return load_block_physical(a,source.parts[a.rank]);
    });
    if(!status) return status;
  } else if(!plan.files.initial.species.empty()) {
    status=output_collective_stage(a.comm,[&]{return load_block_values(a);});
    if(!status) return status;
    status=gas_field_totals(a.comm,a.ledger.initial.data());
    if(!status) return status;
  } else if(plan.seed) {
    status=seed_blocks(a,report.io_failure);
    if(!status) {
      if(!a.rank) std::fprintf(stderr,"GAS incompatible initial field, donor record or block grid\n");
      return status;
    }
  }
  if(a.blocks->pdf) {
    status=output_collective_stage(a.comm,[&] {
      return a.blocks->pdf->initialize(a,restart);
    });
    if(!status) return status;
  }
  if(physical) {
    status=gas_field_totals(a.comm,a.ledger.initial.data());
    if(!status) return status;
    double spread=a.blocks->pdf?a.blocks->pdf->spread:0.;
    if(MPI_Allreduce(MPI_IN_PLACE,&spread,1,MPI_DOUBLE,MPI_SUM,a.comm)!=MPI_SUCCESS)
      return {StatusCode::mpi_failure,880U};
    if(!std::isfinite(spread)) return kBlocks;
    if(a.drops) {
      status=load_block_parcels(a,source);
      if(!status) return status;
    }
    report.accepted_steps=0;
    report.final_time=0.;
    report.restart_source_plan=report.restart_source_schema=0;
    report.restart_storage_migrated=false;
    if(!a.rank)
      std::fprintf(stdout,"GAS physical source_step=%llu source_spray_step=%llu source_time_s=%.17g "
                   "step=0 time_s=0 variance_mass_kg=%.17g\n",
                   static_cast<unsigned long long>(source.gas_step),
                   static_cast<unsigned long long>(source.spray_step),source.time_s,spread);
  }
  return output_create_directory(a.comm,a.rank,options.run_directory,&report.io_failure);
}
}  // namespace hundun::detail
