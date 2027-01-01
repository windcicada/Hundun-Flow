// SPDX-License-Identifier: Apache-2.0
#include "turb_model_detail.hpp"
#include "app_control_detail.hpp"
#include "app_driver_detail.hpp"
#include "io_output_detail.hpp"
#include "io_ports_detail.hpp"
#include "io_exchange_detail.hpp"
#include "supersonic_case_detail.hpp"
#include "data_case_hash_detail.hpp"
#include "io_gas_field_detail.hpp"
#include "io_block_plan_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>

namespace hundun::detail {
namespace {
constexpr Status kControl{StatusCode::invalid_case,863U};
constexpr Status kMpi{StatusCode::mpi_failure,864U};

Status prepare(GasRun& run,const ApplicationRunOptions& options,ApplicationRunReport& report,
               double& ceiling,ChemistryDistribution distribution) {
  auto& c=run.input;
  const auto comm=run.comm;
  report.failure_phase=ApplicationFailurePhase::case_compile;
  auto status=output_collective_stage(comm,[&]() -> Status {
    if(options.initial_state || options.observe_mg_cost ||
       options.restart_history_policy!=RestartHistoryPolicy::require_compatible ||
       options.restart_storage_compatibility!=RestartStorageCompatibility::strict ||
       !std::isfinite(ceiling) || ceiling<0.) return kControl;
    const auto loaded=read_gas_case(options.case_root,c);
    if(loaded && distribution!=ChemistryDistribution::configured && (!c.blocks || !c.grid.reaction)) {
      if(!run.rank) std::fprintf(stderr,"--chemistry-distribution requires reacting fixed blocks\n");
      return kControl;
    }
    if(loaded && !options.initial_field.empty() &&
       (c.blocks || c.amr.block || c.thermal_moment || !c.velocity_file.empty() || c.phase.empty() || c.regions.size()!=1))
      return kControl;
    return loaded;
  });
  if(!status) return status;
  if(!options.initial_field.empty()) {
    case_input::Hash64 identity;
    identity.integer(c.identity);
    identity.text(options.initial_field);
    c.identity=identity.finish();
  }
  auto lo=c.identity,hi=c.identity;
  if(ceiling==0.) ceiling=std::numeric_limits<double>::max();
  if(run.size>1 && (MPI_Allreduce(MPI_IN_PLACE,&lo,1,MPI_UINT64_T,MPI_MIN,comm)!=MPI_SUCCESS ||
     MPI_Allreduce(MPI_IN_PLACE,&hi,1,MPI_UINT64_T,MPI_MAX,comm)!=MPI_SUCCESS ||
     MPI_Allreduce(MPI_IN_PLACE,&ceiling,1,MPI_DOUBLE,MPI_MIN,comm)!=MPI_SUCCESS)) return kMpi;
  if(lo!=hi) return kControl;
  const auto cells=c.mesh.exact_cells;
  if(!c.blocks && cells.x==1 && cells.y==1 && cells.z==1 && (run.size!=1 ||
     (ceiling==std::numeric_limits<double>::max() && !(options.end_time>0.)))) return kControl;
  if(c.control.acoustic && !options.end_time && ceiling==std::numeric_limits<double>::max())
    return kControl;
  if(!run.rank && c.control.acoustic)
    std::fprintf(stdout,"GAS integrator=acoustic flux=pressure_implicit sound=physical%s\n",
                 c.thermal_moment?" thermal_moment=two_stream":"");
  else if(!run.rank && c.amr.pressure)
    std::fprintf(stdout,"GAS integrator=gkc solver=pressure mesh=amrex linear=pcg sound=physical\n");
  else if(!run.rank && c.control.scheme==GasScheme::pressure_correction)
    std::fprintf(stdout,"GAS integrator=pressure_correction solver=bicgstab state=total_energy sound=physical%s%s\n",
                 c.blocks && c.blocks->time!=PressureTime::projected?" pressure_stage=":"",
                 c.blocks?pressure_time(c.blocks->time):"");
  else if(!run.rank && c.control.all_speed)
    std::fprintf(stdout,"GAS flux=all_speed sound=physical pressure_work=contact\n");
  if(!run.rank && c.blocks && c.blocks->time==PressureTime::imex) {
    if(c.blocks->passive_opening_step) std::fprintf(stdout,"GAS local_opening_step=passive\n");
    else if(c.blocks->local_opening_step) std::fprintf(stdout,"GAS local_opening_step=true\n");
    if(c.blocks->acoustic_wall) std::fprintf(stdout,"GAS wall_trace=acoustic\n");
    if(c.blocks->segmented) std::fprintf(stdout,"GAS imex_table=segmented selection=conditional\n");
    if(c.blocks->receiver)
      std::fprintf(stdout,"GAS pressure_response=receiver diffusion_refresh=first_corrected_seed\n");
    const auto& t=c.blocks->tolerances;
    std::fprintf(stdout,"GAS pressure_tolerances nonlinear=%.17g linear_relative=%.17g "
                        "linear_absolute_kg_s=%.17g linear_policy=%s history=stage_local\n",
                 t.nonlinear,t.relative,t.absolute,t.policy());
  }
  if(!run.rank && c.blocks && c.blocks->hybrid)
    std::fprintf(stdout,"GAS pressure_flux=hybrid waves=hllc fallback=hlle cfl=physical\n");
  if(!run.rank && c.control.resolve_frequency_hz>0.)
    std::fprintf(stdout,"GAS acoustic_resolution frequency_hz=%.17g samples_per_period=20\n",
                 c.control.resolve_frequency_hz);
  if(!run.rank && c.reaction.pasr())
    std::fprintf(stdout,"GAS closure=pasr_algebraic_v1 c_z=%.17g width=cbrt_volume\n",
                 c.reaction.coefficient());
  if(!run.rank && !c.phase.empty())
    std::fprintf(stdout,"GAS phase=%s sha256=%s species=%zu closure=%s transport=%s\n",
                 c.phase.c_str(),c.digest.c_str(),c.names.size(),c.names.back().c_str(),
                 c.grid.transport?"mixture":"off");
  const auto ns=c.gas.thermo().independent_species_count();
  if(!run.rank && c.transport.molecular_schmidt)
    std::fprintf(stdout,"GAS species_diffusion=constant_schmidt Sc=%.12g\n",
                 *c.transport.molecular_schmidt);
  if(!run.rank && c.transport.les()) {
    const auto& sub=c.transport.turbulence;
    const auto* model=turbulence_model(sub.kind);
    std::fprintf(stdout,"GAS turbulence=%s coefficient=%.8g Pr_t=%.8g Sc_t=%.8g\n",
                 model->name,model->coefficient(sub),sub.turbulent_prandtl,sub.turbulent_schmidt);
  }
  report.product=c.identity;
  report.failure_phase=ApplicationFailurePhase::product_compile;
#ifndef HUNDUN_AMREX_RUNNER
  if(c.blocks) return initialize_blocks(run,options,report);
#endif
  if(c.amr.block) {
#if defined(HUNDUN_AMREX)
    return initialize_amrex(run,options,report);
#else
    if(!run.rank) std::fprintf(stderr,"AMR input requires HUNDUN_ENABLE_AMREX\n");
    return kControl;
#endif
  }
#if defined(HUNDUN_AMREX_RUNNER)
  if(!run.rank) std::fprintf(stderr,"The hierarchy runner requires an amr block\n");
  return kControl;
#else
  const GeometryBudget budget{1024*1024,2048+256*ns};
  status=CartesianGeometryCompiler::compile(comm,c.mesh,budget,run.geometry,run.patch);
  if(!status) return status;
  report.failure_phase=ApplicationFailurePhase::initialize;
  const bool seeded=!options.initial_field.empty() && options.restart_directory.empty();
  status=output_collective_stage(comm,[&]() {
    return initialize_gas(run,seeded?&options.case_root:nullptr);
  });
  if(!status) return status;
  if(seeded) {
    status=gas_field_totals(comm,run.ledger.initial.data());
    if(!status) return status;
  }
  if(!c.velocity_file.empty()) {
    status=load_gas_velocity(run);
    if(!status) return status;
    report.product=c.identity;
  }
  if(run.size>1) {
    status=run.exchange.prepare(comm,run.patch,c.grid,c.control.scheme,ns);
    if(!status) return status;
    c.grid.exchange=&run.exchange;
  }
  if(!c.widths.empty() && c.grid.exchange) {
    status=sync_gas_widths(run);
    if(!status) return status;
  }
  if(!c.solids.empty()) {
    status=sync_gas_solids(run);
    if(!status) return status;
  }
  if(c.drops) {
    status=initialize_gas_drops(run,options.case_root);
    if(!status) return status;
    if(!run.rank)
      std::fprintf(stdout,"GAS spray=fixed vapor=%s exchange=total_energy wall=specular\n",
                   c.names[c.vapor_slot].c_str());
  }
  if(!options.restart_directory.empty()) {
    report.failure_phase=ApplicationFailurePhase::restart_load;
    status=read_gas_restart(run,options.restart_directory,report);
    if(!status) return status;
  }
  if(!run.rank && (c.implicit_wall || !c.solids.empty() ||
                   std::any_of(c.has_wall.begin(),c.has_wall.end(),[](bool wall){return wall;}))) {
    const auto mode=c.control.wall_flux;
    const char* name=mode==GasWallFlux::thermal?"thermal":mode==GasWallFlux::mirror?"mirror":"riemann";
    const char* source=!c.implicit_wall?"input":mode==GasWallFlux::mirror?"legacy_restart":"default";
    std::fprintf(stdout,"GAS wall_flux=%s source=%s\n",name,source);
  }
  return output_create_directory(comm,run.rank,options.run_directory,&report.io_failure);
#endif
}

Status write_species(GasRun& run,const std::filesystem::path& root,ApplicationRunReport& report) {
  const auto& c=run.input;
  const auto& step=run.step;
  const auto n=c.names.size();
  std::vector<double> values;
  auto status=output_collective_stage(run.comm,[&]() -> Status {
    if(n<2 || step.production.size()!=(c.grid.reaction?n-1:0) || step.boundary_change.size()!=n+4)
      return kControl;
    // First total inward mass, then transported species, reactions and vapor.
    values.reserve(2*n);
    values.push_back(step.boundary_change[0]);
    values.insert(values.end(),step.boundary_change.begin()+5,step.boundary_change.end());
    if(c.grid.reaction) values.insert(values.end(),step.production.begin(),step.production.end());
    else values.insert(values.end(),n-1,0.);
    values.push_back(step.vapor_mass_kg);
    return {};
  });
  if(!status) return status;
  if(MPI_Reduce(run.rank?values.data():MPI_IN_PLACE,run.rank?nullptr:values.data(),
                int(values.size()),MPI_DOUBLE,MPI_SUM,0,run.comm)!=MPI_SUCCESS) return kMpi;
  return write_species_step(run.comm,run.rank,root,report.accepted_steps,report.final_time,
      step.dt,c.grid.reaction?"strang_cv":(c.control.scheme==GasScheme::pressure_correction || c.amr.pressure)?
      "pressure_transport":"rk_transport",c.digest,c.phase,[&](auto& rows) {
        // Closure is the last species in gas order. Its vapor, when present,
        // is independent of the zero-sum gas-phase reaction constraint.
        long double inward=values[0], reaction=0.;
        for(std::size_t k=0;k<n;++k) {
          const double flow=k+1<n?values[1+k]:double(inward);
          const double change=k+1<n?values[n+k]:double(reaction);
          rows.push_back({c.names[k],flow,c.vapor()==int(k)?values.back():0.,change});
          inward-=flow;
          reaction-=change;
        }
      },report.io_failure);
}

// Two independent maxima over fluid cells. Break ties by global cell number
// (x contiguous), so a different MPI decomposition does not select a new tie.
Status trace_limit(const GasRun& run,const GasStepLimit& local,std::uint64_t step,
                   double ceiling,double remaining) {
  const auto n=run.patch.cells, start=run.patch.begin, shape=run.geometry.global_cells();
  auto index=[&](std::size_t i) -> std::uint64_t {
    const std::uint64_t x=start.x+i%n.x, y=start.y+i/n.x%n.y, z=start.z+i/n.x/n.y;
    return x+shape.x*(y+shape.y*z);
  };
  const double rate=local.wave+local.diffusion;
  double peak[]{rate,local.transport};
  if(MPI_Allreduce(MPI_IN_PLACE,peak,2,MPI_DOUBLE,MPI_MAX,run.comm)!=MPI_SUCCESS) return kMpi;
  if(peak[0]<0.) return {};
  const auto cell=index(local.cell);
  std::uint64_t owner[]{rate==peak[0]?cell:UINT64_MAX,
                        local.transport==peak[1]?index(local.transport_cell):UINT64_MAX};
  if(MPI_Allreduce(MPI_IN_PLACE,owner,2,MPI_UINT64_T,MPI_MIN,run.comm)!=MPI_SUCCESS) return kMpi;
  double parts[3]{}, global[3]{};
  if(cell==owner[0]) {
    parts[0]=local.advection;
    parts[1]=local.wave-local.advection;
    parts[2]=local.diffusion;
  }
  if(MPI_Reduce(parts,global,3,MPI_DOUBLE,MPI_SUM,0,run.comm)!=MPI_SUCCESS) return kMpi;
  if(run.rank) return {};
  auto position=[&](std::uint64_t i) {
    return Int3{int(i%shape.x),int(i/shape.x%shape.y),int(i/shape.x/shape.y)};
  };
  const auto a=position(owner[0]), b=position(owner[1]);
  const double cfl=run.input.control.cfl;
  auto bound=[&](double value) {
    return value>0.?cfl/value:std::numeric_limits<double>::infinity();
  };
  const double candidate=bound(peak[0]);
  const char* first=std::min(ceiling,remaining)<=candidate ?
      (remaining<=ceiling?"end":"input"):"cfl";
  const double input=ceiling==std::numeric_limits<double>::max() ?
                     std::numeric_limits<double>::infinity():ceiling;
  std::fprintf(stdout,
      "GAS limit step=%llu first=%s accepted=%s input_s=%.17g remaining_s=%.17g "
      "cfl_target=%.17g cfl_dt_s=%.17g dt_s=%.17g retries=%u "
      "cell=%d,%d,%d advective_per_s=%.17g acoustic_per_s=%.17g diffusion_per_s=%.17g "
      "no_sound_cell=%d,%d,%d no_sound_per_s=%.17g no_sound_dt_s=%.17g\n",
      static_cast<unsigned long long>(step),first,run.step.halvings?"retry":first,
      input,remaining,cfl,candidate,run.step.dt,run.step.halvings,
      a.x,a.y,a.z,global[0],global[1],global[2],b.x,b.y,b.z,peak[1],bound(peak[1]));
  return {};
}

void account(GasLedger& ledger,const GasStepReport& step) noexcept {
  ledger.add(step.boundary_change,step.wall_impulse_x,step.production);
  ledger.last_dt=step.dt;
  ledger.retries+=step.halvings;
  ledger.cuts+=step.downgraded_faces;
  ledger.failed+=step.failed_cells;
  ledger.shared+=step.shared_faces;
  ledger.reduced+=step.shared_downgrades;
  ledger.contacts+=step.contact_faces;
}
}  // namespace

Status run_supersonic(MPI_Comm comm,const ApplicationRunOptions& options,
                      ApplicationRunReport& report,bool trace,LocalPhaseTimer<9U>& timer,
                      ChemistryDistribution distribution) {
  GasRun run;
  run.comm=comm;
  if(MPI_Comm_rank(comm,&run.rank)!=MPI_SUCCESS ||
     MPI_Comm_size(comm,&run.size)!=MPI_SUCCESS) return kMpi;
  run.trace=trace;
  auto ceiling=options.time_limits.maximum_dt;
  auto status=prepare(run,options,report,ceiling,distribution);
  if(!status) return status;
  auto& c=run.input;
  // Install the execution policy only after all case and restart checks.
  if(c.blocks && c.grid.reaction) {
    if(distribution!=ChemistryDistribution::configured)
      run.striped_override=distribution==ChemistryDistribution::striped;
    if(!run.rank)
      std::fprintf(stdout,"GAS chemistry_distribution=%s ownership=original configured=%s source=%s\n",
                   run.striped_chemistry()?"striped":"native",c.blocks->striped?"striped":"native",
                   run.striped_override.has_value()?"cli":"case");
  }
  if(!run.rank && c.grid.reaction) {
    const auto& r=c.reaction;
    const auto& limits=r.range();
    const char* source=r.from_restart()?"restart":(r.min_explicit() || r.max_explicit()?"input":"default");
    std::fprintf(stdout,"GAS chemistry=constant_volume integrator=%s requested=%s rates=direct "
                 "reason=continuous_nasa7_variable_temperature start_K=%.17g..%.17g "
                 "lower_inclusive=1 upper_inclusive=%d range_source=%s min_explicit=%d max_explicit=%d\n",
                 r.integrator(),c.rates.c_str(),
                 limits.minimum_k,limits.maximum_k,int(limits.upper_inclusive),
                 source,int(r.min_explicit()),int(r.max_explicit()));
    if(c.mechanism.planned_rates())
      std::fprintf(stdout,"GAS rate_kernel=linked_orders phase=ideal_gas backend=cantera\n");
  }
  if(!c.sampling.points.empty()) {
    status=bind_probes(run,options,report);
    if(!status) return status;
  }
  report.block_pressure=c.control.scheme==GasScheme::pressure_correction || c.amr.pressure;
  const auto& root=options.run_directory;
#if !defined(HUNDUN_AMREX_RUNNER)
  if(!c.blocks && (!c.patches.empty() || options.diagnostics_interval))
    c.grid.port_count=6+c.patches.size();
#endif
  std::array<int,2> requests{};
  auto advance=[&](StepStamp& stamp) -> Status {
    timer.phase(1);
    report.failure_phase=ApplicationFailurePhase::time_control;
    const auto t=report.final_time;
    const auto cap=options.end_time>0.?std::min(ceiling,options.end_time-t):ceiling;
    if(!(cap>0. && t+cap>t) || report.accepted_steps==UINT64_MAX) return kControl;
    report.failure_phase=ApplicationFailurePhase::advance;
    timer.phase(2);
    const auto previous_advance=report.local_phase_nanoseconds[2];
    c.control.time_s=t;
    GasStepLimit limit;
    const bool observe=trace && !run.hierarchy && !run.blocks && !c.control.acoustic;
    auto result=
#if defined(HUNDUN_AMREX)
      run.hierarchy?advance_amrex(run,cap,report.accepted_steps+1):
#endif
#if defined(HUNDUN_AMREX_RUNNER)
      kControl;
#else
      run.blocks?advance_blocks(run,cap,report.accepted_steps+1):
      run.stepper.advance(c.gas,c.grid,c.control,run.view(),cap,run.step,observe?&limit:nullptr);
#endif
    if(!result) return result;
    const auto& step=run.step;
    if(!(t+step.dt>t)) return {StatusCode::numerical_failure,863U};
    timer.phase(3);
#if !defined(HUNDUN_AMREX_RUNNER)
    if(trace && run.blocks) {
      const auto elapsed=report.local_phase_nanoseconds[2]-previous_advance;
      const auto logged=trace_blocks(run,report.accepted_steps+1,elapsed);
      if(!logged) return logged;
    }
#else
    (void)previous_advance;
#endif
    account(run.ledger,step);
    const bool at_end=options.end_time>0. && step.dt==options.end_time-t;
    stamp={report.accepted_steps+1,at_end?options.end_time:t+step.dt,true};
    if(observe) {
      const double remaining=options.end_time>0.?options.end_time-t:std::numeric_limits<double>::infinity();
      const auto logged=trace_limit(run,limit,stamp.step,ceiling,remaining);
      if(!logged) return logged;
    }
    if(trace && c.grid.reaction && (c.block_pdf.fields || c.amr.pdf.fields)) {
      const auto& r=step.reaction;
      std::uint64_t local[]{r.active,r.stationary,r.reused,r.evaluations},total[4]{};
      if(MPI_Reduce(local,total,4,MPI_UINT64_T,MPI_SUM,0,comm)!=MPI_SUCCESS) return kMpi;
      if(!run.rank)
        std::fprintf(stdout,"GAS reactions active=%llu stationary=%llu reused=%llu rhs=%llu\n",
                     static_cast<unsigned long long>(total[0]),static_cast<unsigned long long>(total[1]),
                     static_cast<unsigned long long>(total[2]),static_cast<unsigned long long>(total[3]));
    }
    if(trace && !run.rank && (c.control.acoustic || c.control.scheme==GasScheme::pressure_correction ||
                              c.amr.pressure))
      std::fprintf(stdout,"GAS pressure_linear solves=%u true_relative=%.17g\n",
                   step.linear.solves,step.linear.relative);
    if(trace && !run.rank && c.control.scheme==GasScheme::pressure_correction)
      std::fprintf(stdout,"GAS pressure updates=%u bicgstab=%u eos=%.9g\n",
                   step.pressure_updates,step.pressure_iterations,step.pressure_error);
    if(trace && !run.rank && c.control.acoustic) {
      std::fprintf(stdout,"GAS pressure updates=%u cg=%u eos=%.9g\n",
                   step.pressure_updates,step.pressure_iterations,step.pressure_error);
      std::fprintf(stdout,"GAS acoustic transport_cfl=%.17g rejected_transport_cfl=%.17g\n",
                   step.transport_cfl,step.rejected_transport_cfl);
    }
    if(trace && !run.rank && (step.rejected_open_predict || step.rejected_open_correct ||
                              step.rejected_open_end))
      std::fprintf(stdout,"GAS opening_retries predict=%u correct=%u endpoint=%u\n",
                   step.rejected_open_predict,step.rejected_open_correct,step.rejected_open_end);
    if(trace && !run.rank)
      std::fprintf(stdout,"GAS step=%llu t=%.17g dt=%.17g cfl=%.9g retries=%u\n",
                   static_cast<unsigned long long>(stamp.step),stamp.time,step.dt,
                   step.peak_cfl,step.halvings);
    return {};
  };
  auto poll=[&](WriteRequest& request) {
    requests={};
    auto result=application_requests(comm,run.rank,root,requests);
    if(result) request={requests[0]!=0,requests[1]!=0,requests[0]!=0};
    return result;
  };
  auto publish=[&](const WriteSchedule& due) -> Status {
    Status result;
    if(run.probes) {
      timer.phase(4);
      report.failure_phase=ApplicationFailurePhase::screen;
      result=sample_gas(run,options,report,due.done());
      if(!result) return result;
    }
#if defined(HUNDUN_AMREX)
    if(run.hierarchy) {
      timer.phase(4);
      result=output_amrex(run,options,report,due.monitor,due.diagnostics,due.visit,due.restart);
    } else
#endif
    {
#if defined(HUNDUN_AMREX_RUNNER)
      return kControl;
#else
      if((run.blocks || c.grid.surface_budget) && options.diagnostics_interval &&
         (due.diagnostics || report.accepted_steps==1) && run.step.dt>0.) {
        report.failure_phase=ApplicationFailurePhase::screen;
        result=write_gas_residual(run,options,report);
        if(!result) return result;
      }
      if(due.visit) {
        timer.phase(4);
        report.failure_phase=ApplicationFailurePhase::visit;
        result=write_gas_fields(run,options,report);
        if(result && run.drops) result=write_gas_drops(run,root,report);
      }
      if(result && (due.monitor || due.diagnostics)) {
        timer.phase(5);
        report.failure_phase=ApplicationFailurePhase::screen;
        result=write_gas_balance(run,options,report,due.monitor,due.diagnostics);
      }
      if(result && due.restart) {
        timer.phase(6);
        report.failure_phase=ApplicationFailurePhase::restart;
        result=write_gas_restart(run,root,report);
      }
#endif
    }
    if(result && (c.grid.reaction || c.transport_budget) && (due.diagnostics || due.visit)) {
      timer.phase(4);
      result=write_species(run,root,report);
    }
    if(result && !c.transport.internal.zones.empty() && (due.diagnostics || due.visit)) {
      timer.phase(4);
      result=write_wall_heat(comm,run.rank,root,report.accepted_steps,report.final_time,
          run.step.dt,"rk_mean",c.transport.internal.zones,report.io_failure);
    }
    if(result && c.grid.port_count &&
       (due.diagnostics || ((!c.patches.empty() || c.blocks) && due.visit))) {
      timer.phase(4);
      result=write_port_flows(comm,run.rank,root,report.accepted_steps,report.final_time,
          run.step.dt,(c.control.acoustic || c.control.scheme==GasScheme::pressure_correction || c.amr.pressure)?
          "pressure_step":"rk_mean",run.step.ports,[&](std::size_t i) {
            if(c.blocks) {
              const auto count=c.blocks->zones.size();
              if(i<count) return PortKey{0,i+1,c.blocks->zones[i].name};
              const auto& walls=c.blocks->walls.zones;
              if(i-count<walls.size()) return PortKey{0,i+1,walls[i-count].name};
              return PortKey{0,0,"walls"};
            }
            return PortKey{c.patches[i].side,i+1};
          },report.io_failure,&run.step.port_exchange,c.names);
    }
    timer.phase(3);
    if(result && (requests[0] || requests[1]))
      result=application_acknowledge(comm,run.rank,root,requests,report.accepted_steps,report.final_time);
    if(result && (due.done() || due.monitor || due.visit || due.restart))
      result=application_status(comm,run.rank,root,
        due.stopping?"stopped":due.last?"completed":"ready",report.accepted_steps,report.final_time);
    return result;
  };
  status=run_window(options,report,IntervalOrigin::absolute,advance,poll,publish);
  if(!status) (void)application_status(comm,run.rank,root,"failed",report.accepted_steps,report.final_time);
  return status;
}
}  // namespace hundun::detail
