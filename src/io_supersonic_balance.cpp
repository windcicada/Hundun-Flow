// SPDX-License-Identifier: Apache-2.0
#include "supersonic_blocks_detail.hpp"
#include "mesh_block_detail.hpp"
#include "supersonic_sweep_detail.hpp"
#include "supersonic_face_detail.hpp"
#include "io_output_detail.hpp"
#include "pdf_blocks_detail.hpp"

#include <algorithm>
#include <cstdio>
#include <iomanip>
#include <limits>
#include <sstream>

namespace hundun::detail {
namespace {

Status write_kinetic(GasRun& a,const ApplicationRunOptions& options,
                     ApplicationRunReport& report) {
  const auto& k=a.step.diffusion.kinetic;
  double term[]{k.initial,k.final,k.pressure,k.molecular,k.subgrid,k.transport,k.boundary};
  double peak[]{k.viscosity,k.heat,k.species};
  if(MPI_Allreduce(MPI_IN_PLACE,term,7,MPI_DOUBLE,MPI_SUM,a.comm)!=MPI_SUCCESS ||
     MPI_Allreduce(MPI_IN_PLACE,peak,3,MPI_DOUBLE,MPI_MAX,a.comm)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,876U};
  return output_collective_stage(a.comm,[&]() -> Status {
    if(a.rank) return {};
    const auto path=options.run_directory/"kinetic.csv";
    std::ostringstream log;
    if(!std::filesystem::exists(path))
      log<<"step,time_s,dt_s,initial_J,final_J,pressure_J,molecular_loss_J,sgs_loss_J,"
           "transport_J,boundary_J,remainder_J,max_mu_t_Pa_s,max_heat_t_W_m2,max_J_t_kg_m2_s\n";
    log<<std::setprecision(17)<<report.accepted_steps<<','<<report.final_time<<','<<a.step.dt;
    for(double x:term) log<<','<<x;
    log<<','<<(term[1]-term[0]-(term[2]-term[3]-term[4]+term[5]+term[6]));
    for(double x:peak) log<<','<<x;
    log<<'\n';
    return output_write_file(path,log.str(),true,&report.io_failure)?Status{}:
           Status{StatusCode::io_failure,876U};
  },&report.io_failure);
}

Status write_stencil(GasRun& a,const ApplicationRunOptions& options,
                     ApplicationRunReport& report) {
  const auto& s=a.step.stencil;
  const GasIncident where[]{s.first_edge,s.first_compression,s.first_material,s.first_outflow,
                            s.first_invalid,s.first_replay};
  constexpr int types=sizeof(where)/sizeof(GasIncident);
  constexpr int counts=11,fields=counts+5*types;
  int owner[types][2]{};
  for(int i=0;i<types;++i) {
    owner[i][0]=where[i].stage?int(where[i].stage):4;
    owner[i][1]=a.rank;
  }
  if(MPI_Allreduce(MPI_IN_PLACE,owner,types,MPI_2INT,MPI_MINLOC,a.comm)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,868U};
  std::uint64_t data[fields]{s.smooth,s.selected,s.edge,s.compression,s.material,s.outflow,
                             s.invalid,s.replay,s.shared,s.shared_lower,s.integrated};
  const auto p=a.patch.begin,n=a.patch.cells;
  for(int i=0;i<types;++i) {
    const auto& hit=where[i];
    if(!hit.stage || owner[i][1]!=a.rank) continue;
    auto* out=data+counts+5*i;
    out[0]=hit.stage;
    out[1]=hit.axis;
    out[2]=p.x+hit.cell%n.x;
    out[3]=p.y+hit.cell/n.x%n.y;
    out[4]=p.z+hit.cell/n.x/n.y;
    out[2+hit.axis]+=hit.detail;  // global face index on the normal axis
  }
  if(MPI_Allreduce(MPI_IN_PLACE,data,fields,MPI_UINT64_T,MPI_SUM,a.comm)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,868U};
  return output_collective_stage(a.comm,[&]() -> Status {
    if(a.rank) return {};
    const auto path=options.run_directory/"teno.csv";
    std::ostringstream log;
    if(!std::filesystem::exists(path)) {
      log<<"step,time_s,smooth,selected,edge,compression,material,outflow,invalid,replay,shared,shared_lower,integrated";
      for(auto kind:{"edge","compression","material","outflow","invalid","replay"})
        for(auto field:{"stage","axis","i","j","k"}) log<<','<<kind<<'_'<<field;
      log<<'\n';
    }
    log<<std::setprecision(17)<<report.accepted_steps<<','<<report.final_time;
    for(auto v:data) log<<','<<v;
    log<<'\n';
    return output_write_file(path,log.str(),true,&report.io_failure)?Status{}:
           Status{StatusCode::io_failure,868U};
  },&report.io_failure);
}

Status write_chemistry(GasRun& a,const ApplicationRunOptions& options,
                        ApplicationRunReport& report) {
  const auto& c=a.step.reaction;
  std::uint64_t counts[]{c.active,c.low,c.high,c.crossed,c.evaluations,c.stationary};
  double errors[]{c.mass_error,c.element_error,c.roundoff};
  const bool pasr=a.input.reaction.pasr();
  double heat[]{c.heat_j,c.complete_heat_j,c.reacting_mass_kg,c.sampled_mass_kg};
  if(MPI_Allreduce(MPI_IN_PLACE,counts,6,MPI_UINT64_T,MPI_SUM,a.comm)!=MPI_SUCCESS ||
     MPI_Allreduce(MPI_IN_PLACE,errors,3,MPI_DOUBLE,MPI_MAX,a.comm)!=MPI_SUCCESS ||
     MPI_Allreduce(MPI_IN_PLACE,heat,pasr?4:1,MPI_DOUBLE,MPI_SUM,a.comm)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,875U};
  return output_collective_stage(a.comm,[&]() -> Status {
    if(a.rank) return {};
    if(a.trace)
      std::fprintf(stdout,"GAS chemistry step=%llu active=%llu stationary=%llu rhs=%llu\n",
                   static_cast<unsigned long long>(report.accepted_steps),
                   static_cast<unsigned long long>(counts[0]),
                   static_cast<unsigned long long>(counts[5]),
                   static_cast<unsigned long long>(counts[4]));
    const bool single=a.size==1 && a.states.size()==1;
    const auto path=options.run_directory/"chemistry.csv";
    std::ostringstream log;
    if(!std::filesystem::exists(path)) {
      log<<"step,time_s,dt_s,active,below,above,crossed,rhs,max_mass_defect,"
           "max_element_defect,max_negative_Y,first_retries,second_retries,heat_estimate_J";
      if(pasr) log<<",complete_heat_estimate_J,reacting_mass_kg,sampled_mass_kg";
      if(single) {
        log<<",T_K,p_Pa,rho_kg_m3,rhoE_J_m3,heat_W_m3";
        for(const auto& name:a.input.names) log<<",Y_"<<name;
      }
      log<<'\n';
    }
    log<<std::setprecision(17)<<report.accepted_steps<<','<<report.final_time<<','<<a.step.dt;
    for(unsigned i=0;i<5;++i) log<<','<<counts[i];
    for(auto x:errors) log<<','<<x;
    log<<','<<a.step.rejected_first<<','<<a.step.rejected_second<<','<<heat[0];
    if(pasr) log<<','<<heat[1]<<','<<heat[2]<<','<<heat[3];
    if(single) {
      const auto& u=a.states.front();
      std::vector<double> y(u.species_density.size);
      GasRecovery state;
      state.primitive.fractions={y.data(),y.size()};
      auto s=a.input.gas.recover(u,state);
      if(!s) return s;
      double rate{},sum{};
      s=a.input.reaction.heat_rate(a.input.gas,state.primitive,rate,{},
                                   pasr?block_reaction_site(a,0):ReactionSite{});
      if(!s) return s;
      log<<','<<state.primitive.temperature_k<<','<<state.primitive.pressure_pa<<','
         <<u.density<<','<<u.energy_density<<','<<rate;
      for(const auto value:y) { log<<','<<value; sum+=value; }
      log<<','<<1.-sum;
    }
    log<<'\n';
    return output_write_file(path,log.str(),true,&report.io_failure)?Status{}:
           Status{StatusCode::io_failure,875U};
  },&report.io_failure);
}

Status write_walls(const GasRun& a,const ApplicationRunOptions& options,
                   ApplicationRunReport& report,const GasDiffusionReport::WallData& data,
                   const std::array<double,60>& walls) {
  const auto path=options.run_directory/"wall.csv";
  std::ostringstream text;
  if(!std::filesystem::exists(path))
    text<<"step,time_s,side,model,sample_cell,h_m,area_m2,stress_Pa,u_tau_m_s,y_plus,"
          "thermal_reference_K,iterations,heat_into_gas_W_m2,work_into_gas_W_m2\n";
  text<<std::setprecision(17);
  const char* faces[]{"x-","x+","y-","y+","z-","z+"};
  for(unsigned side=0;side<6;++side) {
    const auto& port=a.input.grid.ports[side];
    if(port.wall_law==GasWallLaw::resolved) continue;
    const auto* q=data.data()+GasDiffusionReport::wall_terms*side;
    if(q[0]==0. && !a.input.solids.empty()) continue;
    if(!(q[0]>0.)) return {StatusCode::numerical_failure,879U};
    const auto& axis=side<2?a.geometry.x():side<4?a.geometry.y():a.geometry.z();
    const auto centres=axis.centres(),bounds=axis.faces();
    const auto h=a.input.grid.columns.data?q[6]/q[0]:
                 side%2?bounds.data[centres.size]-centres.data[centres.size-port.sample_cell]:
                        centres.data[port.sample_cell-1]-bounds.data[0];
    text<<report.accepted_steps<<','<<report.final_time<<','<<faces[side]<<','
        <<(port.wall_law==GasWallLaw::algebraic?"algebraic":"equilibrium")<<','
        <<port.sample_cell<<','<<h<<','<<q[0]/a.step.dt;
    for(unsigned k=1;k<6;++k) text<<','<<q[k]/q[0];
    text<<','<<walls[5*side+3]/q[0]<<','<<walls[5*side+4]/q[0]<<'\n';
  }
  return output_write_file(path,text.str(),true,&report.io_failure)?Status{}:
         Status{StatusCode::io_failure,879U};
}

Status write_transport(GasRun& a,const ApplicationRunOptions& options,
                       ApplicationRunReport& report) {
  const auto& d=a.step.diffusion;
  auto walls=d.walls;
  auto data=d.wall_data;
  const bool modeled=a.input.transport.wall_model;
  if(modeled && MPI_Allreduce(MPI_IN_PLACE,data.data(),int(data.size()),
                              MPI_DOUBLE,MPI_SUM,a.comm)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,879U};
  double errors[]{d.mass_defect,d.enthalpy_flux,d.correction};
  struct Peak { double rate; int rank; } peak{d.wave_rate+d.diffusion_rate,a.rank};
  if(MPI_Allreduce(MPI_IN_PLACE,walls.data(),int(walls.size()),MPI_DOUBLE,MPI_SUM,a.comm)!=MPI_SUCCESS ||
     MPI_Allreduce(MPI_IN_PLACE,errors,3,MPI_DOUBLE,MPI_MAX,a.comm)!=MPI_SUCCESS ||
     MPI_Allreduce(MPI_IN_PLACE,&peak,1,MPI_DOUBLE_INT,MPI_MAXLOC,a.comm)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,870U};
  const auto n=a.patch.cells, p=a.patch.begin;
  const auto i=d.cell;
  double location[]{double(p.x+int(i%n.x)),double(p.y+int(i/n.x%n.y)),
                    double(p.z+int(i/n.x/n.y)),double(d.stage),d.wave_rate,d.diffusion_rate};
  if(MPI_Bcast(location,6,MPI_DOUBLE,peak.rank,a.comm)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,870U};
  return output_collective_stage(a.comm,[&]() -> Status {
    if(a.rank) return {};
    const auto path=options.run_directory/"transport.csv";
    if(modeled) {
      const auto status=write_walls(a,options,report,data,walls);
      if(!status) return status;
    }
    std::ostringstream log;
    if(!std::filesystem::exists(path))
      log<<"step,time_s,dt_s,"<<(a.blocks?"rank,":"")
         <<"i,j,k,stage,wave_per_s,diffusion_per_s,max_sum_J_kg_m2_s,"
           "max_hJ_W_m2,max_raw_sum_J_kg_m2_s,side,Fx_N,Fy_N,Fz_N,heat_W,work_W\n";
    log<<std::setprecision(17);
    const char* names[]{"x-","x+","y-","y+","z-","z+"};
    const unsigned total=a.input.solids.empty()?6:12;
    for(unsigned side=0;side<=total;++side) {
      if(side<6 && !a.input.has_wall[side]) continue;
      log<<report.accepted_steps<<','<<report.final_time<<','<<a.step.dt;
      if(a.blocks) log<<','<<peak.rank;
      for(auto x:location) log<<','<<x;
      for(auto x:errors) log<<','<<x;
      log<<',';
      if(side>=6 && side<total) log<<"solid_";
      log<<(side<total?names[side%6]:"all");
      for(unsigned k=0;k<5;++k) {
        double value{};
        if(side<total) value=walls[5*side+k];
        else for(unsigned j=0;j<total;++j) value+=walls[5*j+k];
        log<<','<<value/a.step.dt;
      }
      log<<'\n';
    }
    if(!output_write_file(path,log.str(),true,&report.io_failure))
      return {StatusCode::io_failure,870U};
    return {};
  },&report.io_failure);
}

}  // namespace

void integrate_gas(const GasRun& a,std::vector<double>& integrals) {
  std::vector<long double> total(5+a.input.gas.thermo().independent_species_count());
  for(std::size_t i=0;i<a.states.size();++i) {
    if(a.input.grid.solid(i)) continue;
    const long double v=a.blocks?a.volumes[i]:gas_volume(a.input.grid,i);
    const auto& q=a.states[i];
    total[0]+=v*q.density;
    total[1]+=v*q.momentum_density.x;
    total[2]+=v*q.momentum_density.y;
    total[3]+=v*q.momentum_density.z;
    total[4]+=v*q.energy_density;
    for(std::size_t k=0;k<q.species_density.size;++k) total[5+k]+=v*q.species_density.data[k];
  }
  integrals.assign(total.begin(),total.end());
}

Status write_gas_balance(GasRun& a,const ApplicationRunOptions& options,ApplicationRunReport& report,
                         bool monitor,bool diagnostics) {
  const auto& ledger=a.ledger;
  const auto w=ledger.initial.size();
  std::vector<double> balance;
  double bounds[5]{};
  std::fill_n(bounds,5,std::numeric_limits<double>::max());
  auto status=output_collective_stage(a.comm,[&]() -> Status {
    integrate_gas(a,balance);
    balance.insert(balance.end(),ledger.initial.begin(),ledger.initial.end());
    balance.insert(balance.end(),ledger.boundary.begin(),ledger.boundary.end());
    balance.push_back(ledger.wall);
    balance.insert(balance.end(),ledger.production.begin(),ledger.production.end());
    balance.insert(balance.end(),ledger.phase.begin(),ledger.phase.end());
    std::vector<double> y(w-5);
    GasRecovery q;
    q.primitive.fractions={y.data(),y.size()};
    for(std::size_t i=0;i<a.states.size();++i) {
      if(a.input.grid.solid(i)) continue;
      const auto result=a.input.gas.recover(a.resolved(i),q);
      if(!result) return result;
      const auto p=q.primitive.pressure_pa,t=q.primitive.temperature_k;
      bounds[0]=std::min(bounds[0],p);
      bounds[1]=std::min(bounds[1],-p);
      bounds[2]=std::min(bounds[2],t);
      bounds[3]=std::min(bounds[3],-t);
      bounds[4]=std::min(bounds[4],-q.mach);
    }
    return {};
  });
  if(!status) return status;
  if(diagnostics && a.input.grid.surface_budget && a.step.dt>0.) {
    status=write_gas_surfaces(a,options,report);
    if(!status) return status;
    status=write_gas_profiles(a,options,report);
    if(!status) return status;
  }
  if(diagnostics && a.input.control.scheme==GasScheme::teno && a.step.dt>0.) {
    status=write_stencil(a,options,report);
    if(!status) return status;
  }
  if(diagnostics && (a.input.grid.transport || a.input.control.all_speed) && a.step.dt>0.) {
    status=write_transport(a,options,report);
    if(!status) return status;
    if(a.input.grid.transport && a.input.grid.transport->track_energy) {
      status=write_kinetic(a,options,report);
      if(!status) return status;
    }
  }
  if(diagnostics && a.input.block_pdf.fields && a.step.dt>0.) {
    status=write_block_pdf(a,options,report);
    if(!status) return status;
  }
  if(diagnostics && a.input.grid.reaction && a.step.dt>0.) {
    status=write_chemistry(a,options,report);
    if(!status) return status;
  }
  std::uint64_t counts[]{ledger.cuts,ledger.failed,ledger.shared,ledger.reduced,ledger.contacts,a.step.wall_tails};
  if(MPI_Allreduce(MPI_IN_PLACE,balance.data(),int(balance.size()),MPI_DOUBLE,MPI_SUM,a.comm)!=MPI_SUCCESS ||
     MPI_Allreduce(MPI_IN_PLACE,bounds,5,MPI_DOUBLE,MPI_MIN,a.comm)!=MPI_SUCCESS ||
     MPI_Allreduce(MPI_IN_PLACE,counts,6,MPI_UINT64_T,MPI_SUM,a.comm)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,868U};
  return output_collective_stage(a.comm,[&]() -> Status {
    if(a.rank) return {};
    const bool reacting=a.input.grid.reaction!=nullptr;
    auto source=[&](std::size_t k){ return reacting && k>=5?balance[3*w+1+k-5]:0.; };
    auto phase=[&](std::size_t k) {
      return ledger.phase.empty()?0.:balance[3*w+1+ledger.production.size()+k];
    };
    auto error=[&](std::size_t k) {
      return balance[k]-balance[w+k]-balance[2*w+k]-(k==1?balance[3*w]:0.)-source(k)-phase(k);
    };
    if(monitor) {
      const auto path=options.run_directory/"screen";
      std::ostringstream log;
      if(!std::filesystem::exists(path))
        log<<"step time_s dt_s cfl p_min_Pa p_max_Pa T_min_K T_max_K Mach_max mass_kg energy_J "
             "mass_error_kg energy_error_J retries downgraded failed shared shared_reduced contacts\n";
      log<<std::setprecision(17)<<report.accepted_steps<<" "<<report.final_time<<" "<<ledger.last_dt
         <<" "<<a.step.peak_cfl<<" "<<bounds[0]<<" "<<-bounds[1]<<" "<<bounds[2]<<" "<<-bounds[3]
         <<" "<<-bounds[4]<<" "<<balance[0]<<" "<<balance[4]<<" "<<error(0)<<" "<<error(4)
         <<" "<<ledger.retries;
      for(unsigned k=0;k<5;++k) log<<" "<<counts[k];
      log<<"\n";
      if(!output_write_file(path,log.str(),true,&report.io_failure))
        return {StatusCode::io_failure,868U};
    }
    if(diagnostics && report.block_pressure && a.step.dt>0.) {
      const auto path=options.run_directory/"pressure.csv";
      std::ostringstream out;
      const bool stages=a.input.blocks && a.input.blocks->time==PressureTime::gkc;
      if(!std::filesystem::exists(path))
        out<<"step,time_s,dt_s,updates,bicgstab_iterations,eos_relative,velocity_over_sound,"
             "max_cell_continuity_kg_s"<<(stages?",conserved_relative":"")<<'\n';
      out<<report.accepted_steps<<','<<std::setprecision(17)<<report.final_time<<','
         <<a.step.dt<<','<<a.step.pressure_updates<<','<<a.step.pressure_iterations<<','
         <<a.step.pressure_error<<','<<a.step.predictor_error<<','<<a.step.continuity_kg_s;
      if(stages) out<<','<<a.step.conserved_error;
      out<<'\n';
      if(!output_write_file(path,out.str(),true,&report.io_failure))
        return {StatusCode::io_failure,868U};
    }
    if(diagnostics && counts[5]) {
      const auto tail=options.run_directory/"wall_tail.csv";
      std::ostringstream out;
      if(!std::filesystem::exists(tail)) out<<"step,time_s,extended_stage_faces\n";
      out<<report.accepted_steps<<','<<std::setprecision(17)<<report.final_time<<','<<counts[5]<<'\n';
      if(!output_write_file(tail,out.str(),true,&report.io_failure))
        return {StatusCode::io_failure,868U};
    }
    if(diagnostics) {
      const auto path=options.run_directory/"balance.csv";
      std::ostringstream log;
      if(!std::filesystem::exists(path))
        log<<"step,time_s,quantity,initial,current,inward,wall,"<<(reacting?"chemistry,":"")
           <<(ledger.phase.empty()?"":"phase,")<<"error\n";
      log<<std::setprecision(17);
      for(std::size_t k=0;k<w;++k) {
        log<<report.accepted_steps<<','<<report.final_time<<','
           <<(k==0?"mass":k<5?gas_fields[k].name:a.input.names[k-5])<<','<<balance[w+k]<<','<<balance[k]<<','
           <<balance[2*w+k]<<','<<(k==1?balance[3*w]:0.)<<',';
        if(reacting) log<<source(k)<<',';
        if(!ledger.phase.empty()) log<<phase(k)<<',';
        log<<error(k)<<'\n';
      }
      if(!output_write_file(path,log.str(),true,&report.io_failure))
        return {StatusCode::io_failure,868U};
    }
    return {};
  },&report.io_failure);
}
}  // namespace hundun::detail
