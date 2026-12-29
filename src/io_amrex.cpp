// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_detail.hpp"
#include <AMReX_MultiFabUtil.H>
#include "io_output_detail.hpp"
#ifndef AMREX_USE_GPU
#include "io_spray_rows_detail.hpp"
#endif

#include <AMReX_ParallelDescriptor.H>
#include <AMReX_PlotFileUtil.H>

#include <algorithm>
#include <cerrno>
#include <fstream>
#include <iomanip>
#include <sstream>
#if defined(__linux__)
#include <sys/resource.h>
#endif

namespace hundun::detail {

#ifndef AMREX_USE_GPU
std::vector<double> GasHierarchy::inventory(unsigned stage) {
  std::vector<long double> sums(width);
  for(int l=0;l<=finestLevel();++l) {
    const auto& a=levels[l].stage(stage);
    for(ax::MFIter m(a);m.isValid();++m) {
      const auto src=a.const_array(m);
      const auto v=block_view(m.validbox(),m.fabbox(),Geom(l)).volume();
      const GasDuct duct{input.areas.empty()?nullptr:input.areas.data(),Geom(l).CellSize(0)};
      const bool masked=l<finestLevel();
      const auto active=masked?leaf.const_array(m):ax::Array4<const int>{};
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        if((masked && !active(it())) || (!input.fluid_marker.empty() && solid(l,it()))) continue;
        const double volume=duct.area?duct.volume(it()[0]):
          input.amr.orifice.last?v*levels[l].plate.section(it()).fraction():v;
        for(int k=0;k<width;++k) sums[k]+=volume*src(it(),k);
      }
    }
  }
  return {sums.begin(),sums.end()};
}

#endif

Status GasHierarchy::plot(const std::filesystem::path& path,const ApplicationRunReport& report) {
  ax::Vector<std::string> names;
  for(int k=0;k<width;++k)
    names.push_back(k<5?gas_fields[k].name:"rho_"+input.names[k-5]);
  if(input.amr.thermal_moment) names.emplace_back("unresolved_internal_energy_J_m3");
  for(int f=0;f<input.amr.pdf.fields;++f) {
    const auto label="field"+std::to_string(f+1)+"_d_";
    for(int k=5;k<width;++k) names.push_back(label+"rho_"+input.names[k-5]);
    names.push_back(label+"rho_e");
  }
  if(input.amr.pdf.root) for(const char* k:{"valid","vote","s","kappa"})
    names.push_back(std::string("rho_root_")+k);
  ax::Vector<const ax::MultiFab*> data;
  for(int l=0;l<=finestLevel();++l) data.push_back(&levels[l].state);
#ifndef AMREX_USE_GPU
  std::array<ax::MultiFab,2> exposed;
  const bool pasr=input.reaction.pasr();
  const bool masked=input.amr.orifice.last || !input.fluid_marker.empty();
  // Plot-only fields follow the conservative data. Expose both in the
  // same allocation so a marker cannot replace the PaSR viscosity.
  if(pasr || masked) {
    const bool les=pasr && levels[0].mixing.isDefined();
    if(les && !refresh_eddy(0,report.final_time)) return {StatusCode::numerical_failure,895U};
    if(pasr) names.emplace_back("eddy_viscosity_Pa_s");
    if(masked) names.emplace_back("fluid_volume_fraction");
    for(int l=0;l<=finestLevel();++l) {
      exposed[l].define(boxArray(l),DistributionMap(l),columns+int(pasr)+int(masked),0);
      ax::MultiFab::Copy(exposed[l],levels[l].state,0,0,columns,0);
      if(les) ax::MultiFab::Copy(exposed[l],levels[l].mixing,0,columns,1,0);
      else if(pasr) exposed[l].setVal(0.,columns,1,0);
      data[l]=&exposed[l];
    }
  }
  if(input.amr.kapila) {
    for(const char* label:{"mass_density_0","mass_density_1","alpha_0","alpha_1",
                           "pressure_Pa","temperature_0_K","temperature_1_K"})
      names.emplace_back(label);
    int failed{};
    std::vector<double> y(width-5);
    for(int l=0;l<=finestLevel();++l) {
      exposed[l].define(boxArray(l),DistributionMap(l),columns+3,0);
      ax::MultiFab::Copy(exposed[l],levels[l].state,0,0,columns,0);
      for(ax::MFIter m(exposed[l]);m.isValid();++m) {
        const auto src=levels[l].state.const_array(m);
        const auto out=exposed[l].array(m);
        for(ax::BoxIterator it(m.validbox());it.ok();++it) {
          GasFace q{};
          StreamState s{};
          if(!stream_state(src,it(),{y.data(),y.size()},q,s)) {failed=1;break;}
          out(it(),columns)=q.pressure_pa;
          for(int j=0;j<2;++j) out(it(),columns+1+j)=s.temp[j];
        }
      }
      data[l]=&exposed[l];
    }
    ax::ParallelDescriptor::ReduceIntMax(failed);
    if(failed) return {StatusCode::numerical_failure,895U};
  }
  if(masked) {
    const int slot=columns+int(pasr);
    for(int l=0;l<=finestLevel();++l) {
      for(ax::MFIter m(exposed[l]);m.isValid();++m) {
        const auto out=exposed[l].array(m);
        for(ax::BoxIterator it(m.validbox());it.ok();++it) {
          const double fraction=input.amr.orifice.last?levels[l].plate.section(it()).fraction():
                                solid(l,it())?0.:1.;
          if(!fraction) for(int k=0;k<slot;++k) out(it(),k)=0.;
          out(it(),slot)=fraction;
        }
      }
    }
    if(!input.amr.subcells.mixed.empty()) {
      // Solid children have zero output. Restrict extensive amounts first,
      // then expose each mixed parent's densities per unit gas volume.
      ax::average_down(exposed[1],exposed[0],0,slot+1,refRatio(0));
      for(ax::MFIter m(exposed[0]);m.isValid();++m) {
        const auto a=exposed[0].array(m);
        for(ax::BoxIterator it(m.validbox());it.ok();++it) {
          const double alpha=a(it(),slot);
          if(alpha>0. && alpha<1.) for(int k=0;k<slot;++k) a(it(),k)/=alpha;
        }
      }
    }
  }
#endif
  ax::WriteMultiLevelPlotfile(path.generic_string(),finestLevel()+1,data,names,Geom(),report.final_time,
                              ax::Vector<int>(finestLevel()+1,int(report.accepted_steps)),refRatio());
  // Stamped after the plot write. This identifies the thermodynamic
  // closure used to interpret conserved fields, not a continuation file.
  int failed{};
  if(!run.rank) {
    std::ostringstream header;
    header<<"HUNDUN_PLOT 1 SI "<<input.identity<<' '<<input.gas.thermo().fingerprint()
          <<' '<<report.accepted_steps<<' '<<std::setprecision(17)<<report.final_time
          <<' '<<finestLevel()+1<<' '<<names.size()<<'\n';
    if(!output_write_file(path/"Hundun",header.str())) failed=1;
  }
  ax::ParallelDescriptor::ReduceIntMax(failed);
  return failed?Status{StatusCode::io_failure,888U}:Status{};
}

std::string GasHierarchy::cost_row(std::uint64_t step,double time,double output,bool header) const {
  const auto& p=profile;
  std::ostringstream out;
  if(header) {
    out<<"step,time_s,rank,levels,cap_s,cfl_dt_s,accepted_dt_s,limit,halvings,"
         "advance_s,retry_s,transport_s,mix_s,chem1_s,chem2_s,join1_s,join2_s,"
         "exchange_s,face_s,sync_s,reduce_s,regrid_s,output_s";
    for(int l=0;l<2;++l) {
      out<<",wave_"<<l<<",diffusion_"<<l<<",ceiling_"<<l;
      for(int h=1;h<=2;++h)
        out<<",react_"<<l<<'_'<<h<<"_s,samples_"<<l<<'_'<<h
           <<",active_"<<l<<'_'<<h<<",rhs_"<<l<<'_'<<h;
    }
    if(cost_columns!=CostColumns::basic)
      out<<",react_assign_s,react_scatter_s,react_gather_s,react_remote";
    out<<'\n';
  }
  out<<std::setprecision(17)<<step<<','<<time<<','<<run.rank<<','<<p.count<<','
     <<p.cap<<','<<p.candidate<<','<<run.step.dt<<','
     <<(run.step.halvings?"retry":input.amr.pressure && input.control.resolve_frequency_hz>0.?
        p.pressure_bound:p.cap<=p.candidate?"cap":"cfl")<<','<<run.step.halvings
     <<','<<p.elapsed<<','<<p.retry<<','<<p.transport<<','<<p.mixing
     <<','<<p.chemistry[0]<<','<<p.chemistry[1]<<','<<p.waiting[0]<<','<<p.waiting[1]
     <<','<<p.exchange<<','<<p.flux<<','<<p.sync<<','<<p.reduce<<','<<p.regrid<<','<<output;
  for(const auto& l:p.level) {
    out<<','<<l.wave<<','<<l.diffusion<<','<<l.peak;
    for(const auto& h:l.chemistry)
      out<<','<<h.seconds<<','<<h.cells<<','<<h.active<<','<<h.rhs;
  }
  if(cost_columns!=CostColumns::basic)
    out<<','<<p.assign<<','<<p.scatter<<','<<p.gather<<','<<p.remote;
  out<<'\n';
  return out.str();
}

Status GasHierarchy::write(const ApplicationRunOptions& options,ApplicationRunReport& report,
                            bool monitor,bool diagnostics,bool visit,bool restart) {
  const auto t=MPI_Wtime();
  const auto& path=options.run_directory;
  const auto step=report.accepted_steps;
  if(restart) {
    const auto saved=checkpoint(path,report);
    if(!saved) return saved;
  }
  if(visit) {
    const auto plotted=plot(path/("plt"+std::to_string(step)),report);
    if(!plotted) return plotted;
  }
#ifndef AMREX_USE_GPU
  if(face_pressure && run.step.dt>0. &&
     (diagnostics || (visit && !input.transport.internal.zones.empty()))) {
    const auto status=write_gas_surfaces(run,options,report);
    if(!status) return status;
  }
#endif
  const double written=MPI_Wtime()-t;
  io_seconds+=written;
  if(!monitor && !diagnostics && !restart && !visit) return {};
  auto mass=inventory();
  const auto& log=run.ledger;
  std::vector<double> sums(mass);
  sums.insert(sums.end(),log.initial.begin(),log.initial.end());
  sums.insert(sums.end(),log.boundary.begin(),log.boundary.end());
  sums.insert(sums.end(),log.production.begin(),log.production.end());
  if(!input.areas.empty()) sums.push_back(log.wall);
  ax::ParallelDescriptor::ReduceRealSum(sums.data(),int(sums.size()));
  const bool reacting=bool(input.grid.reaction);
  const auto& stats=run.step.reaction;
  double rx[]{double(stats.active),stats.heat_j,stats.mass_error,stats.element_error};
  const bool pasr=input.reaction.pasr();
  double mixed[]{stats.complete_heat_j,stats.reacting_mass_kg,stats.sampled_mass_kg};
  if(reacting) {
    ax::ParallelDescriptor::ReduceRealSum(rx,2);
    ax::ParallelDescriptor::ReduceRealMax(rx+2,2);
    if(pasr) ax::ParallelDescriptor::ReduceRealSum(mixed,3);
  }
  double rss{};
#if defined(__linux__)
  struct rusage usage{};
  if(getrusage(RUSAGE_SELF,&usage)==0) rss=double(usage.ru_maxrss);
#endif
  double cost[]{advance_seconds,communication,flux_seconds,io_seconds,sync_seconds,regrid_seconds,
                collective_seconds,rss,max_reduce_seconds,peak_batch_seconds,leaf_steps,cell_steps};
  ax::ParallelDescriptor::ReduceRealMax(cost,12);
  std::string diffusion,stencils,liquid,elements;
  std::vector<double> phase;
#ifndef AMREX_USE_GPU
  std::string fields,projection,aperture,materials;
  if(input.amr.kapila) {
    materials=stream_rows(step,report.final_time);
    if(materials.empty()) return {StatusCode::numerical_failure,895U};
  }
  if(input.amr.orifice.last) aperture=plate_rows(step,report.final_time);
  if(input.amr.spray.vapor>=0 && (monitor || diagnostics))
    spray_report(phase,liquid,elements,sums,step,report.final_time);
  if(input.amr.pdf.fields && (monitor || diagnostics))
    fields=pdf_rows(step,report.final_time,projection);
  if((monitor || diagnostics) && input.control.scheme==GasScheme::teno)
    stencils=stencil_rows(step,report.final_time);
  if((monitor || diagnostics) && input.grid.transport)
    diffusion=transport_rows(step,report.final_time);
#endif
  auto status=output_collective_stage(run.comm,[&]() -> Status {
    if(input.amr.profile && profile.count && diagnostics) {
      const auto file=path/("profile_"+std::to_string(run.rank)+".csv");
      // Continuations can append to an existing directory. Keep each
      // rank's original CSV width; check the header only on first use.
      bool header=false;
      if(cost_columns==CostColumns::unknown) {
        header=!std::filesystem::exists(file) || std::filesystem::is_empty(file);
        cost_columns=CostColumns::transfers;
        if(!header) {
          std::ifstream stream(file);
          std::string line;
          std::getline(stream,line);
          if(!line.empty() && line.back()=='\r') line.pop_back();
          const auto columns_line=cost_row(step,report.final_time,written,true);
          if(line==columns_line.substr(0,columns_line.find(",react_assign_s")))
            cost_columns=CostColumns::basic;
          else if(line!=columns_line.substr(0,columns_line.find('\n'))) {
            output_record_failure(&report.io_failure,IoFailureOperation::open,EINVAL,file);
            return {StatusCode::io_failure,887U};
          }
        }
      }
      const auto row=cost_row(step,report.final_time,written,header);
      if(!output_write_file(file,row,true,&report.io_failure)) return {StatusCode::io_failure,887U};
    }
#ifndef AMREX_USE_GPU
    if(visit && input.amr.spray.vapor>=0) {
      SprayTables rows(run.rank,step,report.final_time);
      observe_spray(rows);
      const auto result=rows.write(path,report.io_failure,!input.amr.spray.injectors.empty());
      if(!result) return result;
    }
#endif
    if(run.rank) return {};
#ifndef AMREX_USE_GPU
    if(input.amr.pressure && diagnostics && run.step.dt>0.) {
      const auto file=path/"pressure.csv";
      const auto& s=run.step;
      std::ostringstream line;
      if(!std::filesystem::exists(file))
        line<<"step,time_s,dt_s,updates,cg_iterations,eos_relative,velocity_over_sound,"
              "max_cell_continuity_kg_s,conserved_relative,cg_true_relative,peak_cfl,halvings\n";
      line<<step<<','<<std::setprecision(17)<<report.final_time<<','<<s.dt<<','
          <<s.pressure_updates<<','<<s.pressure_iterations<<','<<s.pressure_error<<','
          <<s.predictor_error<<','<<s.continuity_kg_s<<','<<s.conserved_error<<','
          <<s.linear.relative<<','<<s.peak_cfl<<','<<s.halvings<<'\n';
      if(!output_write_file(file,line.str(),true,&report.io_failure))
        return {StatusCode::io_failure,887U};
    }
#endif
    if(!phase.empty()) {
      if(!std::filesystem::exists(path/"spray.csv"))
        liquid="step,time_s,quantity,initial,injected,escaped,wall_impulse,to_gas,liquid,"
               "exchange_error,total_error,parcels,processed,split,terminal,feed_count,departed,"
               "migrations,fine\n"+liquid;
      if(!std::filesystem::exists(path/"elements.csv"))
        elements="step,time_s,element_index,gas_liquid_error_kg\n"+elements;
      if(!output_write_file(path/"spray.csv",liquid,true,&report.io_failure) ||
         !output_write_file(path/"elements.csv",elements,true,&report.io_failure))
        return {StatusCode::io_failure,887U};
    }
    if(!changes.empty()) {
      const auto activity=path/"regrid.csv";
      std::ostringstream rows;
      if(!std::filesystem::exists(activity)) {
        rows<<"step,time_s,revision,blocks,buffer,thermal,velocity,species,protected,"
              "max_pressure_gap,coverage,rank0_s";
        for(int k=0;k<width;++k) rows<<",delta_"<<(k<5?gas_fields[k].name:input.names[k-5]);
        if(input.amr.max_fuel_variance_loss>=0.)
          rows<<",pdf_protected,max_fuel_variance_loss,predicted_fuel_variance_loss";
        rows<<'\n';
      }
      rows<<changes;
      if(!output_write_file(activity,rows.str(),true,&report.io_failure))
        return {StatusCode::io_failure,887U};
    }
#ifndef AMREX_USE_GPU
    if(!materials.empty()) {
      const auto file=path/"streams.csv";
      if(!std::filesystem::exists(file))
        materials="step,time_s,p_min,p_max,u_min,u_max,v_min,v_max,w_min,w_max,"
                  "T0_min,T0_max,T1_min,T1_max,Y_min,Y_max,m0_kg,m1_kg,V0_m3,V1_m3,"
                  "mass_defect_kg_m3,volume_defect\n"+materials;
      if(!output_write_file(file,materials,true,&report.io_failure))
        return {StatusCode::io_failure,887U};
    }
    if(!aperture.empty()) {
      const auto file=path/"orifice.csv";
      if(!std::filesystem::exists(file))
        aperture="step,time_s,min_fraction,volume_m3,open_m2,x_minus_m2,x_plus_m2,y_minus_m2,"
                 "y_plus_m2,z_minus_m2,z_plus_m2,through_kg,impulse_x_Ns,impulse_y_Ns,impulse_z_Ns,"
                 "flow_kg_s\n"+aperture;
      if(!output_write_file(file,aperture,true,&report.io_failure)) return {StatusCode::io_failure,887U};
    }
    if(input.amr.pdf.fields) {
      constexpr auto stats="mass_kg,mean_f,mean_o,within_f,between_f,within_fo,between_fo,"
                           "total_f,within_o,rate_f_kg_s";
      const auto append=[&](const char* file,const std::string& data,const std::string& header) {
        if(data.empty()) return true;
        const auto p=path/file;
        return output_write_file(p,std::filesystem::exists(p)?data:header+"\n"+data,
                                 true,&report.io_failure);
      };
      if(!append("pdf_remap.csv",pdf.remap,std::string("step,time_s,event,")+stats) ||
         !append("pdf_projection.csv",projection,"step,time_s,transport_limited,transport_loss_kg,"
                 "noise_limited,noise_loss_kg,noise_gain_kg") ||
         !append("pdf.csv",fields,std::string("step,time_s,signs,")+stats+
                 ",transport_kg,forced_kg,mixed_kg,limited,loss_kg,forced_cells,variance_error"+
                 (input.amr.pdf.root?",single,seeded,continued,weak,unresolved,conflict,mean_kappa,"
                                     "mean_cd,cross_level,root_error,min_cd,max_cd":"")))
        return {StatusCode::io_failure,887U};
    }
#endif
    if(!monitor && !diagnostics) return {};
    if(!stencils.empty()) {
      const auto f=path/"stencil.csv";
      if(!std::filesystem::exists(f))
        stencils="step,time_s,level,smooth,selected,physical_edge,coarse_edge,compression,"
                 "material,outflow,invalid,replayed,transverse\n"+stencils;
      if(!output_write_file(f,stencils,true,&report.io_failure))
        return {StatusCode::io_failure,887U};
    }
    if(!diffusion.empty()) {
      const auto f=path/"transport.csv";
      if(!std::filesystem::exists(f))
        diffusion="step,time_s,level,dx_m,dy_m,dz_m,leaf_volume_m3,leaf_mass_kg,fluctuation_J,"
                  "max_mu_t_Pa_s,wall_sample_m,heat_in_J,shear_work_in_J,max_sum_J_kg_m2_s,"
                  "max_hJ_W_m2,max_diffusion_s_inv,max_wave_s_inv\n"+diffusion;
      if(!output_write_file(f,diffusion,true,&report.io_failure))
        return {StatusCode::io_failure,887U};
    }
    const auto file=path/"balance.csv";
    std::ostringstream b;
    b<<std::setprecision(17);
    if(!std::filesystem::exists(file))
      b<<"step,time_s,quantity,initial,current,inward,"<<(reacting?"chemistry,":"")
       <<(phase.empty()?"":"interphase,")<<(input.areas.empty()?"":"wall,")<<"error\n";
    for(int k=0;k<width;++k) {
      const double initial=sums[width+k],inward=sums[2*width+k];
      b<<step<<','<<report.final_time<<','<<(k==0?"mass":k<5?gas_fields[k].name:input.names[k-5])<<','
       <<initial<<','<<sums[k]<<','<<inward<<',';
      const double formed=reacting && k>=5?sums[3*width+k-5]:0.;
      if(reacting) b<<formed<<',';
      if(!phase.empty()) b<<phase[k]<<',';
      const double wall=!input.areas.empty() && k==1?sums.back():0.;
      if(!input.areas.empty()) b<<wall<<',';
      b<<sums[k]-initial-inward-formed-(phase.empty()?0.:phase[k])-wall<<'\n';
    }
    if(!output_write_file(file,b.str(),true,&report.io_failure)) return {StatusCode::io_failure,887U};
    if(reacting) {
      std::ostringstream row;
    if(!std::filesystem::exists(path/"chemistry.csv")) {
      row<<"step,time_s,active_half_steps,heat_estimate_J,max_mass_error,max_element_error";
      if(pasr) row<<",complete_heat_estimate_J,reacting_mass_kg,sampled_mass_kg";
      row<<'\n';
    }
      row<<std::setprecision(17)<<step<<','<<report.final_time;
      for(double x:rx) row<<','<<x;
    if(pasr) for(double x:mixed) row<<','<<x;
      row<<'\n';
      if(!output_write_file(path/"chemistry.csv",row.str(),true,&report.io_failure))
        return {StatusCode::io_failure,887U};
    }
    std::ostringstream out;
    out<<std::setprecision(17);
    if(!std::filesystem::exists(path/"screen"))
      out<<"step time_s dt_s cfl retries attempts replays advance_s exchange_s face_s write_s sync_s regrid_s reduce_s peak_rank_kib "
           "max_reduce_s max_reactor_s leaf_steps grid_steps\n";
    out<<step<<' '<<report.final_time<<' '<<run.step.dt<<' '<<run.step.peak_cfl<<' '
       <<log.retries<<' '<<attempts<<' '<<replays;
    for(double v:cost) out<<' '<<v;
    out<<'\n';
    if(!output_write_file(path/"screen",out.str(),true,&report.io_failure))
      return {StatusCode::io_failure,887U};
    return {};
  },&report.io_failure);
  if(status) changes.clear();
#ifndef AMREX_USE_GPU
  if(status) pdf.remap.clear();
#endif
#ifdef AMREX_USE_GPU
  device_stats();
#endif
  return status;
}

Status output_amrex(GasRun& run,const ApplicationRunOptions& options,ApplicationRunReport& report,
                    bool monitor,bool diagnostics,bool plot,bool restart) {
  return run.hierarchy->write(options,report,monitor,diagnostics,plot,restart);
}

}  // namespace hundun::detail
