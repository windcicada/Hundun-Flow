// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_detail.hpp"
#include "io_output_detail.hpp"

#include <AMReX_ParallelDescriptor.H>
#include <AMReX_PlotFileUtil.H>

#include <algorithm>
#include <iomanip>
#include <sstream>

namespace hundun::detail {

std::vector<double> GasHierarchy::inventory(unsigned stage) {
  std::vector<long double> sums(width);
  for(int l=0;l<=finestLevel();++l) {
    const auto& a=levels[l].stage(stage);
    for(ax::MFIter m(a);m.isValid();++m) {
      const auto src=a.const_array(m);
      const auto v=block_view(m.validbox(),m.fabbox(),Geom(l)).volume();
      const bool masked=l<finestLevel();
      const auto active=masked?leaf.const_array(m):ax::Array4<const int>{};
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        if(masked && !active(it())) continue;
        for(int k=0;k<width;++k) sums[k]+=v*src(it(),k);
      }
    }
  }
  return {sums.begin(),sums.end()};
}

void GasHierarchy::plot(const std::filesystem::path& path,const ApplicationRunReport& report) const {
  ax::Vector<std::string> names;
  for(int k=0;k<width;++k)
    names.push_back(k<5?gas_fields[k].name:"rho_"+input.names[k-5]);
  ax::Vector<const ax::MultiFab*> data;
  for(int l=0;l<=finestLevel();++l) data.push_back(&levels[l].state);
  ax::WriteMultiLevelPlotfile(path.string(),finestLevel()+1,data,names,Geom(),report.final_time,
                              ax::Vector<int>(finestLevel()+1,int(report.accepted_steps)),refRatio());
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
  if(visit) plot(path/("plt"+std::to_string(step)),report);
  io_seconds+=MPI_Wtime()-t;
  if(!monitor && !diagnostics) return {};
  auto mass=inventory();
  const auto& log=run.ledger;
  std::vector<double> sums(mass);
  sums.insert(sums.end(),log.initial.begin(),log.initial.end());
  sums.insert(sums.end(),log.boundary.begin(),log.boundary.end());
  sums.insert(sums.end(),log.production.begin(),log.production.end());
  ax::ParallelDescriptor::ReduceRealSum(sums.data(),int(sums.size()));
  const bool reacting=bool(input.grid.reaction);
  const auto& stats=run.step.reaction;
  double rx[]{double(stats.active),stats.heat_j,stats.mass_error,stats.element_error};
  if(reacting) {
    ax::ParallelDescriptor::ReduceRealSum(rx,2);
    ax::ParallelDescriptor::ReduceRealMax(rx+2,2);
  }
  double cost[]{advance_seconds,communication,flux_seconds,io_seconds,sync_seconds};
  ax::ParallelDescriptor::ReduceRealMax(cost,5);
  return output_collective_stage(run.comm,[&]() -> Status {
    if(run.rank) return {};
    const auto file=path/"balance.csv";
    std::ostringstream b;
    b<<std::setprecision(17);
    if(!std::filesystem::exists(file))
      b<<"step,time_s,quantity,initial,current,inward,"<<(reacting?"chemistry,":"")<<"error\n";
    for(int k=0;k<width;++k) {
      const double initial=sums[width+k],inward=sums[2*width+k];
      b<<step<<','<<report.final_time<<','<<(k==0?"mass":k<5?gas_fields[k].name:input.names[k-5])<<','
       <<initial<<','<<sums[k]<<','<<inward<<',';
      const double formed=reacting && k>=5?sums[3*width+k-5]:0.;
      if(reacting) b<<formed<<',';
      b<<sums[k]-initial-inward-formed<<'\n';
    }
    if(!output_write_file(file,b.str(),true,&report.io_failure)) return {StatusCode::io_failure,887U};
    if(reacting) {
      std::ostringstream row;
      if(!std::filesystem::exists(path/"chemistry.csv"))
        row<<"step,time_s,active_half_steps,heat_estimate_J,max_mass_error,max_element_error\n";
      row<<std::setprecision(17)<<step<<','<<report.final_time;
      for(double x:rx) row<<','<<x;
      row<<'\n';
      if(!output_write_file(path/"chemistry.csv",row.str(),true,&report.io_failure))
        return {StatusCode::io_failure,887U};
    }
    std::ostringstream out;
    out<<std::setprecision(17);
    if(!std::filesystem::exists(path/"screen"))
      out<<"step time_s dt_s cfl retries attempts replays advance_s exchange_s face_s write_s sync_s\n";
    out<<step<<' '<<report.final_time<<' '<<run.step.dt<<' '<<run.step.peak_cfl<<' '
       <<log.retries<<' '<<attempts<<' '<<replays;
    for(double v:cost) out<<' '<<v;
    out<<'\n';
    if(!output_write_file(path/"screen",out.str(),true,&report.io_failure))
      return {StatusCode::io_failure,887U};
    return {};
  },&report.io_failure);
}

Status output_amrex(GasRun& run,const ApplicationRunOptions& options,ApplicationRunReport& report,
                    bool monitor,bool diagnostics,bool plot,bool restart) {
  return run.hierarchy->write(options,report,monitor,diagnostics,plot,restart);
}

}  // namespace hundun::detail
