// SPDX-License-Identifier: Apache-2.0
#include "pdf_blocks_detail.hpp"
#include "pdf_material_detail.hpp"
#include "io_output_detail.hpp"

#include <iomanip>
#include <sstream>

namespace hundun::detail {

bool BlockSamples::fields(GasRun& a,std::size_t i,double& variance,double& energy,double& rate) {
  const auto& opt=a.input.block_pdf;
  const BlockView u{a.states.data(),a.samples.data(),width,stride};
  variance=field_variance(u,i,opt,width,width);
  energy=rate=0.;
  const auto ns=std::size_t(width-5);
  GasRecovery q{};
  q.primitive.fractions={work.sample.data()+ns,ns};
  for(int f=0;f<opt.fields;++f) {
    const int k=width+f*(width-4);
    const auto value=u(i,k+width-5)/u(i,0);
    energy+=value*value/opt.fields;
    if(!a.input.grid.reaction) continue;
    const auto v=pdf_sample(u,i,k,{work.sample.data(),ns});
    double heat{};
    if(!a.input.gas.recover(v,q) || !a.input.reaction.heat_rate(a.input.gas,q.primitive,heat))
      return false;
    rate+=heat/opt.fields;
  }
  return true;
}

Status write_block_pdf(const GasRun& a,const ApplicationRunOptions& options,ApplicationRunReport& report) {
  const auto& p=*a.blocks->pdf;
  const auto& w=p.work;
  const auto& r=w.roots;
  double sum[]{w.before,w.forced,w.mixed,p.spread,w.limited,w.loss,w.noisy,w.noise_limited,
               w.noise_loss,w.noise_gain,r.single,r.seeded,r.continued,r.weak,r.unresolved,
               r.conflict,r.mass,r.kappa,p.two_way,p.through,w.balanced,w.contracted,p.deposits,
               p.phase[0],p.phase[1],p.phase[2],p.phase[3],p.phase[4],p.phase[5]};
  double peak[]{-p.minimum,p.maximum,p.defect,w.residual,r.residual,w.max_transfer};
  if(MPI_Allreduce(MPI_IN_PLACE,sum,int(std::size(sum)),MPI_DOUBLE,MPI_SUM,a.comm)!=MPI_SUCCESS ||
     MPI_Allreduce(MPI_IN_PLACE,peak,int(std::size(peak)),MPI_DOUBLE,MPI_MAX,a.comm)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,894U};
  peak[0]=-peak[0];
  return output_collective_stage(a.comm,[&]() -> Status {
    if(a.rank) return {};
    const auto path=options.run_directory/"samples.csv";
    std::ostringstream log;
    if(!std::filesystem::exists(path))
      log<<"step,time_s,dt_s,fields,model,draw,before_kg,forced_kg,mixed_kg,reacted_kg,"
             "limited,variance_loss_kg,noisy,noise_limited,noise_loss_kg,noise_gain_kg,"
             "single,seeded,continued,weak,unresolved,conflict,root_mass_kg,kappa_mass_kg,"
             "two_way_faces,absolute_flow_kg_s,balanced,contracted,"
             "source_cells,gas_kg,px_N_s,py_N_s,pz_N_s,energy_J,vapor_kg,"
             "min_Y,max_variance,max_center_error,"
             "max_variance_error,max_root_error,max_transfer_Y\n";
    log<<std::setprecision(17)<<report.accepted_steps<<','<<report.final_time<<','<<a.step.dt
       <<','<<a.input.block_pdf.fields<<','<<(a.input.block_pdf.root?"reactant_root_v1":"iem")
       <<','<<w.index;
    for(double v:sum) log<<','<<v;
    for(double v:peak) log<<','<<v;
    log<<'\n';
    return output_write_file(path,log.str(),true,&report.io_failure)?Status{}:
        Status{StatusCode::io_failure,894U};
  },&report.io_failure);
}

}  // namespace hundun::detail
