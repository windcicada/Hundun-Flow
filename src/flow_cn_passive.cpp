// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "thermo_diffusion_detail.hpp"
#include "flow_trial_detail.hpp"
#include "flow_mixture_step_detail.hpp"

namespace hundun {

using plan_detail::append_scalar_halo_views;
using plan_detail::kProductBinding;
using plan_detail::make_pressure_face_views;

Status ProductDriver::Impl::Trial::solve_cold_passives(CnSweep& cn, ConstFaceFluxView flux) {
  // Passive quantities use the accepted history and the terminal physical
  // mass flux. Their transport is independent of the pressure/EOS solve.
  if(run.passive_trial.empty())return {};
  detail::ScalarWork passive_work;
  if(!run.scalar_remap || !run.passive_factor || run.passive_rows.empty())
    return {StatusCode::invalid_plan,kProductBinding};
  FieldView diagonal,rhs,residual,gamma,variation,linear_rhs,increment,backup;
  auto s=runtime_write_view(product.fields.pressure_energy_e_h,diagonal);
  if(s)s=runtime_write_view(product.fields.pressure_energy_continuity_residual,rhs);
  if(s)s=runtime_write_view(product.fields.pressure_energy_energy_residual,residual);
  if(s)s=runtime_write_view(product.fields.scalar_diffusivity,gamma);
  if(s)s=runtime_write_view(product.fields.pressure_energy_candidate_pressure_correction,variation);
  if(s)s=runtime_write_view(product.fields.pressure_rhs,linear_rhs);
  if(s)s=runtime_write_view(product.fields.pressure_correction,increment);
  if(s)s=runtime_write_view(product.fields.pressure_energy_candidate_enthalpy,backup);
  FaceFieldView ax,ay,az;
  if(s)s=make_pressure_face_views(product.energy_assembly_face_storage,cells,ax,ay,az);
  s=product.reductions.consensus(s);if(!s)return s;
  const detail::ScalarCorrectionStorage storage{{diagonal,rhs,residual,ax,ay,az},
      variation,linear_rhs,increment,backup};
  auto state=equation_state;
  state.independent_species={run.species_history.data(),run.species_history.size()};
  state.passive_scalars={run.passive_history.data(),run.passive_history.size()};
  std::array<ConstFieldView,UINT8_MAX> diffusivities{};
  const auto nd=run.species_history.size()+run.passive_history.size();
  if(nd>diffusivities.size())return {StatusCode::invalid_plan,kProductBinding};
  std::fill_n(diffusivities.begin(),nd,as_const(gamma));
  auto scalar_material=material;
  scalar_material.scalar_mass_diffusivity={diffusivities.data(),nd};
  EquationAssemblyContext context;
  context.dt=step.dt;context.bdf={1/step.dt,-1/step.dt,0,1};context.time=step.generation;
  context.geometry=product.geometry.topology_revision();context.boundary=product.boundary.revision();
  context.thermo=product.thermodynamics.fingerprint();context.transport=product.transport.fingerprint();
  context.contribution_stage=1;context.scope=EquationAssemblyScope::final_conservative;
  context.box=full_box;context.mass_flux=flux;context.face_flux=flux.revision;
  context.face_flux_authority=flux.certificate.authority();context.face_flux_storage=flux.certificate.storage();
  context.face_flux_revision_domain=flux.certificate.revision_domain();
  if(report.cold.pdf_before_flow) {
    context.scope=EquationAssemblyScope::momentum_predictor;
    context.provisional_mass_flux=true;
  }
  context.immersed_interface=product.ibm_equations ? &*product.ibm_equations : nullptr;
  context.wall_treatment=product.ibm_equations ? &product.turbulence : nullptr;
  auto spatial=pressure_energy_candidate_density;
  ScalarMidpointView scalar_midpoint;
  FaceFluxView limiter_workspace{energy_fixed_x_enthalpy,energy_fixed_y_enthalpy,
      energy_fixed_z_enthalpy,step.generation};
  MixtureTransportFaces limiter;
  const auto refresh_all=[&]() {
    std::size_t count{};
    append_scalar_halo_views(product.fields,run.species_trial,run.passive_trial,run.halo_views,count);
    return run.scalar_remap->close_candidate_scalars({run.halo_views.data(),count},boundary_values,product.reductions);
  };
  s=refresh_all();if(!s)return s;
  for(std::size_t q=0;q<run.passive_trial.size();++q) {
    const auto original=run.passive_trial[q];
    auto &trial=run.passive_trial[q];auto &scalar=run.passive_history[q];
    scalar.trial=as_const(trial);
    const auto &spec=*product.equations.scalars().spec(q);
    for(int z=-1;z<=cells.z;++z)for(int y=-1;y<=cells.y;++y)for(int x=-1;x<=cells.x;++x) {
      if(int(x<0||x>=cells.x)+int(y<0||y>=cells.y)+int(z<0||z>=cells.z)>1)continue;
      const Int3 c{x,y,z};const double mu=molecular_viscosity.unchecked(c,0);
      gamma.unchecked(c,0)=detail::schmidt_coefficient(mu, std::max(0., effective_viscosity.unchecked(c,0)-mu), spec);
    }
    const auto assemble=[&](EquationAssemblyCertificate &certificate) -> Status {
      // The thermal audit has consumed its midpoint scratch. Reuse it
      // for q_mid while the limiter is frozen on the endpoint iterate,
      // matching condif -> cmod with the same accepted q history.
      spatial.field=trial.field;spatial.revision=trial.revision;
      for(int z=-2;z<cells.z+2;++z)for(int y=-2;y<cells.y+2;++y)for(int x=-2;x<cells.x+2;++x) {
        if(int(x<0||x>=cells.x)+int(y<0||y>=cells.y)+int(z<0||z>=cells.z)>1)continue;
        const Int3 c{x,y,z};
        spatial.unchecked(c,0)=.5*trial.unchecked(c,0)+.5*scalar.accepted.unchecked(c,0);
      }
      scalar_midpoint.value=as_const(spatial);context.scalar_midpoint=&scalar_midpoint;
      context.mixture_transport=nullptr;
      if(product.schemes.passive_scalar()!=ConvectionScheme::central2) {
        const auto coordinate=as_const(trial);
        const auto prepared=prepare_cartesian_mixture_transport(product.equations.kernels(),
            {&coordinate,1},{},as_const(gamma),flux,limiter_workspace,context.time,limiter,
            context.immersed_interface,MixtureFlatStencilPolicy::upwind_constraint);
        if(!prepared)return prepared;
        context.mixture_transport=&limiter;
      }
      return assemble_scalar(product.equations.scalars(),q,state,scalar_material,{},context,
          storage.equation,certificate);
    };
    const auto refresh=[&](FieldView &) {return refresh_all();};
    double scalar_scale=0.,local_scale=0.;
    for(int z=0;z<cells.z;++z)for(int y=0;y<cells.y;++y)for(int x=0;x<cells.x;++x)
      local_scale=std::max(local_scale,std::abs(state.density.accepted.unchecked({x,y,z},0)*scalar.accepted.unchecked({x,y,z},0)));
    s=product.reductions.checked_max({&local_scale,1},{&scalar_scale,1});if(!s)return s;
    scalar_scale=std::max(1e-15,scalar_scale)/(product.cold_stopping ? product.cold_stopping->reference_time : step.dt);
    bool converged=false;
    for(unsigned sweep=0;sweep<(report.cold.pdf_before_flow ? 2U : 64U);++sweep) {
      EquationAssemblyCertificate certificate;
      const auto assembly_begin=MPI_Wtime();
      s=assemble(certificate);
      passive_work.assembly+=MPI_Wtime()-assembly_begin;++passive_work.assemblies;
      double maximum[2]{},sums[2]{};
      for(int z=0;z<cells.z && s;++z)for(int y=0;y<cells.y;++y)for(int x=0;x<cells.x;++x) {
        const Int3 c{x,y,z};
        if(product.topology && !product.topology->is_fluid_global(
            {x+product.patch.begin.x,y+product.patch.begin.y,z+product.patch.begin.z}))continue;
        const double old=scalar.accepted.unchecked(c,0),value=trial.unchecked(c,0);
        const double volume=detail::cell_volume(product.equations.kernels(),c);
        const double r=residual.unchecked(c,0)/volume;
        const double scale=(state.density.accepted.unchecked(c,0)+state.density.trial.unchecked(c,0))/step.dt*
            std::max({1.,std::abs(old),std::abs(value)});
        if(!std::isfinite(value) || !std::isfinite(r) || !std::isfinite(scale) || scale<=0)
          s={StatusCode::numerical_failure,17874};
        maximum[0]=std::max(maximum[0],std::abs(r)/(report.cold.pdf_before_flow ? scalar_scale : scale));
        maximum[1]=std::max(maximum[1],std::abs(r));
        sums[0]+=volume*r;sums[1]+=volume*scale;
      }
      double global[2]{},balance[2]{};
      s=product.reductions.checked_max({maximum,2},{global,2},s);
      if(s)s=product.reductions.checked_sum({sums,2},{balance,2});
      if(!s)return s;
      if((report.cold.pdf_before_flow && (sweep==1 || global[0]<1e-3)) ||
         (!report.cold.pdf_before_flow && global[0]<128*std::numeric_limits<double>::epsilon())) {
        report.cold.passive_residual=std::max(report.cold.passive_residual,global[0]);
        const double defect=std::abs(balance[0])/std::max(balance[1],1e-300);
        report.cold.passive_balance_defect=std::max(report.cold.passive_balance_defect,defect);
        int rank{};MPI_Comm_rank(run.communicator,&rank);
        if(rank==0)std::fprintf(stdout,"cold_passive field=%u sweeps=%u residual=%.17g raw_residual=%.17g balance=%.17g temporal=CN step_committed=0\n",
            unsigned(spec.field),sweep,global[0],global[1],defect);
        converged=true;break;
      }
      auto& scalar_workspace=report.cold.pdf_before_flow ? product.transport_krylov_workspace : cn.equation_workspace;
      const LinearIdentity identity{detail::product_mix(product.equations.scalars().fingerprint(),q+1),
          step.generation,product.geometry.fingerprint(),scalar_workspace.fingerprint(),
          detail::product_mix(step.generation,UINT64_C(0x50415353495645)+sweep)};
      run.passive_factor->reset_identity(identity);
      detail::ScalarCorrectionRuntime runtime{run.passive_rows,*run.passive_factor,product.krylov_halo,
          scalar_workspace,product.reductions,identity,report.cold.pdf_before_flow
              ? LinearSolveControl{1e-3*scalar_scale,0.,20,21,0,true,true,true} : cn.equation_solve,&passive_work};
      detail::ScalarRowProblem problem{product.equations.kernels(),product.boundary,BoundaryStage::scalar,
          product.schemes.passive_scalar(),as_const(trial_velocity),context,state.density,scalar,trial,false};
      const auto solved=detail::correct_scalar(problem,storage,runtime,assemble,refresh,&certificate);
      ++report.cold.passive_solve_calls;report.cold.passive_iterations+=solved.iterations;
      if(!solved.status)return solved.status;
    }
    if(!converged)return {StatusCode::rejected_step,17874};
    trial=original;scalar.trial=as_const(trial);
    run.passive_accepted[q]=as_const(trial);
  }
  return detail::report_scalar_work("passive",passive_work,run.communicator);
}

}  // namespace hundun
