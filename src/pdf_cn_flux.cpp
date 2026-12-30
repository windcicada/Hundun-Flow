// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow_trial_detail.hpp"

namespace hundun {

using plan_detail::kLocalFlux;

Status ProductDriver::Impl::Trial::correct_esf_for_flux(CnSweep& cn, ConstFaceFluxView target_flux,bool audit, double& residual,bool intermediate) {
  cn.predictor_update=0.;
  FieldView iterate,next;
  auto local=runtime_write_view(product.fields.esf_iter,iterate);
  if(local)local=runtime_write_view(product.fields.esf_old,next);
  local=product.reductions.consensus(local);if(!local)return local;
  iterate.field=product.fields.esf_mean;
  if(!audit) {
    std::size_t i{};
    for(int z=0;z<cells.z;++z)for(int y=0;y<cells.y;++y)for(int x=0;x<cells.x;++x,++i)
      cn.mixture_energy_residual[i]=trial_enthalpy.unchecked({x,y,z},0)-
          esf_mean_anchor.unchecked({x,y,z},product.fields.esf_components-1);
  }
  std::array<FieldView,UINT8_MAX> mean_scalars{};
  std::size_t si{},pi{};
  for(std::size_t j=0;j<product.fields.scalars.size();++j)
    mean_scalars[j]=product.fields.scalar_roles[j]==TransportedScalarRole::species
        ? run.species_trial[si++] : run.passive_trial[pi++];
  const auto density=product.spray.enabled() ? as_const(post_rho) : rho_history.accepted;
  const auto close=[&](FieldView frame) {
    return close_esf_boundaries({&frame,1},{},trial_enthalpy,
        {mean_scalars.data(),product.fields.scalars.size()},density,
        as_const(trial_velocity),attempt_pressure_reference,!intermediate);
  };
  residual=0;
  local=esf_energy_ledger.start_correction();
  // The composition balance is consumed only after the endpoint
  // and its audit. Both rebuild the pressure sums from all fields.
  // The enthalpy ledger above is needed on every predictor.
  const bool collect_composition = !intermediate && esf_composition_ledger.active();
  if(collect_composition) {
    esf_composition_ledger.start_pressure();
    port_rates.start_pressure(target_flux);
    const auto active=product.ibm_equations ? product.ibm_equations->cell_activity() : Span<const std::uint8_t>{};
    esf_composition_ledger.add_total(detail::CompositionBalanceLedger::pressure,
        detail::CompositionBalanceLedger::flux_sum(product.equations.kernels(),target_flux,active)-
        detail::CompositionBalanceLedger::flux_sum(product.equations.kernels(),accepted_flux,active));
  }
  local=product.reductions.consensus(local);if(!local)return local;
  const auto heat_component=product.fields.esf_components-1;
  // The field solves close their own physical and MPI ghosts. Their
  // equal mean supplies the anchor trace for the energy flux difference.
  for(int z=-1;z<=cells.z;++z)for(int y=-1;y<=cells.y;++y)for(int x=-1;x<=cells.x;++x)
    if(int(x<0 || x>=cells.x)+int(y<0 || y>=cells.y)+int(z<0 || z>=cells.z)==1)
      esf_mean_anchor.unchecked({x,y,z},heat_component)=0;
  for(std::size_t f=0;f<product.fields.esf_fields.size();++f) {
    ConstFieldView seed;
    local=product.esf.correction_seed(f,product.fields.esf_mean,
        {step.accepted_step,step.generation,1},seed);
    local=product.reductions.consensus(local);if(!local)return local;
    detail::StatisticalFluxReport solved;
    local=detail::correct_statistical_flux(product.equations.kernels(),density,seed,
        accepted_flux,target_flux,step.dt,
        product.topology ? product.topology->region() : Span<const std::uint8_t>{},
        false,product.boundary,as_const(trial_velocity),iterate,next,
        product.esf_transport_halo,178,product.reductions,close,solved,
        as_const(esf_trial[f]),audit,
        product.ibm_equations ? &*product.ibm_equations : nullptr,
        product.use_flux_iteration_halo ? &product.flux_iteration_halo : nullptr,
        product.esf.line_storage(),product.esf.flux_stencil(),
        (product.development_mask & kLocalFlux)!=0,intermediate);
    cn.predictor_update=std::max(cn.predictor_update,solved.predictor_update);
    if(!local) {
      if(solved.failure_reason) {
        int rank{};MPI_Comm_rank(run.communicator,&rank);
        const auto c=solved.failure_cell;
        std::fprintf(stderr,"esf_flux_input field=%zu rank=%d reason=%u global=%d,%d,%d values=%.17g,%.17g,%.17g\n",
            f,rank,solved.failure_reason,c.x+product.patch.begin.x,c.y+product.patch.begin.y,c.z+product.patch.begin.z,
            solved.failure_values[0],solved.failure_values[1],solved.failure_values[2]);
      }
      return local;
    }
    auto h=as_const(iterate);h.base+=heat_component*h.component_stride;h.components=1;h.field=product.fields.enthalpy;
    local=esf_energy_ledger.add_pressure(product.boundary,h,as_const(trial_velocity),accepted_flux,target_flux);
    if(local && collect_composition) {
      const auto mapping=product.reaction.species_indices();
      const auto active=product.ibm_equations ? product.ibm_equations->cell_activity() : Span<const std::uint8_t>{};
      for(std::size_t c=0;c<mapping.size;++c) {
        auto q=as_const(iterate);q.base+=mapping.data[c]*q.component_stride;q.components=1;
        port_rates.pressure(c,product.boundary,q,as_const(trial_velocity),accepted_flux,target_flux);
        esf_composition_ledger.add_pressure(c,detail::CompositionBalanceLedger::pressure_sum(
            product.equations.kernels(),product.boundary,q,as_const(trial_velocity),
            accepted_flux,target_flux,active));
      }
    }
    local=product.reductions.consensus(local);if(!local)return local;
    for(int z=-1;z<=cells.z;++z)for(int y=-1;y<=cells.y;++y)for(int x=-1;x<=cells.x;++x)
      if(int(x<0 || x>=cells.x)+int(y<0 || y>=cells.y)+int(z<0 || z>=cells.z)==1)
        esf_mean_anchor.unchecked({x,y,z},heat_component)+=h.unchecked({x,y,z},0)/product.fields.esf_fields.size();
    residual=std::max(residual,solved.convergence_residual);
    if(solved.composition_closure>2e-12 ||
        solved.mass_pairing_residual>detail::ScalarMassRemap::tolerance)
      return {StatusCode::numerical_failure,17855};
    if(!audit) {
      local=copy_interior(as_const(iterate),esf_trial[f]);
      local=product.reductions.consensus(local);if(!local)return local;
      report.cold.species_iterations+=solved.iterations;
    }
  }
  // Each provisional halo closure needs its own physical Y and h.
  // The native mean targets are unused during the field sweeps.
  // Restore them once, at the same pre-publication mean as before.
  if (intermediate) {
    local=close_esf_boundaries({},{},trial_enthalpy,
        {mean_scalars.data(),product.fields.scalars.size()},density,
        as_const(trial_velocity),attempt_pressure_reference);
    local=product.reductions.consensus(local);
    if(!local)return local;
  }
  if(!audit) {
    update_esf_mean(cn.mixture_energy_residual.data());
    std::fill(cn.mixture_energy_residual.begin(),cn.mixture_energy_residual.end(),0.);
    ++report.cold.species_solve_calls;
  }
  return {};
}

}  // namespace hundun
