// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow_trial_detail.hpp"
#include "flow_mixture_transport_detail.hpp"

namespace hundun {

using plan_detail::kCoupledStateC1Stage;
using plan_detail::kPdfProjection;

Status ProductDriver::Impl::Trial::prepare_midpoint(CnSweep& cn, EquationAssemblyContext& context) {
  context.enthalpy_midpoint = nullptr;
  if (!product.midpoint_enthalpy) return {};
  for(int z=-2;z<cells.z+2;++z)for(int y=-2;y<cells.y+2;++y)
    for(int x=-2;x<cells.x+2;++x) {
      if(int(x<0 || x>=cells.x)+int(y<0 || y>=cells.y)+int(z<0 || z>=cells.z)>1)
        continue;
      const Int3 c{x,y,z};
      const double h=.5*equation_state.enthalpy.trial.unchecked(c,0)+
                     .5*equation_state.enthalpy.accepted.unchecked(c,0);
      if(!std::isfinite(h))return {StatusCode::numerical_failure,17865};
      cn.mid_h.unchecked(c,0)=h;
      if(x>=-1 && x<=cells.x && y>=-1 && y<=cells.y && z>=-1 && z<=cells.z) {
        const double T=.5*equation_state.temperature.trial.unchecked(c,0)+
                       .5*equation_state.temperature.accepted.unchecked(c,0);
        if(!std::isfinite(T))return {StatusCode::numerical_failure,17865};
        cn.mid_T.unchecked(c,0)=T;
      }
    }
  context.enthalpy_midpoint = &cn.midpoint;
  return {};
}

ConstFieldView ProductDriver::Impl::Trial::thermal_h(CnSweep& cn) {
  return product.midpoint_enthalpy
            ? cn.midpoint.enthalpy : as_const(trial_enthalpy);
}

ConstFieldView ProductDriver::Impl::Trial::thermal_T(CnSweep& cn) {
  return product.midpoint_enthalpy
            ? cn.midpoint.temperature : as_const(trial_temperature);
}

Status ProductDriver::Impl::Trial::assemble_wall_heat(
    CnSweep& cn, Span<const PrimitiveHistory> species) {
  auto& heat=*product.solid_heat;
  const auto status=heat.evaluate(product.transport,thermal_T(cn),species);
  if (!status) return status;
  material.solid_heat=&heat;
  heat.assemble(pressure_energy_r_e,pressure_energy_e_h,as_const(heat_capacity),
                product.midpoint_enthalpy ? .5 : 1.);
  return {};
}

Status ProductDriver::Impl::Trial::prepare_mixture_faces(CnSweep& cn, ConstFaceFluxView flux) {
  if(dual_esf) {
    const auto prepared=esf_energy_ledger.correction_mixture(
        product.equations.kernels(),product.boundary,accepted_flux,flux,
        cn.mixture_workspace,++cn.mixture_iteration,cn.mixture_faces);
    return product.reductions.consensus(prepared);
  }
  for (std::size_t s=0; s<run.species_trial.size(); ++s)
    cn.mixture_species[s]=as_const(run.species_trial[s]);
  // The inactive PISO cell workspace stores a formation-reference-free
  // thermal coordinate. Face slabs suffice for the Cartesian stencil.
  Status prepared_faces;
  if (!run.species_trial.empty()) {
    auto& composition=cn.mixture_composition;
    for (int z=-2; z<cells.z+2 && prepared_faces; ++z)
      for (int y=-2; y<cells.y+2 && prepared_faces; ++y)
        for (int x=-2; x<cells.x+2 && prepared_faces; ++x) {
          if (int(x<0 || x>=cells.x)+int(y<0 || y>=cells.y)+
              int(z<0 || z>=cells.z)>1) continue;
          const Int3 c{x,y,z};
          for (std::size_t i=0; i<run.species_trial.size(); ++i)
            composition[i]=run.species_trial[i].unchecked(c,0);
          const bool reflected=(x<0 && cn.mixture_reflected_faces[0]) ||
              (x>=cells.x && cn.mixture_reflected_faces[1]) ||
              (y<0 && cn.mixture_reflected_faces[2]) ||
              (y>=cells.y && cn.mixture_reflected_faces[3]) ||
              (z<0 && cn.mixture_reflected_faces[4]) ||
              (z>=cells.z && cn.mixture_reflected_faces[5]);
          // Physical material uses the cached T form to retain accuracy
          // across formation-reference shifts. Reflected boundary h/Y
          // stencils use the affine coordinate and preserve their trace.
          prepared_faces=reflected
              ? product.thermodynamics.transport_enthalpy_coordinate_from_h(
                  trial_enthalpy.unchecked(c,0),
                  {composition.data(),run.species_trial.size()},
                  pressure_energy_candidate_enthalpy.unchecked(c,0))
              : product.thermodynamics.transport_enthalpy_coordinate(
                  trial_temperature.unchecked(c,0),
                  {composition.data(),run.species_trial.size()},
                  pressure_energy_candidate_enthalpy.unchecked(c,0));
        }
  }
  auto mixture_diffusivity=as_const(enthalpy_diffusivity);
  FieldView minimum_diffusivity;
  if (prepared_faces && !run.species_trial.empty() && !product.gas_diffusion) {
    prepared_faces=runtime_write_view(product.fields.scalar_diffusivity,
        minimum_diffusivity);
    if (prepared_faces) prepared_faces=detail::prepare_mixture_diffusivity(
        product.equations.species(),as_const(enthalpy_diffusivity),
        as_const(molecular_viscosity),as_const(effective_viscosity),minimum_diffusivity);
    mixture_diffusivity=as_const(minimum_diffusivity);
  }
  // All mean scalars are implicit here. Like the random-field path,
  // retain the zero-gradient VLS constraint: an absent species still
  // couples to neighbouring rows and must not permit a central negative
  // off-diagonal or switch the shared bulk transport between sweeps.
  if (prepared_faces) prepared_faces=prepare_cartesian_mixture_transport(
      product.equations.kernels(),
      {cn.mixture_species.data(),cn.mixture_species.size()},
      run.species_trial.empty() ? as_const(trial_enthalpy) :
          as_const(pressure_energy_candidate_enthalpy),
      mixture_diffusivity,flux,
      cn.mixture_workspace,++cn.mixture_iteration,cn.mixture_faces,
      product.ibm_equations ? &*product.ibm_equations : nullptr,
      MixtureFlatStencilPolicy::upwind_constraint, bool(product.gas_diffusion));
  return product.reductions.consensus(prepared_faces);
}

double ProductDriver::Impl::Trial::predictor_tolerance(CnSweep& cn) {
  return product.development_mask & kPdfProjection
      ? std::min(cn.cold_energy_tolerance, cn.energy_balance_limit)
      : cn.cold_energy_tolerance;
}

double ProductDriver::Impl::Trial::energy_audit_target(CnSweep& cn) {
  // Retain useful oversolving for partition agreement, while allowing
  // an actual global-balance recheck at FP64-scale local residuals.
  // The configured equation tolerance remains the upper bound.
  return std::min(cn.cold_energy_audit_tolerance,std::max(cn.cold_energy_tolerance,
      std::numeric_limits<double>::epsilon()));
}

Status ProductDriver::Impl::Trial::refresh_scalar_thermodynamics(CnSweep& cn, bool pressure_trial) {
  const double refresh_begin = cn.report_ph ? MPI_Wtime() : 0.;
    // Refresh the density-authoritative EOS for the coupled h/Y
    // guess before assembling the conservative energy equation.
    for (int z = 0; z < cells.z && status; ++z)
      for (int y = 0; y < cells.y && status; ++y)
        for (int x = 0; x < cells.x; ++x) {
          Int3 c{x, y, z};
          if (product.topology &&
              !product.topology->is_fluid_global(
                  {x + product.patch.begin.x, y + product.patch.begin.y,
                   z + product.patch.begin.z}))
            continue;
          for (std::size_t isp = 0; isp < run.species_trial.size(); ++isp)
            run.species_values[isp] = run.species_trial[isp].unchecked(c, 0);
          CoupledThermoState therm;
          double absolute_pressure{};
          status = evaluate_selected_density(c,
              trial_density.unchecked(c, 0),
              trial_enthalpy.unchecked(c, 0),
              {run.species_values.data(), run.species_values.size()},
              {trial_velocity.unchecked(c, 0),
               trial_velocity.unchecked(c, 1),
               trial_velocity.unchecked(c, 2)},
              absolute_pressure, therm,
              trial_temperature.unchecked(c, 0), pressure_trial);
          if (!status)
            break;
          // Keep an EOS-compatible pressure only while resolving a
          // full energy request. Ordinary h/Y guesses refresh pressure
          // directly so roundoff retention adds no thermodynamic lag.
          if (cn.conservative_energy_requested && !fixed_eos)
            absolute_pressure=detail::cold_density_pressure_candidate(
              trial_density.unchecked(c,0),therm.pressure.drho_dp_hY,
              attempt_pressure_reference+trial_pressure.unchecked(c,0),absolute_pressure);
          if(fixed_eos) trial_density.unchecked(c,0)=therm.pressure.rho;
          else trial_pressure.unchecked(c, 0) =
              absolute_pressure - attempt_pressure_reference;
          trial_temperature.unchecked(c, 0) = therm.temperature;
          heat_capacity.unchecked(c, 0) = therm.cp;
          compressibility.unchecked(c, 0) = therm.pressure.drho_dp_hY;
          enthalpy_compressibility.unchecked(c, 0) = therm.pressure.drho_dh_pY;
          enthalpy_diffusivity.unchecked(c, 0) =
              conductivity.unchecked(c, 0) / therm.cp;
        }
    if (cn.report_ph) cn.before_h += MPI_Wtime() - refresh_begin;
    status = product.reductions.consensus(status);
    if (!status)
      return status;
    status = refresh_coupled_state(
        kCoupledStateC1Stage,
        BoundaryThermophysicalGhostPhase::corrector_one, status);
    if (!status)
      return status;
  return {};
}

}  // namespace hundun
