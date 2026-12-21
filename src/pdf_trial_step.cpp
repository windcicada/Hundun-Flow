// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow_trial_detail.hpp"
#include "pdf_advance_detail.hpp"

namespace hundun {

using plan_detail::fill_field;
using plan_detail::kIbmPressureCorrectionDonorStage;

void ProductDriver::Impl::Trial::advance_fields() {
  std::array<FieldView, UINT8_MAX> esf_sources{};

  if (status && product.esf.enabled()) {
    FieldView mass;
    status = runtime_write_view(product.fields.coupled_mass_source, mass);
    if (status && !product.spray.enabled()) {
      fill_field(mass, 0.0);
      coupled_mass_source = {as_const(mass), product.reaction.fingerprint(),
                             step.generation};
    }
    for (std::size_t s = 0;
         s < product.fields.reaction_sources.size() && status; ++s)
      status = runtime_write_view(product.fields.reaction_sources[s],
                                  esf_sources[s]);
    const auto prepare_pdf = [&] {
      return product.esf.prepare_transport(
          run.communicator, product.equations.kernels(), product.equations.enthalpy(),
          product.reaction, product.thermodynamics,
          {product.spray.enabled() ? post_esf_read.data() : esf_accepted.data(),
           product.fields.esf_fields.size()},
          {esf_trial.data(), product.fields.esf_fields.size()},
          product.spray.enabled() ? as_const(post_cache) : esf_transport,
          product.spray.enabled() ? as_const(post_rho) : rho_history.accepted,
          pressure_history.accepted,
          {product.spray.enabled() ? post_species_read.data()
                                   : run.species_accepted.data(),
           run.species_accepted.size()},
          product.spray.enabled() ? as_const(post_h)
                                  : enthalpy_history.accepted,
          run.pressure_reference, accepted_flux, run.time.time(), step.dt,
          step.accepted_step, step.generation,
          {esf_sources.data(), product.fields.reaction_sources.size()});
    };
    const auto pressure_work = [&]() -> Status {
      Status result{};
      if(product.ibm_pressure_donors) {
        FieldView accepted_pressure;
        result=product.layers.view(StateRole::accepted_n,product.fields.pressure,accepted_pressure);
        result=product.reductions.consensus(result);
        if(result) {
          accepted_pressure.field=product.fields.pressure_correction;
          result=product.ibm_pressure_donors->exchange(kIbmPressureCorrectionDonorStage,{&accepted_pressure,1});
        }
      }
      result=product.reductions.consensus(result);
      if(result)result=product.esf.prepare_pressure_work(product.equations.kernels(),
          pressure_history,velocity_history.accepted,run.pressure_reference,run.previous_pressure_reference,
          run.time.last_accepted_dt(),fixed_eos);
      return product.reductions.consensus(result);
    };
    const auto capture_mean = [&] {
      return product.esf.capture_auxiliary(
          {esf_trial.data(),product.fields.esf_fields.size()},esf_auxiliary);
    };
    const auto finish_pdf = [&] {
      return product.esf.finish_implicit_transport(
        product.equations.kernels(),product.spray.enabled() ? as_const(post_cache) : esf_transport,
        product.reaction,product.thermodynamics,{esf_trial.data(),product.fields.esf_fields.size()},
        pressure_history.accepted,run.pressure_reference,run.time.time(),step.dt,step.accepted_step,step.generation);
    };
    status = detail::advance_pdf(status, product.esf.implicit_transport(),
        product.reductions, prepare_pdf, pressure_work, [&] { return solve_esf_transport(); },
        finish_pdf, capture_mean);
    if (status)
      status = detail::measure_elapsed(run.physics_nanoseconds[2U], true, [&]() noexcept {
        return product.esf.react(run.communicator,product.reaction, product.thermodynamics,
          {esf_trial.data(), product.fields.esf_fields.size()}, esf_auxiliary,
          product.spray.enabled() ? as_const(post_rho) : rho_history.accepted,
          pressure_history.accepted, run.pressure_reference, run.time.time(), step.dt,
          step.accepted_step, step.generation,
          {esf_sources.data(), product.fields.reaction_sources.size()});
      });
    if(product.esf.dynamic_tcr()) {
      status=product.reductions.consensus(status);
      if(status)status=detail::measure_elapsed(run.physics_nanoseconds[3U], true, [&]() noexcept {
        return product.esf.finish_dynamic(
          {esf_trial.data(),product.fields.esf_fields.size()},as_const(esf_auxiliary),
          product.spray.enabled() ? as_const(post_rho) : rho_history.accepted,step.accepted_step);
      });
    }
    if(status)status=product.reaction.publish_esf_sources(
        {esf_sources.data(),product.fields.reaction_sources.size()});
    if(status && esf_composition_ledger.active()) {
      const auto active=product.ibm_equations ? product.ibm_equations->cell_activity() : Span<const std::uint8_t>{};
      std::size_t i{};
      for(int z=0;z<cells.z;++z)for(int y=0;y<cells.y;++y)for(int x=0;x<cells.x;++x,++i) {
        if(active.size && !active.data[i])continue;
        const Int3 cell{x,y,z};const auto volume=detail::cell_volume(product.equations.kernels(),cell);
        for(std::size_t c=0;c<product.fields.reaction_sources.size();++c)
          esf_composition_ledger.add(c,detail::CompositionBalanceLedger::chemistry,
              static_cast<long double>(volume)*esf_sources[c].unchecked(cell,0));
      }
    }
    if (status)
      for (std::size_t s = 0; s < run.species_rate_history.size(); ++s)
        run.species_rate_history[s].current = as_const(esf_sources[s]);
  }
  if (status && product.spray.enabled() && product.esf.enabled()) {
    for (std::size_t s = 0; s < run.species_rate_history.size(); ++s) {
      for (int z = 0; z < cells.z; ++z)
        for (int y = 0; y < cells.y; ++y)
          for (int x = 0; x < cells.x; ++x) {
            const Int3 cell{x, y, z};
            combined_sources[s].unchecked(cell, 0) =
                spray_sources[s].unchecked(cell, 0) +
                esf_sources[s].unchecked(cell, 0);
          }
      run.species_rate_history[s].current = as_const(combined_sources[s]);
    }
  }
  // Chemistry/transport can fail locally; no rank may enter the parcel
  // history collective while a peer has already left the coupled candidate.
  if (product.spray.enabled())
    status = product.reductions.consensus(status);
  if (status && product.spray.enabled())
    status = product.spray.stage(product.esf.tcr_history.prepared_snapshot());
}

}  // namespace hundun
