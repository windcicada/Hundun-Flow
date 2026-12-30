// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow_trial_detail.hpp"
#include "pdf_trace_detail.hpp"
#include "flow_mixture_step_detail.hpp"
#include "flow_statistical_detail.hpp"

namespace hundun {

using plan_detail::boundary_first_ghost_cell;
using plan_detail::kLocalFlux;
using plan_detail::kPdfDonor;
using plan_detail::kPdfMatch;
using plan_detail::kPdfProjection;
using plan_detail::kProductCollective;
using plan_detail::make_pressure_face_views;
using plan_detail::resolve_static_boundary_values;

Status ProductDriver::Impl::Trial::solve_esf_transport() {
  const auto& fields=product.fields;
  const auto mapping=product.reaction.species_indices();
  const std::size_t ns=mapping.size,nf=fields.esf_fields.size();
  const auto accepted_fields=product.spray.enabled() ? post_esf_read.data() : esf_accepted.data();
  const auto mean_species=product.spray.enabled() ? post_species_read.data() : run.species_accepted.data();
  const auto mean_h=product.spray.enabled() ? as_const(post_h) : enthalpy_history.accepted;
  auto density=product.spray.enabled() ? as_const(post_rho) : rho_history.accepted;
  density.field=fields.rho;
  const auto cache=product.spray.enabled() ? as_const(post_cache) : esf_transport;
  auto gamma=cache;gamma.components=1;
  const auto alias=[](FieldView view,std::size_t c,FieldId semantic) {
    view.base+=c*view.component_stride;view.components=1;view.field=semantic;return view;
  };
  const auto read_alias=[](ConstFieldView view,std::size_t c,FieldId semantic) {
    view.base+=c*view.component_stride;view.components=1;view.field=semantic;return view;
  };
  FieldView mean,old,iterate,diagonal,rhs,residual,variation,linear_rhs,increment,backup;
  auto s=runtime_write_view(fields.esf_mean,mean);
  auto* const cached_diffusion=product.esf.diffusion_cache();
  if(s && cached_diffusion) {
    // One frozen material per attempt. Rebuild all state-dependent
    // mixture terms and the immersed and physical boundary data below.
    s=cached_diffusion->prepare(product.equations.kernels(),gamma);
    if(s)gamma=cached_diffusion->material();
  }
  if(s && dual_esf)s=esf_energy_ledger.initialize(cells,nf,step.generation,product.equations.enthalpy());
  if(s && dual_esf && product.esf.common_transport())
    s=esf_composition_ledger.initialize(product.reaction.gas_identity(),mapping,
        product.reaction.dependent_index(),nf,step.generation,step.dt,product.spray.enabled());
  if(s && esf_composition_ledger.active()) {
    // Keep the actual starting tuples. The FP64 mean material cache adds
    // a rounding step that is absent from field transport/source ledgers.
    const auto active=product.ibm_equations?product.ibm_equations->cell_activity():Span<const std::uint8_t>{};
    s=port_rates.start(product.patch_inlets,product.boundary,cells,active,product.gas_phase(),nf,true);
    esf_ledger_initial_density=density;
    for(std::size_t f=0;f<nf;++f)esf_ledger_initial_fields[f]=accepted_fields[f];
  }
  if(s)s=runtime_write_view(fields.esf_old,old);
  if(s)s=runtime_write_view(fields.esf_iter,iterate);
  if(s)s=runtime_write_view(fields.pressure_energy_e_h,diagonal);
  if(s)s=runtime_write_view(fields.pressure_energy_continuity_residual,rhs);
  if(s)s=runtime_write_view(fields.pressure_energy_energy_residual,residual);
  if(s)s=runtime_write_view(fields.pressure_energy_candidate_pressure_correction,variation);
  if(s)s=runtime_write_view(fields.pressure_rhs,linear_rhs);
  if(s)s=runtime_write_view(fields.pressure_correction,increment);
  if(s)s=runtime_write_view(fields.pressure_energy_candidate_enthalpy,backup);
  FaceFieldView ax,ay,az;
  if(s)s=make_pressure_face_views(product.energy_assembly_face_storage,cells,ax,ay,az);
  s=product.reductions.consensus(s);if(!s)return s;
  const EquationSystemView equation{diagonal,rhs,residual,ax,ay,az};
  const detail::ScalarCorrectionStorage storage{equation,variation,linear_rhs,increment,backup};
  auto& workspace=product.transport_krylov_workspace;
  const double pdf_solve_begin=MPI_Wtime();
  unsigned pdf_calls=0,pdf_iterations=0,pdf_caps=0;
  unsigned long long pdf_face_reuses{},pdf_interior_reuses{};
  // Index storage is shared with other equations. Its validity ends with
  // this PDF transport call, even if a DILU factor survives the step.
  detail::ColdStencilRuns pdf_stencil;
  detail::ScalarWork pdf_work;
  double pdf_maximum=0.;
  auto& pc=product.esf.transport_preconditioner();
  auto& rows=product.esf.transport_rows();
  const auto active=product.ibm_equations ? product.ibm_equations->cell_activity() : Span<const std::uint8_t>{};
  const auto fluid=[&](std::size_t i){return active.size==0 || active.data[i]!=0;};
  if(esf_composition_ledger.active()) {
    const auto flow_sum=detail::CompositionBalanceLedger::flux_sum(product.equations.kernels(),accepted_flux,active);
    esf_composition_ledger.add_total(detail::CompositionBalanceLedger::transport,flow_sum);
    esf_composition_ledger.add_total(detail::CompositionBalanceLedger::advective,flow_sum);
  }
  zero_field(old);zero_field(mean);zero_field(iterate);
  for(int z=-old.ghosts.z;z<cells.z+old.ghosts.z;++z)
    for(int y=-old.ghosts.y;y<cells.y+old.ghosts.y;++y)
      for(int x=-old.ghosts.x;x<cells.x+old.ghosts.x;++x) {
        if(int(x<0||x>=cells.x)+int(y<0||y>=cells.y)+int(z<0||z>=cells.z)>1)continue;
        const Int3 cell{x,y,z};double sum=0;
        for(std::size_t a=0;a<ns;++a) {
          const double q=mean_species[a].unchecked(cell,0);
          old.unchecked(cell,mapping.data[a])=q;sum+=q;
        }
        old.unchecked(cell,product.reaction.dependent_index())=1-sum;
        old.unchecked(cell,ns+1)=mean_h.unchecked(cell,0);
      }
  const auto copy_tuple=[&](ConstFieldView input,FieldView output) {
    for(int z=-output.ghosts.z;z<cells.z+output.ghosts.z;++z)
      for(int y=-output.ghosts.y;y<cells.y+output.ghosts.y;++y)
        for(int x=-output.ghosts.x;x<cells.x+output.ghosts.x;++x)
          if(int(x<0||x>=cells.x)+int(y<0||y>=cells.y)+int(z<0||z>=cells.z)<=1)
            for(std::size_t c=0;c<ns+2;++c)output.unchecked({x,y,z},c)=input.unchecked({x,y,z},c);
  };
  std::size_t closing_field{};
  unsigned closing_sweep{};
  const auto close_composition=[&](FieldView frame) {
    std::size_t i{};
    for(int z=0;z<cells.z;++z)for(int y=0;y<cells.y;++y)for(int x=0;x<cells.x;++x,++i) {
      const Int3 cell{x,y,z};
      if (!fluid(i)) continue;
      std::array<double, UINT8_MAX> tuple{};
      for (std::size_t c=0;c<ns+1;++c) tuple[c]=frame.unchecked(cell,c);
      if(!strict_esf) {
      // checkmass: clip independent transported coordinates, then close N2.
      long double independent_sum=0.;
      for(std::size_t c=0;c<ns+1;++c)if(c!=product.reaction.dependent_index()) {
        if(!std::isfinite(tuple[c]))return Status{StatusCode::numerical_failure,10230};
        tuple[c]=std::max(0.,tuple[c]);independent_sum+=tuple[c];
      }
      tuple[product.reaction.dependent_index()]=static_cast<double>(1.-independent_sum);
      }
      if (!detail::close_statistical_composition({tuple.data(),ns+1},
                                                product.reaction.dependent_index())) {
        int rank{};MPI_Comm_rank(run.communicator,&rank);
        std::fprintf(stderr,"esf_composition_failure rank=%d field=%zu sweep=%u cell=%d,%d,%d dt=%.17g fractions=",
            rank,closing_field,closing_sweep,x+product.patch.begin.x,
            y+product.patch.begin.y,z+product.patch.begin.z,step.dt);
        for(std::size_t c=0;c<ns+1;++c)std::fprintf(stderr,"%s%.17g",c ? "," : "",frame.unchecked(cell,c));
        std::fputc('\n',stderr);
        return Status{StatusCode::numerical_failure,10230};
      }
      for (std::size_t c=0;c<ns+1;++c) frame.unchecked(cell,c)=tuple[c];
    }
    return Status{};
  };
  bool physical=false;for(const auto& b:product.boundary_specs)physical|=b.flow_kind!=BoundaryKind::periodic;
  std::array<FieldView,UINT8_MAX> boundary_aliases{};
  std::array<ConstFieldView,UINT8_MAX> query_species{},query_passives{};
  const auto boundary_aliases_for=[&](FieldView frame) {
    for(const auto& binding:fields.scalar_bindings) {
      if(binding.role==TransportedScalarRole::species)
        boundary_aliases[binding.catalog_slot]=alias(frame,mapping.data[binding.role_index],binding.field);
      else if(product.spray.enabled())
        boundary_aliases[binding.catalog_slot]=post_passives[binding.role_index];
      else {
        const auto bound=product.layers.view(StateRole::accepted_n,binding.field,boundary_aliases[binding.catalog_slot]);
        if(!bound)return bound;
      }
    }
    return Status{};
  };
  const auto exchange_frame=[&](FieldView frame,Status prerequisite=Status{}) {
    frame.field=fields.esf_mean;HaloTicket ticket;
    auto exchanged=product.esf_transport_halo.begin(178,{&frame,1},prerequisite,ticket);
    if(exchanged)exchanged=product.esf_transport_halo.finish(ticket,{&frame,1});
    return exchanged;
  };
  const auto close_frame=[&](FieldView frame) {
    auto closed=close_composition(frame);
    if(closed)closed=boundary_aliases_for(frame);
    closed=product.reductions.consensus(closed);if(!closed)return closed;
    auto h=alias(frame,ns+1,fields.enthalpy);
    if(physical) {
      std::size_t np=0;
      for(std::size_t a=0;a<ns;++a)query_species[a]=as_const(alias(frame,mapping.data[a],fields.species_conserved[a]));
      for(const auto& binding:fields.scalar_bindings)
        if(binding.role==TransportedScalarRole::passive_scalar)
          query_passives[np++]=as_const(boundary_aliases[binding.catalog_slot]);
      closed=resolve_static_boundary_values(run.communicator,product.boundary,product.boundary_specs,
          product.patch_inlets,product.geometry,product.patch,product.thermodynamics,run.pressure_reference,
          density,velocity_history.accepted,as_const(h),{query_species.data(),ns},{query_passives.data(),np},
          {run.species_values.data(),run.species_values.size()},run.boundary_scalars,run.boundary_vectors,run.boundary_normal_gradients,false);
      if(closed)closed=apply_boundary_ghosts(BoundaryStage::scalar,product.boundary,
          {boundary_aliases.data(),fields.scalars.size()},boundary_values);
      if(closed)closed=apply_boundary_ghosts(BoundaryStage::enthalpy,product.boundary,{&h,1},boundary_values);
      if (closed) {
        const auto spans=product.boundary.spans();
        for(std::size_t b=0;b<spans.size;++b) {
          const auto& span=spans.data[b];
          if(span.stage!=BoundaryStage::enthalpy)continue;
          const unsigned face=static_cast<unsigned>(span.face);
          for(unsigned o=0;o<span.tangent_outer_count;++o)
            for(unsigned i=0;i<span.tangent_inner_count;++i)
              for(unsigned layer=0;layer<span.ghost_layers;++layer) {
                auto c=boundary_first_ghost_cell(span.face,cells,i,o);
                (face<2 ? c.x : face<4 ? c.y : c.z)+=(face%2 ? 1 : -1)*int(layer);
                long double sum=0;
                for(std::size_t a=0;a<ns;++a)sum+=frame.unchecked(c,mapping.data[a]);
                frame.unchecked(c,product.reaction.dependent_index())=static_cast<double>(1-sum);
              }
        }
      }
    }
    return exchange_frame(frame,closed);
  };
  // Same-field bound retries only. Never carry a guess into another
  // realization or step. The modified operator still drives the initial
  // and final true residuals, with the original absolute tolerances.
  const auto retry_mask=kPdfMatch|kPdfDonor|kPdfProjection|kLocalFlux;
  const bool reuse_retry=strict_esf && product.esf.common_transport() &&
      (product.development_mask & retry_mask)==retry_mask;
  std::vector<double> retry_values;
  detail::RetryPatch retry_patch;
  unsigned patch_calls{},patch_zeros{};
  unsigned retry_faces{},retry_guesses{},retry_iterations{},retry_exact{};
  if(reuse_retry) {
    const auto slots=2*(ns+1);
    if(rows.size()>retry_values.max_size()/slots)s={StatusCode::allocation_failure,10232};
    else try {
      retry_values.resize(slots*rows.size());
      retry_patch.allocate(cells,rows.size());
    }
    catch(const std::bad_alloc&) {s={StatusCode::allocation_failure,10232};}
    s=product.reductions.consensus(s);if(!s)return s;
  }
  copy_tuple(as_const(old),mean);
  for(std::size_t field=product.esf.deterministic() ? 1 : 0;field<=nf;++field) {
    closing_field=field;closing_sweep=0;
    // One workspace pair per component. The mean and stochastic source
    // remain fixed across bound retries of this realization only.
    std::array<bool,UINT8_MAX> source_ready{};
    std::array<std::array<bool,UINT8_MAX>,2> retry_ready{};
    MixtureTransportFaces mixture;
    bool first_faces_valid=false,patch_active=false;
    std::fill(retry_patch.previous.begin(),retry_patch.previous.end(),0);
    auto current=field==0 ? mean : iterate;
    const auto accepted=field==0 ? as_const(old) : accepted_fields[field-1];
    std::array<double,UINT8_MAX> local_scale{},reference_scale{};
    for(int z=0;z<cells.z;++z)for(int y=0;y<cells.y;++y)for(int x=0;x<cells.x;++x) {
      const Int3 cell{x,y,z};
      for(std::size_t c=0;c<=ns;++c) {
        const auto component=c==ns ? ns+1 : mapping.data[c];
        local_scale[c]=std::max(local_scale[c],std::abs(density.unchecked(cell,0)*accepted.unchecked(cell,component)));
      }
    }
    s=product.reductions.checked_max({local_scale.data(),ns+1},{reference_scale.data(),ns+1});
    if(!s)return s;
    const double reference_time=product.cold_stopping ? product.cold_stopping->reference_time : step.dt;
    for(std::size_t c=0;c<=ns;++c)reference_scale[c]=std::max(1e-15,reference_scale[c])/reference_time;
    const bool donor_only=(product.development_mask & kPdfDonor)!=0;
    product.esf.reset_transport_bounds();
    for(unsigned bound_round=0;;++bound_round) {
      if(bound_round==32)return Status{StatusCode::rejected_step,10233};
      bool repeat_transport=false;
      if(field) {
        s=runtime_write_view(fields.esf_iter,current);
        s=product.reductions.consensus(s);if(!s)return s;
        copy_tuple(accepted,current);
      }
      if(!field)copy_tuple(accepted,current);
      s=close_frame(current);if(!s)return s;
      for(unsigned sweep=0;sweep<2;++sweep) {
        closing_sweep=sweep+1;
        EquationAssemblyContext context;
        context.dt=step.dt;context.bdf={1/step.dt,-1/step.dt,0,1};context.time=step.generation;
        context.geometry=product.geometry.topology_revision();context.boundary=product.boundary.revision();
        context.thermo=product.thermodynamics.fingerprint();context.transport=product.transport.fingerprint();
        context.contribution_stage=detail::ProductEsf::transport_source_stage;
        context.scope=EquationAssemblyScope::final_conservative;context.mass_flux=accepted_flux;
        context.face_flux=accepted_flux.revision;context.face_flux_authority=accepted_flux.certificate.authority();
        context.face_flux_storage=accepted_flux.certificate.storage();
        context.face_flux_revision_domain=accepted_flux.certificate.revision_domain();
        context.immersed_interface=product.ibm_equations ? &*product.ibm_equations : nullptr;
        if(product.esf.common_transport()) {
          for(std::size_t a=0;a<ns;++a)query_species[a]=as_const(alias(current,mapping.data[a],fields.species_conserved[a]));
          const auto h=as_const(alias(current,ns+1,fields.enthalpy));
          if(first_faces_valid && sweep==0) {
            s=product.esf.extend_mixture_bounds(product.equations.kernels(),h,gamma,accepted_flux,mixture);
            ++retry_faces;
          } else {
            s=product.esf.prepare_mixture_faces(product.equations.kernels(),product.thermodynamics,
                {query_species.data(),ns},h,gamma,accepted_flux,
                step.generation,mixture,(product.development_mask & kPdfMatch) != 0,donor_only);
          }
          // Sweep two replaces the common workspace with a new linearization.
          first_faces_valid=reuse_retry && sweep==0;
          context.mixture_transport=&mixture;
        }
        s=product.reductions.consensus(s);if(!s)return s;
        detail::StatisticalFaceBasis face_basis;
        if(reuse_retry) face_basis.bind_fixed_rows(rows.data(),equation.diagonal.base,linear_rhs);
        context.statistical_face_basis=product.esf.common_transport() ? &face_basis : nullptr;
        context.scalar_diffusion_faces=cached_diffusion;
        for(std::size_t c=0;c<=ns;++c) {
          const bool heat=c==ns;
          if(heat) {
            if(strict_esf && product.esf.common_transport()) {
              auto mask=product.esf.transport_bound_view(as_const(variation));
              mask.field=fields.krylov_vectors;
              double local_bad[3]{};std::size_t flat{};
              std::array<double,UINT8_MAX> invalid_species{};
              for(int z=0;z<cells.z;++z)for(int y=0;y<cells.y;++y)for(int x=0;x<cells.x;++x,++flat) {
                if(!fluid(flat))continue;
                const Int3 cell{x,y,z};std::array<double,UINT8_MAX> tuple{};
                for(std::size_t a=0;a<=ns;++a)tuple[a]=current.unchecked(cell,a);
                if(!detail::close_statistical_composition({tuple.data(),ns+1},product.reaction.dependent_index())) {
                  for(std::size_t a=0;a<=ns;++a)
                    if(!std::isfinite(tuple[a]))s={StatusCode::numerical_failure,10230};
                  if(reuse_retry) {
                    long double sum{};
                    for(std::size_t a=0;a<ns;++a) {
                      const auto q=tuple[mapping.data[a]];
                      if(q<0 || q>1)invalid_species[a]=1;
                      sum+=q;
                    }
                    if(sum>1)invalid_species[ns]=1;
                  }
                  ++local_bad[0];
                  if(mask.unchecked(cell,0)==0)++local_bad[1];
                  auto& mark=mask.unchecked(cell,0);
                  const double next=detail::advance_transport_bound(mark,donor_only);
                  if(mark==1 && next==2)++local_bad[2];
                  mark=next;
                }
              }
              double global_bad[3]{};
              const std::size_t counts=donor_only ? 3 : 2;
              s=product.reductions.checked_sum({local_bad,counts},{global_bad,counts},s);if(!s)return s;
              if(global_bad[0]>0) {
                // The candidate and every equation source retain the same
                // accepted history. Exchange only a decision mask; both MPI
                // owners subsequently raise the same shared face coefficient.
                // Continue only when at least one face mask can advance.
                if(global_bad[1]==0 && global_bad[2]==0)
                  return Status{StatusCode::rejected_step,10233};
                // An inadmissible trace species can pass the linear residual
                // test without moving. Restart that component from zero on
                // every rank. Excess independent sum couples all species.
                if(reuse_retry) {
                  std::array<double,UINT8_MAX> rejected{};
                  s=product.reductions.checked_max({invalid_species.data(),ns+1},{rejected.data(),ns+1});
                  if(!s)return s;
                  for(std::size_t a=0;a<ns;++a)
                    if(rejected[a] || rejected[ns])
                      retry_ready[sweep][a]=false;
                }
                // Halo revision zero is reserved; equal hash inputs can
                // produce it on the first accepted-state generation.
                mask.revision=std::max<std::uint64_t>(1,
                    detail::product_mix(step.generation,1+field*64+bound_round));
                HaloTicket mask_ticket;
                s=product.krylov_halo.begin(140,{&mask,1},mask_ticket);
                if(s)s=product.krylov_halo.finish(mask_ticket,{&mask,1});
                if(!s)return s;
                if(reuse_retry) {
                  // One radius-four diamond contains 129 rows. Limit
                  // the eight local passes to at most one grid of work.
                  const auto n=product.geometry.global_cells();
                  patch_active=global_bad[0]*129.*8.<=double(n.x)*n.y*n.z;
                  retry_patch.track(as_const(mask),cells,patch_active);
                }
                product.esf.activate_transport_bounds();
                int rank{};MPI_Comm_rank(run.communicator,&rank);
                if(rank==0)std::fprintf(stdout,"esf_transport_bound field=%zu round=%u sweep=%u cells=%.0f added=%.0f step_committed=0\n",
                    field,bound_round+1,sweep+1,global_bad[0],global_bad[1]);
                if(rank==0 && donor_only)
                  std::fprintf(stdout,"esf_transport_escalation field=%zu round=%u sweep=%u promoted=%.0f\n",
                      field,bound_round+1,sweep+1,global_bad[2]);
                repeat_transport=true;break;
              }
            }
            s=close_frame(current);if(!s)return s;
          }
          const FieldId quantity=heat ? fields.enthalpy : fields.species_conserved[c];
          const std::size_t component=heat ? ns+1 : mapping.data[c];
          auto q=alias(current,component,quantity);
          std::array<PrimitiveHistory,UINT8_MAX> histories{};
          std::array<ConstFieldView,UINT8_MAX> diffusivities{};
          for(std::size_t a=0;a<ns;++a) {
            const auto old_q=read_alias(accepted,mapping.data[a],fields.species_conserved[a]);
            histories[a]={as_const(alias(current,mapping.data[a],fields.species_conserved[a])),old_q,old_q};
            diffusivities[a]=gamma;
          }
          const auto old_h=read_alias(accepted,ns+1,fields.enthalpy);
          EquationStateView state; state.fixed_thermodynamic_pressure=product.thermodynamics.fixed_pressure_pa();state.density={density,density,density};
          state.velocity={velocity_history.accepted,velocity_history.accepted,velocity_history.accepted};
          state.independent_species={histories.data(),ns};state.enthalpy={as_const(alias(current,ns+1,fields.enthalpy)),old_h,old_h};
          auto& scalar=heat ? state.enthalpy : histories[c];
          EquationMaterialView material;material.scalar_mass_diffusivity={diffusivities.data(),ns};material.enthalpy_diffusivity=gamma;
          FieldView source,sink;
          s=runtime_write_view(fields.esf_transport_sources[c],source);
          if(s)s=runtime_write_view(fields.esf_transport_sinks[c],sink);
          std::size_t i{};
          if(s && field && !source_ready[c])product.esf.record_mixing_batch();
          if(s && !source_ready[c])for(int z=0;z<cells.z;++z)for(int y=0;y<cells.y;++y)for(int x=0;x<cells.x;++x,++i) {
            const Int3 cell{x,y,z};esf::detail::IemSource mixing;
            if(field && fluid(i) && product.esf.mixing_source(i,component,
                detail::cell_volume(product.equations.kernels(),cell),cache.unchecked(cell,2),
                cache.unchecked(cell,3),mean.unchecked(cell,component),mixing)
                    !=portable::Status::success) {s={StatusCode::numerical_failure,10232};break;}
            source.unchecked(cell,0)=mixing.explicit_source_density+
                (field && fluid(i) ? product.esf.fixed_noise_source(i,field-1,component) : 0.)+
                (heat && fluid(i) ? product.esf.pressure_source(i) : 0.);
            sink.unchecked(cell,0)=mixing.implicit_sink_density;
          }
          source_ready[c]=cached_diffusion!=nullptr;
          s=product.reductions.consensus(s);if(!s)return s;
          EquationContributionView contribution;
          contribution.explicit_source_density=as_const(source);
          contribution.implicit_sink_density=as_const(sink);contribution.has_implicit_sink=true;
          contribution.conserved_quantity=quantity;
          contribution.units.si_exponents=heat ? std::array<std::int8_t,7>{1,-1,-3,0,0,0,0}
                                               : std::array<std::int8_t,7>{1,-3,-1,0,0,0,0};
          contribution.stage=detail::ProductEsf::transport_source_stage;
          contribution.explicit_source_field=source.field;contribution.implicit_sink_field=sink.field;
          contribution.capability=ContributionCapability::reacting;
          contribution.source_identity=product.reaction.fingerprint();
          const auto assemble=[&](EquationAssemblyCertificate& certificate) {
            return heat ? detail::StatisticalEnthalpy::assemble(product.equations.enthalpy(),state,
                gamma,{&contribution,1},context,equation,certificate)
              : detail::StatisticalSpecies::assemble(product.equations.species(),c,state,material,
                {&contribution,1},context,equation,certificate);
          };
          const auto refresh=[&](FieldView& updated) {
            // This sweep uses frozen common face coefficients. Each scalar
            // has its own equation; subsequent components consume their own
            // original ghosts. Publish the whole tuple once at sweep end.
            const auto refreshed=runtime_write_view(current.field,current);
            updated=alias(current,component,quantity);
            return refreshed;
          };
          const LinearIdentity identity{
              detail::product_mix(product.equations.species().fingerprint(),UINT64_C(0x5354494d504c01)+field*(ns+1)+c),
              step.generation,product.geometry.fingerprint(),workspace.fingerprint(),
              detail::product_mix(detail::product_mix(UINT64_C(0x53544154494d5031),step.generation),1+sweep)};
          pc.reset_identity(identity);
          // Outside the dual-state CN schedule no subsequent outer
          // iteration can recover a missed PDF increment. A loose
          // inventory-scaled cutoff here can suppress *all* mixing and
          // wall heat transfer before the chemistry call.
          const bool accurate_transport = strict_esf || !dual_esf || fixed_eos;
          // For deterministic conservative PaSR the second sweep uses
          // a common thermal limiter. An inexact first h solve on a
          // flat temperature stencil can toggle the upwind condition
          // for every species across partitions. Resolve that stencil
          // inside its existing 128-epsilon flatness band.
          const double tolerance = strict_esf && product.esf.deterministic() ? 1e-14 :
              accurate_transport
              ? (dual_esf && !fixed_eos && product.cold_stopping ? 1e-11 : 1e-13)
              : product.esf.deterministic()
                  ? (product.cold_stopping ? (heat ? product.cold_stopping->enthalpy
                                                    : product.cold_stopping->species) : 1e-6)
                  : 1e-4;
          const unsigned maximum_iterations = accurate_transport ? 100 :
              product.esf.deterministic() ? 50 : 10;
          detail::ScalarCorrectionRuntime runtime{rows,pc,product.krylov_halo,workspace,product.reductions,
              identity,{tolerance*reference_scale[c],0.,maximum_iterations,maximum_iterations+1,0,true,true,true},&pdf_work,product.esf.stencil_storage(),product.esf.dyn711()};
          detail::ScalarRowProblem problem{product.equations.kernels(),product.boundary,
              heat ? BoundaryStage::enthalpy : BoundaryStage::scalar,
              heat ? product.schemes.enthalpy() : product.schemes.species(),
              velocity_history.accepted,context,state.density,scalar,q};
          if(reuse_retry) {
            runtime.checked_exchange=true;
            runtime.previous_stencil=&pdf_stencil;
            runtime.coefficients=product.esf.coefficient_storage();
            const auto slot=sweep*(ns+1)+c;
            runtime.retry_increment={retry_values.data()+slot*rows.size(),rows.size()};
            runtime.use_retry_increment=retry_ready[sweep][c];
            if(runtime.use_retry_increment && sweep==0 && patch_active) {
              runtime.patch=&retry_patch;
              runtime.patch_field=fields.krylov_vectors;
            }
          }
          const auto solved=detail::correct_fixed_scalar(problem,storage,runtime,assemble,refresh);
          if(runtime.use_retry_increment) {
            if(runtime.patch) {
              ++patch_calls;
              patch_zeros+=solved.iterations==0;
            }
            ++retry_guesses;
            retry_iterations+=solved.iterations;
            retry_exact+=solved.iterations==0;
          }
          retry_ready[sweep][c]=true;
          ++pdf_calls;pdf_iterations+=solved.iterations;
          detail::PdfTrace::equation(step.accepted_step+1U, pdf_calls, field,
              bound_round+1, sweep+1, component, heat, solved.iterations,
              runtime.use_retry_increment, runtime.patch!=nullptr,
              solved.final_true_residual, reference_scale[c], tolerance*reference_scale[c]);
          pdf_caps+=solved.termination==LinearTermination::maximum_iterations;
          pdf_interior_reuses+=face_basis.reuse_interior(rows.data());
          pdf_maximum=std::max(pdf_maximum,solved.final_true_residual/reference_scale[c]);
          s=solved.status;if(!s)return s;
          if ((product.esf.deterministic() || accurate_transport) &&
              !(solved.final_true_residual <= tolerance * reference_scale[c]))
            return Status{StatusCode::numerical_failure,10232};
        }
        pdf_face_reuses+=face_basis.reuses;
        context.statistical_face_basis=nullptr;
        if(repeat_transport)break;
        s=close_frame(current);if(!s)return s;
        if(dual_esf && field>0 && sweep==1) {
          if(esf_composition_ledger.active()) {
            for(std::size_t c=0;c<ns && s;++c) {
              s=form_cartesian_mixture_transport_flux(product.equations.kernels(),
                  *context.mixture_transport,gamma,accepted_flux,
                  as_const(alias(current,mapping.data[c],fields.species_conserved[c])),{ax,ay,az});
              if(s && product.ibm_equations)
                s=detail::IbmScalarTransport::constrain_flux(*product.ibm_equations,
                    {detail::IbmScalarTransport::Quantity::independent_species,c},accepted_flux,{ax,ay,az});
              if(s) {
                using Ledger=detail::CompositionBalanceLedger;
                port_rates.species(c,{as_const(ax),as_const(ay),as_const(az),accepted_flux.revision});
                long double transport_sum{},advective_sum{},equation_sum{};
                std::size_t i{};
                for(int z=0;z<cells.z && s;++z)for(int y=0;y<cells.y && s;++y)for(int x=0;x<cells.x;++x,++i) {
                  if(!fluid(i))continue;
                  const Int3 cell{x,y,z};
                  const long double q=current.unchecked(cell,mapping.data[c]);
                  const long double old_q=accepted.unchecked(cell,mapping.data[c]);
                  const double volume=detail::cell_volume(product.equations.kernels(),cell);
                  const long double scalar_div=static_cast<long double>(ax.unchecked({x+1,y,z}))-ax.unchecked(cell)+
                      static_cast<long double>(ay.unchecked({x,y+1,z}))-ay.unchecked(cell)+
                      static_cast<long double>(az.unchecked({x,y,z+1}))-az.unchecked(cell);
                  const long double mass_div=static_cast<long double>(accepted_flux.x.unchecked({x+1,y,z}))-accepted_flux.x.unchecked(cell)+
                      static_cast<long double>(accepted_flux.y.unchecked({x,y+1,z}))-accepted_flux.y.unchecked(cell)+
                      static_cast<long double>(accepted_flux.z.unchecked({x,y,z+1}))-accepted_flux.z.unchecked(cell);
                  esf::detail::IemSource mixing;
                  if(product.esf.mixing_source(i,mapping.data[c],volume,
                      cache.unchecked(cell,2),cache.unchecked(cell,3),
                      mean.unchecked(cell,mapping.data[c]),mixing)!=portable::Status::success) {
                    s={StatusCode::numerical_failure,10232};break;
                  }
                  const long double source=mixing.explicit_source_density-mixing.implicit_sink_density*q+
                      product.esf.fixed_noise_source(i,field-1,mapping.data[c]);
                  transport_sum+=scalar_div;advective_sum+=q*mass_div;
                  equation_sum+=volume*(density.unchecked(cell,0)*(q-old_q)/step.dt-source)+scalar_div-q*mass_div;
                }
                esf_composition_ledger.hold_transport(c,transport_sum);
                esf_composition_ledger.add(c,Ledger::advective,advective_sum/nf);
                esf_composition_ledger.add(c,Ledger::transport_residual,equation_sum/nf);
              }
            }
            s=product.reductions.consensus(s);if(!s)return s;
          }
          s=esf_energy_ledger.bind_plan(product.equations.kernels(),
              as_const(alias(current,ns+1,fields.enthalpy)),gamma,accepted_flux,
              context.mixture_transport,product.ibm_equations ? &*product.ibm_equations : nullptr);
          s=product.reductions.consensus(s);if(!s)return s;
        }
      }
      if(repeat_transport)continue;
      break;
    }
    if(field==0) {
      mean=current;
      s=copy_interior(as_const(current),esf_auxiliary);
    }
    else {
      iterate=current;s=copy_interior(as_const(current),esf_trial[field-1]);
      if(s && product.esf.deterministic())s=copy_interior(as_const(current),esf_auxiliary);
    }
    s=product.reductions.consensus(s);if(!s)return s;
  }
  s=detail::report_scalar_work("pdf",pdf_work,run.communicator);
  if(!s)return s;
  double pdf_local[2]{MPI_Wtime()-pdf_solve_begin,pdf_maximum},pdf_global[2]{};
  s=product.reductions.checked_max({pdf_local,2},{pdf_global,2});if(!s)return s;
  int pdf_rank{};MPI_Comm_rank(run.communicator,&pdf_rank);
  if (pdf_rank == 0 && product.esf.deterministic())
    std::fprintf(stdout, "reaction_schedule source=pasr_transport_then_interval fields=1\n");
  if(pdf_rank==0 && reuse_retry)std::fprintf(stdout,
      "esf_retry_work face_extensions=%u guesses=%u iterations=%u zero_iterations=%u patches=%u patch_converged=%u\n",
      retry_faces,retry_guesses,retry_iterations,retry_exact,patch_calls,patch_zeros);
  if(pdf_rank==0)std::fprintf(stdout,
      "transport_basis face_reuses=%llu interior_reuses=%llu scope=rank0_all_sweeps\n",
      pdf_face_reuses,pdf_interior_reuses);
  if(pdf_rank==0)std::fprintf(stdout,"esf_transport_control calls=%u iterations=%u capped=%u maximum_residual=%.17g seconds=%.17g solver=bicgstab_dilu sweeps=2\n",
      pdf_calls,pdf_iterations,pdf_caps,pdf_global[1],pdf_global[0]);
  if(product.summary.coupling==CouplingKind::outer_corrected) {
    // Freeze the realized ensemble transport source before chemistry.
    // Its finite-field noise and IEM terms belong to the mean equation;
    // pressure work remains in the common total-energy operator. Reuse
    // the registered transport buffers after all field solves finish.
    double local_heat[2]{};
    for(std::size_t q=0;q<fields.esf_transport_sources.size() && s;++q) {
      const bool heat=q==ns;
      const auto component=heat ? ns+1 : mapping.data[q];
      FieldView source,sink;
      s=runtime_write_view(fields.esf_transport_sources[q],source);
      if(s)s=runtime_write_view(fields.esf_transport_sinks[q],sink);
      std::size_t i{};
      for(int z=0;z<cells.z && s;++z)for(int y=0;y<cells.y && s;++y)for(int x=0;x<cells.x;++x,++i) {
        const Int3 cell{x,y,z};
        source.unchecked(cell,0)=sink.unchecked(cell,0)=0.;
        if(!fluid(i))continue;
        long double noise{},physical_mean{};
        for(std::size_t f=0;f<nf;++f) {
          noise+=product.esf.fixed_noise_source(i,f,component)/static_cast<long double>(nf);
          physical_mean+=esf_trial[f].unchecked(cell,component)/static_cast<long double>(nf);
        }
        esf::detail::IemSource mixing;
        const auto volume=detail::cell_volume(product.equations.kernels(),cell);
        if(product.esf.mixing_source(i,component,volume,cache.unchecked(cell,2),
            cache.unchecked(cell,3),0.,mixing)!=portable::Status::success) {
          s={StatusCode::numerical_failure,10232};break;
        }
        const long double exchange=mixing.implicit_sink_density*
            (static_cast<long double>(esf_auxiliary.unchecked(cell,component))-physical_mean);
        if(!heat && esf_composition_ledger.active()) {
          esf_composition_ledger.add(q,detail::CompositionBalanceLedger::noise,volume*noise);
          esf_composition_ledger.add(q,detail::CompositionBalanceLedger::mixing,volume*exchange);
        }
        source.unchecked(cell,0)=static_cast<double>(noise+exchange);
        if(!std::isfinite(source.unchecked(cell,0))) {s={StatusCode::numerical_failure,10232};break;}
        if(heat) {local_heat[0]+=volume*static_cast<double>(noise);local_heat[1]+=volume*static_cast<double>(exchange);}
      }
      if(heat && s) {
        // Statistical transport and parcel exchange retain separate
        // source identities and balance terms in the common energy row.
        auto& contribution=enthalpy_sources[statistical_heat_slot];
        contribution={};contribution.conserved_quantity=fields.enthalpy;
        contribution.explicit_source_density=as_const(source);
        contribution.implicit_sink_density=as_const(sink);contribution.has_implicit_sink=true;
        contribution.explicit_source_field=source.field;contribution.implicit_sink_field=sink.field;
        contribution.units.si_exponents={1,-1,-3,0,0,0,0};
        contribution.stage=detail::ProductEsf::transport_source_stage;
        contribution.capability=ContributionCapability::reacting;
        contribution.source_identity=product.reaction.fingerprint();
        enthalpy_contributions={enthalpy_sources.data(),statistical_heat_slot+1};
      }
    }
    s=product.reductions.consensus(s);if(!s)return s;
    double global_heat[2]{};int rank{};
    if(MPI_Allreduce(local_heat,global_heat,2,MPI_DOUBLE,MPI_SUM,run.communicator)!=MPI_SUCCESS)
      return Status{StatusCode::mpi_failure,kProductCollective};
    MPI_Comm_rank(run.communicator,&rank);
    if(rank==0)std::fprintf(stdout,
        "esf_statistical_ledger noise_W=%.17g mixing_W=%.17g total_W=%.17g duration_s=%.17g revision=%llu physical_source=ensemble_transport step_committed=0\n",
        global_heat[0],global_heat[1],global_heat[0]+global_heat[1],step.dt,
        static_cast<unsigned long long>(step.generation));
  }
  if (physical) {
    std::size_t np=0;
    for(const auto& binding:fields.scalar_bindings)
      if(binding.role==TransportedScalarRole::passive_scalar)
        query_passives[np++]=as_const(boundary_aliases[binding.catalog_slot]);
    s=resolve_static_boundary_values(run.communicator,product.boundary,product.boundary_specs,
        product.patch_inlets,product.geometry,product.patch,product.thermodynamics,run.pressure_reference,
        density,velocity_history.accepted,mean_h,{mean_species,ns},{query_passives.data(),np},
        {run.species_values.data(),run.species_values.size()},run.boundary_scalars,run.boundary_vectors,run.boundary_normal_gradients,false);
  }
  return product.reductions.consensus(s);
}

}  // namespace hundun
