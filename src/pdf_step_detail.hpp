// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <cstring>
#include "pdf_mix_registry_detail.hpp"
#include "pdf_schedule_detail.hpp"
#include "chem_source_detail.hpp"
#include "chem_fuel_detail.hpp"
#include "chem_batch_detail.hpp"
#include "pdf_mix_tcr_detail.hpp"
#include "ibm.hpp"
#include "pdf_ensemble_detail.hpp"
#include "spray_exchange_batch_detail.hpp"
#include "bc_heat_detail.hpp"
#include "flow_ibm_scalar_transport_detail.hpp"
#include "flow_cold.hpp"
#include "pdf_flux_detail.hpp"
#include "flow_outer_acceleration.hpp"
#include "discrete_diffusion_faces_detail.hpp"
#include "flow_mass_source_detail.hpp"
#include "flow_mixture_bound_detail.hpp"
#include "data_view_interval_detail.hpp"
#include "thermo_gas_detail.hpp"

#include "pdf_start_detail.hpp"

namespace hundun::detail {
// Persistent fields live in native StateLayers; typed TCR histories are staged
// alongside them.
// the native attempt transaction is the sole acceptance authority.
class ProductEsf {
public:
  // Gamma, turbulent scalar diffusivity, molecular viscosity, eddy viscosity.
  static constexpr std::uint8_t transport_components=4;
  static constexpr StageId transport_source_stage=178U;
  Status configure(const ValidatedModel &model,
                   const ProductReactionSources &gas, MeshPatch patch,
                   Int3 global_cells, std::size_t vapor=SIZE_MAX, bool report=true) {
    deterministic_ = split_pasr(model);
    const bool mean_only=!model.reaction.esf && !deterministic_;
    if (mean_only && model.reaction.fuels.empty()) return {};
    const auto cells = patch.cells;
    begin_ = patch.begin;
    global_cells_ = global_cells;
    for(unsigned face=0;face<6;++face)
      physical_boundary_[face]=model.boundaries[face].flow_kind!=BoundaryKind::periodic;
    spec_ = model.reaction.esf.value_or(EsfSpec{});
    if(deterministic_)spec_.fields=1;
    restart_carrier_=deterministic_ || (model.solver.coupling==CouplingKind::outer_corrected &&
        std::getenv("HF_P1_TEST") && std::getenv("HF_P2_CARRIER"));
    fixed_chemistry_carrier_=!std::getenv("HF_P1_TEST") && model.time.scheme==TimeScheme::cn_be &&
        model.solver.coupling==CouplingKind::outer_corrected;
    chemistry_screen_=!mean_only && !deterministic_ && !model.reaction.unscreened &&
        model.reaction.representation==ReactionSpec::Representation::direct_cantera;
    if (const auto* error=fuels_.bind(model,gas.gas_identity(),vapor,
                                     chemistry_screen_ || dyn711(),dynamic_tcr())) {
      if (report) std::fprintf(stderr,"reaction.fuels: %s\n",error);
      return invalid();
    }
    // Mean equations also publish the accepted chemical fuel balance.
    // They do not allocate stochastic fields or use ESF reaction screening.
    if (mean_only) return {};
    cells_ = cells;
    ns_ = gas.gas_identity().species_names.size();
    gas_fingerprint_=gas.fingerprint();
    native_eos_compatible_=deterministic_ && gas.gas_query() &&
        native_nasa7_compatible(model.thermophysics,gas.gas_identity(),gas.gas_query()->ideal_gas_nasa7());
    stride_ = ns_ + 1;
    count_ = std::size_t(cells.x) * cells.y * cells.z;
    c_z_ = model.reaction.mixing_c_z;
    iem_.reset();
    if (!deterministic_ && spec_.tcr.mode == comb::kIem.control) {
      iem_ = comb::kIem.bind(model.reaction);
      if (!iem_) return invalid();
    }
    sc_t_ = model.reaction.turbulent_schmidt;
    for (const auto &scalar : model.transported_scalars)
      if (scalar.role == TransportedScalarRole::passive_scalar)
        passive_schmidt_.push_back(
            {scalar.molecular_schmidt, scalar.turbulent_schmidt});
    species_scheme_ = model.schemes.species;
    enthalpy_scheme_ = model.schemes.enthalpy;
    common_transport_ = species_scheme_ == ConvectionScheme::tvd2 ||
                        species_scheme_ == ConvectionScheme::limited_central2;
    if (!(deterministic_ ? spec_.fields==1 : esf::valid_field_count(spec_.fields)) || !gas.gas_advance() || !gas.gas_query() || ns_ < 2 || ns_ >= UINT8_MAX ||
        (model.time.scheme != TimeScheme::backward_euler &&
         !(model.time.scheme == TimeScheme::cn_be &&
           (spec_.tcr.mode == TcrMode::off || spec_.tcr.mode == TcrMode::shadow ||
            dynamic_tcr_model(spec_.tcr.model)))) ||
        spec_.tcr.mode == TcrMode::validated ||
        (dyn711() && model.time.scheme!=TimeScheme::cn_be))
      return invalid();
    if (!spec_.initial_species_offsets.empty() &&
        spec_.initial_species_offsets.size() != spec_.fields * (ns_ - 1))
      return invalid();
    for (std::size_t s = 0; s + 1 < ns_; ++s) {
      double sum = 0;
      for (std::size_t f = 0; f < spec_.fields; ++f)
        sum += offset(f, s);
      if (std::abs(sum) > 1e-14)
        return invalid();
    }
    const bool tcr = spec_.tcr.mode != TcrMode::off;
    if (tcr && !dynamic_tcr()) {
      if (spec_.tcr.progress_weights.size() != ns_)
        return invalid();
      for (const auto &name : spec_.tcr.reactants) {
        const auto &names = gas.gas_identity().species_names;
        const auto found = std::find(names.begin(), names.end(), name);
        if (found == names.end())
          return invalid();
        const auto index = std::size_t(found - names.begin());
        if (std::find(reactants_.begin(), reactants_.end(), index) !=
            reactants_.end())
          return invalid();
        reactants_.push_back(index);
      }
    }
    // workspace_ is not constructed yet. Use the same mode check as
    // implicit_transport() when budgeting both optional workspaces.
    const bool implicit = spec_.tcr.mode != TcrMode::experimental || dynamic_tcr();
    const bool outer_statistical = implicit && !deterministic_ &&
        model.solver.coupling == CouplingKind::outer_corrected;
    const bool compact = outer_statistical && std::getenv("HF_P3_LINEAR");
    const bool reuse_diffusion = outer_statistical && common_transport_ &&
        std::getenv("HF_P3_PDF");
    // Only the frozen ideal-gas provider permits reusing a PH inversion at
    // another pressure. Keep native and provider thermal states independent.
    const char* const mode=std::getenv("HF_P5_THERMO");
    if (outer_statistical && gas.gas_query() && mode && mode[0]=='1' && !mode[1]) {
      const auto view=gas.gas_query()->ideal_gas_nasa7();
      thermal_reuse_=view.species && view.species_count==ns_ &&
          view.composition_fingerprint==gas.gas_identity().composition_fingerprint;
      pressure_sample_=thermal_reuse_ && std::getenv("HF_P9_LOCAL");
      native_trial_=pressure_sample_ &&
          native_nasa7_compatible(model.thermophysics,gas.gas_identity(),view);
    }
    // Row structure is rebuilt for each immutable sequential solve.
    const bool indexed=implicit && std::getenv("HF_P4_STENCIL");
    const bool compact_matrix=compact && indexed && std::getenv("HF_P9_LOCAL");
    const bool line_masks=implicit && cells.x<=64 && stride_<=8 &&
        std::getenv("HF_P4_LINES") && std::getenv("HF_P3_REMAP") &&
        std::getenv("HF_P2_COMPONENTS") && std::getenv("HF_P1_SPARSE");
    const std::size_t words=line_masks ? 2*std::size_t(cells.y)*cells.z : 0U;
    const char* stencil_flag=std::getenv("HF_P6_FLUX");
    const bool fixed_rows=line_masks && stencil_flag && stencil_flag[0]=='1' && !stencil_flag[1];
    const bool accelerated=implicit && std::getenv("HF_P8_PROJECTION");
    const std::size_t per_cell =
        (accelerated ? sizeof(OuterAcceleration::History) : 0U) +
        (fixed_rows ? sizeof(FluxStencilRow) : 0U) +
        (thermal_reuse_ ? (spec_.fields+1)*sizeof(ThermalEntry) : 0U) +
        (indexed ? sizeof(std::uint8_t) : 0U) +
        (compact_matrix ? sizeof(ColdStencilCoefficients) : 0U) +
        (compact ? 2*sizeof(ColdPressureDilu::Sweep) : 0) +
        sizeof(double) * (4 * spec_.fields * stride_ + spec_.fields + 5 + (ns_+1) + (deterministic_ ? 1 : 0)) +
        spec_.fields*sizeof(portable::GasSample) +
        (spec_.fields+1)*(sizeof(portable::GasSample)+(ns_+2)*sizeof(double)) +
        (deterministic_ ? (spec_.fields+1)*sizeof(ThermoState) : 0) +
        (implicit ? 2*sizeof(ColdPressureRow)+sizeof(double) : 0) +
        (dyn711() ? 2*(sizeof(tcr::detail::Dyn711RateState)*ns_+40+40*ns_)+
             8*(2*ns_+3)+ns_+2 : dynamic_tcr() ? 32 * (5*ns_+3) + 48 :
         tcr ? 2 * (sizeof(tcr::detail::History) +
                    ProductTcrHistory::record_bytes)
             : 0);

    const std::size_t thermal_count = common_transport_ ?
        std::size_t(cells.x + 4) * (cells.y + 4) * (cells.z + 4) : 0;
    std::size_t face_bytes{};
    if (common_transport_) {
      const auto layout = FaceFluxStorage::workspace_bytes(cells, 1U, face_bytes);
      if (!layout) return layout;
    }
    std::size_t diffusion_bytes{};
    if (reuse_diffusion) {
      diffusion_bytes = face_bytes;
      // ScalarDiffusionFaces owns a one-layer material field and one
      // aligned face workspace. Thermal coordinates have two layers.
      const auto material_count = (std::size_t(cells.x) + 2U) *
          (std::size_t(cells.y) + 2U) * (std::size_t(cells.z) + 2U);
      if (diffusion_bytes > SIZE_MAX - sizeof(ScalarDiffusionFaces) ||
          material_count > (SIZE_MAX - diffusion_bytes - sizeof(ScalarDiffusionFaces)) / sizeof(double))
        return {StatusCode::allocation_failure, 10215};
      diffusion_bytes += sizeof(ScalarDiffusionFaces) + material_count * sizeof(double);
    }
    const auto extra_bytes = words*sizeof(std::uint64_t) + (2*thermal_count +
        2*spec_.fields*stride_ + 6*spec_.fields + 1 + stride_) * sizeof(double) +
        (common_transport_ ? (ns_ - 1) * sizeof(ConstFieldView) : 0) +
        (dyn711() ? ns_*(sizeof(double)+sizeof(std::uint8_t)) : 0);
    const auto maximum_bytes = model.mesh.limits.max_memory_bytes_per_rank;
    if (count_ > SIZE_MAX / per_cell || extra_bytes > maximum_bytes ||
        face_bytes > maximum_bytes - extra_bytes ||
        diffusion_bytes > maximum_bytes - extra_bytes - face_bytes ||
        count_ * per_cell > maximum_bytes - extra_bytes - face_bytes - diffusion_bytes)
      return {StatusCode::allocation_failure, 10215};
    chemistry_budget_=maximum_bytes-count_*per_cell-extra_bytes-face_bytes-diffusion_bytes;
    if (common_transport_) {
      const auto allocated = FaceFluxStorage::allocate_workspace(cells, 1, mixture_storage_);
      if (!allocated) return allocated;
      thermal_coordinate_.resize(thermal_count);
      transport_bound_cells_.resize(thermal_count);
      mixture_species_.resize(ns_ - 1);
    }
    if (dynamic_tcr()) {
      const auto &names=gas.gas_identity().species_names;
      const auto find=[&](std::string_view name) {
        return std::size_t(std::find(names.begin(),names.end(),name)-names.begin());
      };
      fuel_=find(spec_.tcr.fuel);
      product_species_=find("H2O");
      if(product_species_==ns_) product_species_=find("CO2");
      dynamic_groups_={product_species_,find("O2"),find("OH")};
      if(fuel_==ns_ || product_species_==ns_ || dynamic_groups_[1]==ns_ ||
          ns_>120 || 2/c_z_<1 || 2/c_z_>16) return invalid();
      mixing_groups_.assign(ns_+1,tcr::detail::MixingGroup::radical);
      for(std::size_t s=0;s<ns_;++s) {
        if(names[s]=="H2O" || names[s]=="CO2")mixing_groups_[s]=tcr::detail::MixingGroup::product;
        else if(names[s]=="O2" || fuels_.contains(s) || s==fuel_)mixing_groups_[s]=tcr::detail::MixingGroup::reactant;
      }
      mixing_groups_[ns_]=tcr::detail::MixingGroup::product;
      if(dyn711()) {
        const auto &identity=gas.gas_identity();
        noble_.assign(ns_,0);
        for(std::size_t q=0;q<ns_;++q)
          noble_[q]=names[q]=="N2" || names[q]=="H2O" || names[q]=="CO2";
        mixture_offset_=2*spec_.tcr.oxidizer_oxygen_mass_fraction/
            identity.molecular_weights_kg_per_kmol[dynamic_groups_[1]];
        if (!fuels_.bilger(identity,mixture_weights_,mixture_offset_)) {
          if (report) std::fprintf(stderr,"reaction.fuels: specify one valid bilger_reference for dyn711\n");
          return invalid();
        }
        mixture_scalar_=SIZE_MAX;std::size_t passive{};
        for(const auto &scalar:model.transported_scalars)
          if(scalar.role==TransportedScalarRole::passive_scalar) {
            if(scalar.stable_name==spec_.tcr.mixture_fraction)mixture_scalar_=passive;
            ++passive;
          }
        if(mixture_scalar_==SIZE_MAX)return invalid();
        dyn_rates_.resize(count_*(2*ns_+1));
        tcr_history.configure_dyn711(gas.fingerprint(),count_,ns_,2/c_z_);
      } else tcr_history.configure_dynamic(gas.fingerprint(),count_,ns_,2/c_z_);
    } else if (tcr)
      tcr_history.configure(gas.fingerprint(), count_,
                            spec_.tcr.initialization_sign);
    workspace_ = std::make_unique<esf::detail::Workspace>(ns_, spec_.fields, deterministic_);
    if (implicit_transport()) {
      transport_rows_.resize(count_);
      if(indexed)stencil_storage_.resize(count_);
      if(compact_matrix)coefficient_storage_.resize(count_);
      if(words)line_storage_.resize(words);
      if(fixed_rows)flux_stencil_.resize(count_);
      if(accelerated)outer_history_.resize(count_);
      if (compact) {
        // Replace the PDF matrix copy in the same space. Only the pressure
        // factors are additional. Both are retained across outer sweeps.
        pdf_sweeps_.resize(2*count_);
        pressure_sweeps_.resize(2*count_);
      }
      if (reuse_diffusion) {
        diffusion_cache_=std::make_unique<ScalarDiffusionFaces>();
        const auto allocated=diffusion_cache_->allocate(cells_);
        if(!allocated)return allocated;
      }
      transport_pc_=std::make_unique<ColdPressureDilu>(
          transport_rows_,cells_,LinearIdentity{},true,compact ? &pdf_sweeps_ : nullptr);
    }
    rates_.resize(count_ * spec_.fields * stride_);
    reactor_density_.resize(count_ * spec_.fields);
    molecular_transport_cache_.resize(count_*(ns_+1));
    if(deterministic_)pasr_fraction_.resize(count_);
    reactor_samples_.resize(count_*spec_.fields);
    query_samples_.resize(count_*(spec_.fields+1));
    query_native_.resize(deterministic_ ? query_samples_.size() : 0);
    query_keys_.resize(query_samples_.size()*(ns_+2));
    thermal_entries_.resize(thermal_reuse_ ? query_samples_.size() : 0);
    gradients_.resize(3 * rates_.size());
    scratch_.resize(3 * count_);
    mass_divergence_.resize(count_);
    transport_carrier_density_.resize(count_);
    tuple_.resize(spec_.fields * stride_);
    noise_bounds_.resize(2*tuple_.size()+1);
    noise_.resize(stride_);
    wiener_.resize(spec_.fields);
    field_rates_.resize(spec_.fields);
    field_pressures_.resize(spec_.fields);
    field_densities_.resize(spec_.fields);
    means_.resize(stride_);
    independent_.resize(ns_ - 1);
    diffusion_.resize(ns_);
    enthalpies_.resize(ns_);
    query_rates_.resize(ns_);
    return {};
  }
  Status configure_immersed_exchange(MPI_Comm comm,
                                     const CartesianGeometryPlan &geometry,
                                     MeshPatch patch,
                                     const QuadraticStencilPlan &reconstruction,
                                     Span<const RemoteDonorFieldSpec> fields,
                                     std::uint64_t maximum_bytes) {
    auto status = RemoteDonorExchangePlan::analyze(
        comm, geometry.global_cells(), patch, reconstruction, fields, 10,
        immersed_halo_);
    if (!status)
      return status;
    const auto stats = immersed_halo_.stats();
    const auto old_bytes = owned_bytes();
    std::uint64_t bad = 0;
    if (stats.received_cells > UINT64_MAX - stats.supplied_cells ||
        stats.received_cells + stats.supplied_cells > UINT64_MAX / 256 ||
        stats.bytes_per_exchange > UINT64_MAX / 2)
      bad = 1;
    const auto metadata =
        bad ? 0 : (stats.received_cells + stats.supplied_cells) * 256;
    const auto buffers = bad ? 0 : 2 * stats.bytes_per_exchange;
    if (old_bytes > maximum_bytes || metadata > maximum_bytes - old_bytes ||
        buffers > maximum_bytes - old_bytes - metadata)
      bad = 1;
    if (MPI_Allreduce(MPI_IN_PLACE, &bad, 1, MPI_UINT64_T, MPI_MAX, comm) !=
        MPI_SUCCESS)
      return {StatusCode::mpi_failure, 10215};
    if (bad)
      return {StatusCode::allocation_failure, 10215};
    immersed_bytes_ = metadata + buffers;
    status = immersed_halo_.bind(comm);
    if (status)
      immersed_exchange_ = true;
    return status;
  }
  RemoteDonorExchangeStats halo_stats() const noexcept {
    auto result = immersed_exchange_ ? immersed_halo_.stats()
                                    : RemoteDonorExchangeStats{};
    if(dynamic_plan_) {
      const auto s=dynamic_plan_->stats();
      result.received_cells+=s.received_cells;
      result.supplied_cells+=s.supplied_cells;
      result.bytes_per_exchange+=5*s.bytes_per_exchange;
      result.peer_messages+=5*s.peer_messages;
    }
    return result;
  }
  RemoteDonorExchangeCounters immersed_counters() const noexcept {
    return immersed_exchange_ ? immersed_halo_.runtime_counters()
                              : RemoteDonorExchangeCounters{};
  }
  Status
  preflight_immersed_exchange(Span<const FieldView> fields) const noexcept {
    return immersed_exchange_ ? immersed_halo_.preflight_exchange(10, fields)
                              : Status{};
  }
  Status exchange_immersed(Span<FieldView> fields) noexcept {
    return immersed_exchange_ ? immersed_halo_.exchange(10, fields) : Status{};
  }
  void bind_immersed(const IbmEquationInterfacePlan &plan) noexcept {
    immersed_ = &plan;
  }
  Status validate_restart_cell(const std::vector<RestartImageField> &fields,
                               std::size_t start, std::size_t cell,
                               Span<const double> mean_species, double mean_h,
                               double pressure,
                               const ProductReactionSources &gas,
                               const ThermodynamicsPlan &thermo,
                               portable::Revision revision,
                               PdfStartState* startup = nullptr) noexcept {
    if (fields.size() != start + spec_.fields + 2 + (restart_carrier() ? 1U : 0U) ||
        mean_species.size != ns_ - 1)
      return invalid();
    std::fill(means_.begin(), means_.end(), 0.0);
    for (std::size_t f = 0; f < spec_.fields; ++f) {
      const auto &field = fields[start + f];
      if (field.role != RestartFieldRole::stochastic_field ||
          field.components != stride_ ||
          field.values.size() != count_ * stride_)
        return invalid();
      const double *row = field.values.data() + cell * stride_;
      portable::GasSample sample;
      ThermoState material;
      auto status = query(gas, thermo, row, pressure, revision, sample, false,
                          SIZE_MAX, startup ? &material : nullptr);
      if (!status)
        return status;
      if (startup) startup->add(material);
      for (std::size_t c = 0; c < stride_; ++c)
        means_[c] += row[c] / spec_.fields;
    }
    const auto mapping = gas.species_indices();
    for (std::size_t s = 0; s < mapping.size; ++s)
      if (std::abs(means_[mapping.data[s]] - mean_species.data[s]) > 2e-12)
        return numerical();
    if (std::abs(means_[ns_] - mean_h) > 2e-12 * std::max(1., std::abs(mean_h)))
      return numerical();
    const auto &cache = fields[start + spec_.fields];
    if (cache.role != RestartFieldRole::stochastic_transport ||
        cache.components != 4 || cache.values.size() != 4 * count_ ||
        !std::isfinite(cache.values[4 * cell]) ||
        !(cache.values[4 * cell] > 0) ||
        !std::isfinite(cache.values[4 * cell + 1]) ||
        cache.values[4 * cell + 1] < 0 ||
        !std::isfinite(cache.values[4 * cell + 2]) ||
        !(cache.values[4 * cell + 2] > 0) ||
        !std::isfinite(cache.values[4 * cell + 3]) ||
        cache.values[4 * cell + 3] < 0)
      return numerical();
    const auto& auxiliary=fields[start+spec_.fields+1];
    if (auxiliary.role!=RestartFieldRole::stochastic_auxiliary ||
        auxiliary.components!=stride_ || auxiliary.values.size()!=count_*stride_)
      return invalid();
    if (startup && (!startup->finish() ||
        !std::equal(means_.begin(), means_.begin() + stride_,
                    auxiliary.values.data() + cell * stride_)))
      return numerical();
    return query_auxiliary(gas,thermo,auxiliary.values.data()+cell*stride_,pressure,revision);
  }
  const FuelMap& fuels() const noexcept { return fuels_; }
  void describe_fuel(const portable::GasIdentity& gas) const {
    fuels_.describe(gas,chemistry_screen_);
  }
  std::uint64_t owned_bytes() const noexcept {
    if (!enabled())
      return fuels_.bytes();
    std::uint64_t bytes =
        fuels_.bytes() + thermal_entries_.capacity()*sizeof(ThermalEntry) +
        sizeof(*this) + pasr_fraction_.capacity()*sizeof(double) + query_native_.capacity()*sizeof(ThermoState) + query_samples_.capacity()*sizeof(portable::GasSample) + query_keys_.capacity()*sizeof(double) + (chemistry_batch_ ? chemistry_batch_->owned_bytes() : 0) + reactor_samples_.capacity()*sizeof(portable::GasSample) + immersed_bytes_ + workspace_->owned_bytes() +
        mixture_storage_.counters().aligned_payload_bytes +
        molecular_transport_cache_.capacity()*sizeof(double) +
        mixture_species_.capacity() * sizeof(ConstFieldView) +
        tcr_history.owned_bytes() +
        (dynamic_plan_ ? dynamic_plan_->owned_bytes() : 0) +
        mixing_groups_.capacity()*sizeof(tcr::detail::MixingGroup) +
        spec_.tcr.fuel.capacity() + spec_.tcr.mixture_fraction.capacity() + noble_.capacity() + 2 +
        transport_rows_.capacity()*sizeof(ColdPressureRow) +
        stencil_storage_.capacity()*sizeof(std::uint8_t) +
        coefficient_storage_.capacity()*sizeof(ColdStencilCoefficients) +
        line_storage_.capacity()*sizeof(std::uint64_t) +
        flux_stencil_.capacity()*sizeof(FluxStencilRow) +
        outer_history_.capacity()*sizeof(OuterAcceleration::History) +
        (pdf_sweeps_.capacity()+pressure_sweeps_.capacity())*sizeof(ColdPressureDilu::Sweep) +
        (diffusion_cache_ ? sizeof(ScalarDiffusionFaces)+diffusion_cache_->owned_payload_bytes() : 0) +
        (transport_pc_ ? sizeof(ColdPressureDilu)+transport_pc_->owned_payload_bytes() : 0) +
        reactants_.capacity() * sizeof(std::size_t) +
        passive_schmidt_.capacity() * sizeof(std::array<double, 2>) +
        (spec_.initial_species_offsets.capacity() +
         spec_.tcr.progress_weights.capacity()) *
            sizeof(double) +
        spec_.tcr.reactants.capacity() * sizeof(std::string);
    for (const auto &name : spec_.tcr.reactants)
      bytes += name.capacity() + 1;
    for (const auto *v :
         {&rates_, &gradients_, &scratch_, &mass_divergence_, &tuple_, &means_,
          &noise_bounds_, &noise_, &reactor_density_, &transport_carrier_density_,
          &independent_, &diffusion_, &enthalpies_, &query_rates_, &thermal_coordinate_, &transport_bound_cells_,
          &field_rates_, &field_pressures_, &field_densities_, &dyn_rates_, &mixture_weights_})
      bytes += v->capacity() * sizeof(double);
    return bytes + wiener_.capacity()*sizeof(std::array<double,3>);
  }
  bool enabled() const noexcept { return bool(workspace_); }
  // A pressure-corrected carrier can differ from an EOS reconstruction
  // by a few ulps. Preserve the actual density at both history levels.
  bool restart_carrier() const noexcept {
    return deterministic_ || (restart_carrier_ && implicit_transport());
  }
  bool deterministic() const noexcept { return deterministic_; }
  bool dyn711() const noexcept {
    const auto* entry=comb::tcr_entry(spec_.tcr.model);
    return entry && entry->history==comb::MixingHistory::window;
  }
  bool dynamic_tcr() const noexcept { return dynamic_tcr_model(spec_.tcr.model); }
  bool implicit_transport() const noexcept { return enabled() && (spec_.tcr.mode!=TcrMode::experimental || dynamic_tcr()); }
  std::vector<ColdPressureRow>& transport_rows() noexcept { return transport_rows_; }
  Span<ColdStencilCoefficients> coefficient_storage() noexcept {
    return {coefficient_storage_.data(),coefficient_storage_.size()};
  }
  Span<std::uint8_t> stencil_storage() noexcept {
    return {stencil_storage_.data(),stencil_storage_.size()};
  }
  Span<OuterAcceleration::History> outer_history() noexcept {
    return {outer_history_.data(),outer_history_.size()};
  }
  Span<FluxStencilRow> flux_stencil() noexcept {
    return {flux_stencil_.data(),flux_stencil_.size()};
  }
  Span<std::uint64_t> line_storage() noexcept {
    return {line_storage_.data(),line_storage_.size()};
  }
  ScalarDiffusionFaces* diffusion_cache() noexcept { return diffusion_cache_.get(); }
  std::vector<ColdPressureDilu::Sweep>* pressure_sweeps() noexcept {
    return pressure_sweeps_.empty() ? nullptr : &pressure_sweeps_;
  }
  ColdPressureDilu& transport_preconditioner() noexcept { return *transport_pc_; }
  double mixing_cd() const noexcept { return iem_ ? iem_->cd : 2/c_z_; }
  double mixing_cd(std::size_t cell,std::size_t component) const noexcept {
    if(!dynamic_tcr() || spec_.tcr.mode==TcrMode::shadow)return mixing_cd();
    if(dyn711())return tcr_history.dyn711()->cphi(cell);
    const auto *p=tcr_history.dynamic()->accepted(cell)+5*ns_;
    return tcr::detail::dynamic_group_cd({p[0],p[1],p[2]},mixing_groups_[component]);
  }
  double mixing_control(std::size_t cell,std::size_t component) const noexcept {
    if(deterministic_)return 0.;
    if(!dynamic_tcr() || spec_.tcr.mode==TcrMode::shadow)return 1.;
    if(dyn711())return tcr_history.dyn711()->accepted(cell,component==ns_ ? fuel_ : component).effective;
    const auto species=component==ns_ ? product_species_ : component;
    return tcr_history.dynamic()->accepted(cell)[5*species+3];
  }
  // Called by the serial batch owner before the physical source loop.
  void record_mixing_batch() noexcept {
    if (iem_) ++mixing_batches_;
  }
  portable::Status mixing_source(std::size_t cell, std::size_t component,
      double volume, double molecular, double turbulent, double mean,
      esf::detail::IemSource& out) const noexcept {
    if (iem_) return iem_->source(volume, molecular, turbulent, mean, out);
    return esf::detail::iem_source(volume, molecular, turbulent,
        mixing_cd(cell,component), mixing_control(cell,component), mean, out);
  }
  Status configure_dynamic_exchange(MPI_Comm comm,const CartesianGeometryPlan &geometry,
      MeshPatch patch,std::uint64_t maximum_bytes) {
    if(!dynamic_tcr())return {};
    dynamic_plan_.emplace();
    return dynamic_plan_->configure(comm,geometry,patch,
        {!physical_boundary_[0],!physical_boundary_[2],!physical_boundary_[4]},
        ns_,dynamic_groups_,maximum_bytes);
  }
  Status finish_dynamic(Span<const FieldView> fields,ConstFieldView auxiliary,
      ConstFieldView density,std::uint64_t step) noexcept {
    if(dyn711())return {}; // Terminal pressure/transport state owns this model's statistics.
    return dynamic_tcr() && dynamic_plan_ ? dynamic_plan_->finish(
        *tcr_history.dynamic(),fields,auxiliary,density,
        immersed_ ? immersed_->cell_activity() : Span<const std::uint8_t>{},step) :
        dynamic_tcr() ? invalid() : Status{};
  }
  Status seed_dyn711_mixture(Span<const FieldView> fields,Span<FieldView> passives) noexcept {
    if(!dyn711())return {};
    if(fields.size!=spec_.fields || !fields.data || !passives.data || mixture_scalar_>=passives.size)
      return invalid();
    auto &mixture=passives.data[mixture_scalar_];
    if(!valid_cell_view(as_const(mixture),cells_,0,1,0))return invalid();
    std::size_t i{};
    for(int z=0;z<cells_.z;++z)for(int y=0;y<cells_.y;++y)for(int x=0;x<cells_.x;++x,++i) {
      if(!active(i))continue;
      long double value=mixture_offset_;
      for(std::size_t q=0;q<ns_;++q)for(std::size_t f=0;f<spec_.fields;++f)
        value+=mixture_weights_[q]*static_cast<long double>(fields.data[f].unchecked({x,y,z},q))/spec_.fields;
      if(!std::isfinite(value))return numerical();
      mixture.unchecked({x,y,z},0)=static_cast<double>(value);
    }
    return {};
  }
  Status finish_dyn711(const ProductReactionSources &gas,const TurbulencePlan &turbulence,
      Span<const FieldView> fields,ConstFieldView auxiliary,Span<const FieldView> passives,
      ConstFieldView density,ConstFieldView viscosity,ConstFieldView velocity_gradient) noexcept {
    if(!dyn711())return {};
    if(!dynamic_plan_ || fields.size!=spec_.fields || !fields.data ||
        !passives.data || mixture_scalar_>=passives.size)return invalid();
    // All pressure corrections have finished. Reuse their immutable seed arena
    // for terminal physical means; no persistent per-cell mean copy is needed.
    correction_seed_ready_=false;
    const auto view=[&](double *data,std::uint8_t components) {
      FieldView v;
      v.base=data;v.interior=cells_;v.components=components;
      v.stride_y=cells_.x;v.stride_z=std::size_t(cells_.x)*cells_.y;v.component_stride=count_;
      v.field=1;v.revision=transport_revision_.input_revision;
      v.storage_identity=reinterpret_cast<StorageIdentity>(data);
      v.revision_domain=reinterpret_cast<RevisionDomainIdentity>(this);
      return v;
    };
    auto physical=view(gradients_.data(),static_cast<std::uint8_t>(ns_));
    std::size_t i{};
    for(int z=0;z<cells_.z;++z)for(int y=0;y<cells_.y;++y)for(int x=0;x<cells_.x;++x,++i) {
      for(std::size_t q=0;q<ns_;++q) {
        long double mean{};
        for(std::size_t f=0;f<spec_.fields;++f)mean+=
            fields.data[f].unchecked({x,y,z},q)/static_cast<long double>(spec_.fields);
        physical.unchecked({x,y,z},q)=static_cast<double>(mean);
      }
      gradients_[ns_*count_+i]=0.; // Explicit absent-OH coordinate for reduced mechanisms.
    }
    const auto activity=immersed_ ? immersed_->cell_activity() : Span<const std::uint8_t>{};
    const auto &mw=gas.gas_identity().molecular_weights_kg_per_kmol;
    const Dyn711StatisticsInput input{as_const(physical),as_const(view(dyn_rates_.data(),ns_)),
        as_const(view(dyn_rates_.data()+ns_*count_,ns_)),
        as_const(view(dyn_rates_.data()+2*ns_*count_,1)),density,viscosity,velocity_gradient,
        {mw.data(),mw.size()},activity,transport_dt_,spec_.tcr.weak_rate_threshold};
    auto status=dynamic_plan_->stage_rates(*tcr_history.dyn711(),turbulence,input);
    if(!status)return status;
    const auto component=[](ConstFieldView v,std::size_t q) {
      v.base+=q*v.component_stride;v.components=1;return v;
    };
    const auto zero=as_const(view(gradients_.data()+ns_*count_,1));
    const auto mixture=as_const(passives.data[mixture_scalar_]);
    const auto oh=dynamic_groups_[2];
    const std::array<ConstFieldView,3> means{mixture,component(as_const(physical),fuel_),
        oh<ns_ ? component(as_const(physical),oh) : zero};
    const std::array<ConstFieldView,3> coordinates{mixture,component(auxiliary,fuel_),
        oh<ns_ ? component(auxiliary,oh) : zero};
    return dynamic_plan_->finish(*tcr_history.dyn711(),means,coordinates,density,activity);
  }
  double fixed_noise_source(std::size_t cell,std::size_t field,std::size_t component) const noexcept {
    return rates_[slot(cell,field,component)];
  }
  double pressure_source(std::size_t cell) const noexcept { return mass_divergence_[cell]; }
  // PDF transport uses the last accepted pressure increment, divided by its
  // own time interval, plus the refreshed accepted U dot grad(p). Reuse the
  // mass-divergence workspace after prepare_transport has frozen all noise.
  Status prepare_pressure_work(const CartesianKernelPlan& kernels,
      PrimitiveHistory pressure, ConstFieldView velocity, double reference,
      double previous_reference, double previous_dt, bool fixed_pressure=false) noexcept {
    if (!implicit_transport() || !transport_pending_ || !std::isfinite(previous_dt) ||
        previous_dt<0 || !std::isfinite(reference) || !std::isfinite(previous_reference))
      return invalid();
    if(fixed_pressure) {std::fill(mass_divergence_.begin(),mass_divergence_.end(),0.);return {};}
    auto gradient=scratch_view(pressure.accepted,3);
    const auto p=pressure.accepted;
    auto status=cartesian_gradient(kernels,{{&p,1},{&gradient,1},
        {{0,0,0},cells_},0,0,1,0,nullptr});
    if(status && immersed_)status=immersed_->correct_pressure_gradient(p,gradient);
    if(!status)return status;
    std::size_t i=0;
    for(int z=0;z<cells_.z;++z)for(int y=0;y<cells_.y;++y)for(int x=0;x<cells_.x;++x,++i) {
      mass_divergence_[i]=0;
      if(!active(i))continue;
      const Int3 cell{x,y,z};
      double work=previous_dt>0 ? ((reference-previous_reference)+
          (p.unchecked(cell,0)-pressure.previous.unchecked(cell,0)))/previous_dt : 0;
      for(unsigned a=0;a<3;++a)work+=velocity.unchecked(cell,a)*gradient.unchecked(cell,a);
      if(!std::isfinite(work))return numerical();
      mass_divergence_[i]=work;
    }
    return {};
  }
  bool common_transport() const noexcept { return enabled() && common_transport_; }
  void reset_transport_bounds() noexcept {
    std::fill(transport_bound_cells_.begin(),transport_bound_cells_.end(),0.);
    transport_bounds_active_=false;
  }
  FieldView transport_bound_view(ConstFieldView reference) noexcept {
    auto result=scratch_view(reference,1);
    if(transport_bound_cells_.empty())return {};
    const auto nx=std::size_t(cells_.x)+4,ny=std::size_t(cells_.y)+4;
    result.base=transport_bound_cells_.data()+2+2*nx+2*nx*ny;
    result.ghosts={2,2,2};result.stride_y=nx;result.stride_z=nx*ny;
    result.component_stride=transport_bound_cells_.size();
    result.storage_identity=reinterpret_cast<std::uintptr_t>(transport_bound_cells_.data());
    return result;
  }
  void activate_transport_bounds() noexcept { transport_bounds_active_=true; }
  Status prepare_mixture_faces(const CartesianKernelPlan &kernels,
                               const ThermodynamicsPlan &thermo,
                               Span<const ConstFieldView> species,
                               ConstFieldView enthalpy, ConstFieldView gamma,
                               ConstFaceFluxView flux, RevisionToken generation,
                               MixtureTransportFaces &mixture,
                               bool reference_limiter = false,
                               bool donor_only = false) noexcept {
    if (!common_transport() || species.size != ns_ - 1 || !species.data ||
        (reference_limiter && !implicit_transport()))
      return invalid();
    // The reference PDF scheme limits transported enthalpy directly.
    // The usual material coordinate subtracts a composition-dependent
    // offset, so its upstream and centre gradients can have different signs.
    ConstFieldView coordinate = enthalpy;
    auto policy = MixtureFlatStencilPolicy::gradient_ratio;
    if (!reference_limiter) {
      const std::size_t nx = std::size_t(cells_.x) + 4;
      const std::size_t ny = std::size_t(cells_.y) + 4;
      auto thermal = scratch_view(enthalpy, 1);
      thermal.base = thermal_coordinate_.data() + 2 + 2 * nx + 2 * nx * ny;
      thermal.ghosts = {2, 2, 2};
      thermal.stride_y = nx; thermal.stride_z = nx * ny;
      thermal.component_stride = thermal_coordinate_.size();
      thermal.storage_identity = reinterpret_cast<std::uintptr_t>(thermal_coordinate_.data());
      // Each stochastic field and the mean use their own h/Y coordinates,
      // with the same compiled reference and Cartesian face stencil.
      for (int z = -2; z < cells_.z + 2; ++z)
        for (int y = -2; y < cells_.y + 2; ++y)
          for (int x = -2; x < cells_.x + 2; ++x) {
            if (int(x < 0 || x >= cells_.x) + int(y < 0 || y >= cells_.y) +
                int(z < 0 || z >= cells_.z) > 1) continue;
            const Int3 c{x, y, z};
            for (std::size_t s = 0; s < species.size; ++s)
              independent_[s] = species.data[s].unchecked(c, 0);
            const auto status = thermo.transport_enthalpy_coordinate_from_h(
                enthalpy.unchecked(c, 0), {independent_.data(), independent_.size()},
                thermal.unchecked(c, 0));
            if (!status) return status;
          }
      coordinate = as_const(thermal);
      policy = implicit_transport() ? MixtureFlatStencilPolicy::upwind_constraint
                                    : MixtureFlatStencilPolicy::ignore_roundoff;
    }
    FaceFluxView workspace;
    auto status = mixture_storage_.workspace_view(0, generation, workspace);
    if (status) status = prepare_cartesian_mixture_transport(kernels,
        species, coordinate, gamma, flux, workspace, generation,
        mixture, immersed_, policy);
    if(status && transport_bounds_active_)
      status=constrain_mixture_bounds(kernels,as_const(transport_bound_view(enthalpy)),
          gamma,flux,workspace,immersed_,donor_only);
    return status;
  }
  // A first-sweep retry restores the identical accepted tuple. Its marks
  // only grow, so max(old, upwind - physical) is idempotent on old faces.
  Status extend_mixture_bounds(const CartesianKernelPlan &kernels,
      ConstFieldView enthalpy, ConstFieldView gamma, ConstFaceFluxView flux,
      const MixtureTransportFaces &mixture) noexcept {
    if(!transport_bounds_active_ || mixture.face_flux!=flux.revision)return invalid();
    FaceFluxView workspace;
    auto status=mixture_storage_.workspace_view(0,mixture.linearization,workspace);
    if(!status)return status;
    return constrain_mixture_bounds(kernels,as_const(transport_bound_view(enthalpy)),
        gamma,flux,workspace,immersed_,true);
  }
  ProductTcrHistory tcr_history;
  double offset(std::size_t f, std::size_t s) const noexcept {
    return spec_.initial_species_offsets.empty()
               ? 0
               : spec_.initial_species_offsets[f * (ns_ - 1) + s];
  }
  Status initialize(Span<FieldView> fields,
                    Span<const ConstFieldView> mean_species,
                    ConstFieldView mean_h, const ProductReactionSources &gas,
                    const ThermodynamicsPlan &thermo,
                    double pressure) noexcept {
    if (fields.size != spec_.fields || mean_species.size != ns_ - 1)
      return invalid();
    const auto mapping = gas.species_indices();
    for (int z = 0; z < cells_.z; ++z)
      for (int y = 0; y < cells_.y; ++y)
        for (int x = 0; x < cells_.x; ++x) {
          Int3 cell{x, y, z};
          for (std::size_t f = 0; f < fields.size; ++f) {
            double sum = 0;
            auto *row = tuple_.data() + f * stride_;
            for (std::size_t s = 0; s < mapping.size; ++s) {
              row[mapping.data[s]] =
                  mean_species.data[s].unchecked(cell, 0) + offset(f, s);
              sum += row[mapping.data[s]];
            }
            row[gas.dependent_index()] = 1 - sum;
            row[ns_] = mean_h.unchecked(cell, 0);
            portable::GasSample sample;
            auto status = query(gas, thermo, row, pressure, {0, 1, 1}, sample);
            if (!status)
              return status;
            for (std::size_t c = 0; c < stride_; ++c)
              fields.data[f].unchecked(cell, c) = row[c];
          }
        }
    return {};
  }
  // Explicit transport carries its own statistical auxiliary mean. The
  // implicit REFERENCE schedule replaces this with its independent field0 solve.
  Status capture_auxiliary(Span<const FieldView> fields, FieldView auxiliary) const noexcept {
    if(fields.size!=spec_.fields || auxiliary.components!=stride_ ||
       auxiliary.interior.x!=cells_.x || auxiliary.interior.y!=cells_.y || auxiliary.interior.z!=cells_.z)
      return invalid();
    for(std::size_t f=0;f<fields.size;++f)
      if(fields.data[f].components!=stride_ || fields.data[f].interior.x!=cells_.x ||
         fields.data[f].interior.y!=cells_.y || fields.data[f].interior.z!=cells_.z) return invalid();
    for(int z=0;z<cells_.z;++z)for(int y=0;y<cells_.y;++y)for(int x=0;x<cells_.x;++x)
      for(std::size_t c=0;c<stride_;++c) {
        long double mean=0;
        for(std::size_t f=0;f<fields.size;++f)mean+=static_cast<long double>(fields.data[f].unchecked({x,y,z},c))/fields.size;
        auxiliary.unchecked({x,y,z},c)=static_cast<double>(mean);
      }
    return {};
  }
  template <class ScalarView>
  Status refresh_transport(const TransportPlan &transport,
                           ConstFieldView temperature, Span<ScalarView> species,
                           ConstFieldView molecular, ConstFieldView effective,
                           ConstFieldView cp, FieldView conductivity,
                           FieldView gamma) noexcept {
    if (species.size != independent_.size())
      return invalid();
    // Repeated SGS refreshes need new turbulent diffusivity, but intrinsic
    // conductivity depends only on T/Y and the immutable transport plan.
    // Cache only exact input matches; every nonzero composition change misses.
    if(molecular_transport_identity_!=transport.fingerprint()) {
      std::fill(molecular_transport_cache_.begin(),molecular_transport_cache_.end(),0.);
      molecular_transport_identity_=transport.fingerprint();
    }
    for (int z = 0; z < cells_.z; ++z)
      for (int y = 0; y < cells_.y; ++y)
        for (int x = 0; x < cells_.x; ++x) {
          const Int3 cell{x, y, z};
          for (std::size_t s = 0; s < species.size; ++s)
            independent_[s] = species.data[s].unchecked(cell, 0);
          const auto index=(std::size_t(z)*cells_.y+y)*cells_.x+x;
          auto* cached=molecular_transport_cache_.data()+index*(ns_+1);
          const double thermal=temperature.unchecked(cell,0);
          if(!(cached[0]>0) || cached[1]!=thermal ||
              !std::equal(independent_.begin(),independent_.end(),cached+2)) {
            MolecularTransportState intrinsic;
            const auto status=transport.evaluate(thermal,
                {independent_.data(),independent_.size()},intrinsic);
            if(!status)return status;
            cached[0]=intrinsic.conductivity;cached[1]=thermal;
            std::copy(independent_.begin(),independent_.end(),cached+2);
          }
          const double turbulent =
              effective.unchecked(cell, 0) - molecular.unchecked(cell, 0);
          const double heat_capacity = cp.unchecked(cell, 0);
          const double coefficient =
              cached[0] / heat_capacity + turbulent / sc_t_;
          if (!(heat_capacity > 0) || !std::isfinite(turbulent) ||
              turbulent < 0 || !std::isfinite(coefficient) ||
              !(coefficient > 0))
            return numerical();
          gamma.unchecked(cell, 0) = coefficient;
          conductivity.unchecked(cell, 0) = coefficient * heat_capacity;
        }
    return {};
  }
  Status cache_transport(FieldView cache, ConstFieldView rho, ConstFieldView mu,
                         ConstFieldView mu_eff, ConstFieldView lambda,
                         ConstFieldView cp) noexcept {
    if (cache.components!=4) return invalid();
    for (int z = 0; z < cells_.z; ++z)
      for (int y = 0; y < cells_.y; ++y)
        for (int x = 0; x < cells_.x; ++x) {
          Int3 cell{x, y, z};
          const double density = rho.unchecked(cell, 0),
                       heat_capacity = cp.unchecked(cell, 0);
          const double turbulent =
              mu_eff.unchecked(cell, 0) - mu.unchecked(cell, 0);
          const double gamma = lambda.unchecked(cell, 0) / heat_capacity;
          if (!(density > 0) || !(heat_capacity > 0) || !std::isfinite(gamma) ||
              !(gamma > 0) || !std::isfinite(turbulent) || turbulent < 0 ||
              !std::isfinite(mu.unchecked(cell,0)) || mu.unchecked(cell,0)<=0)
            return numerical();
          cache.unchecked(cell, 0) = gamma;
          cache.unchecked(cell, 1) = turbulent / (sc_t_ * density);
          // Frozen material belongs to the accepted step, including retries.
          // IEM uses dynamic viscosities; diffusion keeps its own coefficient.
          cache.unchecked(cell, 2) = mu.unchecked(cell,0);
          cache.unchecked(cell, 3) = turbulent;
        }
    return {};
  }
  // Apply one common conservative exchange to every stochastic field before
  // querying TCR or forming any transport gradient. These are workspace views;
  // accepted native fields and the gas transaction remain untouched.
  Status deposit_sources(const portable::ExchangeBatchReport &exchange,
                         const ProductReactionSources &gas,
                         const ThermodynamicsPlan &thermo,
                         const TransportPlan &transport,
                         portable::Revision revision, ConstFieldView density,
                         ConstFieldView pi, double reference,
                         Span<const ConstFieldView> fields,
                         ConstFieldView accepted_cache, FieldView post_density,
                         Span<FieldView> post_fields,
                         Span<FieldView> post_species, FieldView post_enthalpy,
                         FieldView post_cache) noexcept {
    if (!enabled() || !exchange.available || exchange.cell_count != count_ ||
        !exchange.cells || fields.size != spec_.fields ||
        post_fields.size != spec_.fields || post_species.size != ns_ - 1 ||
        accepted_cache.components!=4 || post_cache.components!=4)
      return invalid();
    const auto mapping = gas.species_indices();
    std::size_t i = 0;
    for (int z = 0; z < cells_.z; ++z)
      for (int y = 0; y < cells_.y; ++y)
        for (int x = 0; x < cells_.x; ++x, ++i) {
          const Int3 cell{x, y, z};
          const auto &row = exchange.cells[i];
          const double mass = density.unchecked(cell, 0) * row.volume_m3;
          const double next = row.gas.gas_mass_candidate_kg;
          if (!(mass > 0) || !(next > 0) || !(row.volume_m3 > 0) ||
              std::abs(next - mass - row.gas.gas_mass_delta_kg) >
                  1e-12 * std::max(mass, next))
            return numerical();
          const double new_density = row.gas.gas_mass_delta_kg == 0
                                         ? density.unchecked(cell, 0)
                                         : next / row.volume_m3;
          post_density.unchecked(cell, 0) = new_density;
          std::fill(means_.begin(), means_.end(), 0.);
          for (std::size_t f = 0; f < spec_.fields; ++f) {
            auto *tuple = tuple_.data() + f * stride_;
            for (std::size_t c = 0; c < stride_; ++c) {
              const double delta =
                  c == ns_ ? row.gas.gas_thermochemical_enthalpy_delta_j
                           : row.gas_species_mass_delta_kg[c];
              tuple[c] =
                  row.gas.gas_mass_delta_kg == 0 && delta == 0
                      ? fields.data[f].unchecked(cell, c)
                      : (mass * fields.data[f].unchecked(cell, c) + delta) /
                            next;
              means_[c] += tuple[c] / spec_.fields;
            }
            portable::GasSample sample;
            auto status =
                query(gas, thermo, tuple, reference + pi.unchecked(cell, 0),
                      revision, sample);
            if (!status)
              return status;
            for (std::size_t c = 0; c < stride_; ++c)
              post_fields.data[f].unchecked(cell, c) = tuple[c];
          }
          for (std::size_t s = 0; s < mapping.size; ++s) {
            independent_[s] = means_[mapping.data[s]];
            post_species.data[s].unchecked(cell, 0) = independent_[s];
          }
          post_enthalpy.unchecked(cell, 0) = means_[ns_];
          portable::GasSample sample;
          auto status =
              query(gas, thermo, means_.data(),
                    reference + pi.unchecked(cell, 0), revision, sample);
          MolecularTransportState intrinsic;
          if (status)
            status = transport.evaluate(
                sample.temperature_k,
                {independent_.data(), independent_.size()}, intrinsic);
          if (!status)
            return status;
          // Read the accepted eddy viscosity from the shared material cache.
          const double turbulent = accepted_cache.unchecked(cell, 3);
          const double gamma =
              intrinsic.conductivity / sample.cp_j_per_kg_k + turbulent / sc_t_;
          if (!std::isfinite(gamma) || gamma <= 0 ||
              !std::isfinite(turbulent) || turbulent < 0)
            return numerical();
          post_cache.unchecked(cell, 0) = gamma;
          post_cache.unchecked(cell, 1) = turbulent / (sc_t_ * new_density);
          post_cache.unchecked(cell, 2) = intrinsic.viscosity;
          post_cache.unchecked(cell, 3) = turbulent;
        }
    return {};
  }
  Status source_diffusion(const CartesianKernelPlan &kernels,
                          const EnthalpyEquationPlan &enthalpy_plan,
                          ConstFieldView post_cache, ConstFieldView enthalpy,
                          Span<const ConstFieldView> species,
                          FieldView enthalpy_rate,
                          Span<FieldView> species_rates,
                          Span<const ConstFieldView> passives,
                          Span<FieldView> passive_rates,
                          FieldView diffusivity) noexcept {
    if (species.size != ns_ - 1 || species_rates.size != species.size ||
        passives.size != passive_schmidt_.size() ||
        passive_rates.size != passives.size)
      return invalid();
    auto gamma = post_cache;
    gamma.components = 1;
    const auto evaluate = [&](ConstFieldView field, FieldView rate) noexcept {
      KernelInvocation call{{&field, 1}, {&rate, 1}, {{0, 0, 0}, cells_}, 0, 0,
                            1,           0};
      auto result = cartesian_diffusion(kernels, gamma, call);
      if (result && immersed_)
        result =
            field.field == enthalpy.field
                ? immersed_->correct_zero_normal_diffusion(field, gamma, rate)
                : immersed_->correct_impermeable_scalar_diffusion(field, gamma,
                                                                  rate);
      return result;
    };
    auto status = evaluate(enthalpy, enthalpy_rate);
    if (status)
      status = apply_heat_flux_boundary(enthalpy_plan, kernels, enthalpy,
          gamma, {{0, 0, 0}, cells_}, enthalpy_rate,
          immersed_ ? immersed_->cell_activity() : Span<const std::uint8_t>{});
    for (std::size_t s = 0; s < species.size && status; ++s)
      status = evaluate(species.data[s], species_rates.data[s]);
    for (std::size_t s = 0; s < passives.size && status; ++s) {
      for (int z = -2; z < cells_.z + 2; ++z)
        for (int y = -2; y < cells_.y + 2; ++y)
          for (int x = -2; x < cells_.x + 2; ++x) {
            const Int3 c{x, y, z};
            diffusivity.unchecked(c, 0) =
                post_cache.unchecked(c, 2) / passive_schmidt_[s][0] +
                post_cache.unchecked(c, 3) / passive_schmidt_[s][1];
          }
      const auto field = passives.data[s];
      auto rate = passive_rates.data[s];
      KernelInvocation call{{&field, 1}, {&rate, 1}, {{0, 0, 0}, cells_}, 0, 0,
                            1,           0};
      status = cartesian_diffusion(kernels, as_const(diffusivity), call);
      if (status && immersed_)
        status = immersed_->correct_impermeable_scalar_diffusion(
            field, as_const(diffusivity), rate);
    }
    return status;
  }
  Status prepare_transport(MPI_Comm communicator, const CartesianKernelPlan &kernels,
                 const EnthalpyEquationPlan &enthalpy_plan,
                 const ProductReactionSources &gas,
                 const ThermodynamicsPlan &thermo,
                 Span<const ConstFieldView> accepted, Span<FieldView> trial,
                 ConstFieldView cache, ConstFieldView rho, ConstFieldView pi,
                 Span<const ConstFieldView> mean_species, ConstFieldView mean_h,
                 double pressure_reference, ConstFaceFluxView flux, double time,
                 double dt, std::uint64_t step, RevisionToken generation,
                 Span<FieldView> sources) noexcept {
    transport_ready_ = false;
    transport_pending_ = false;
    correction_seed_ready_ = false;
    mixing_batches_ = 0;
    unsigned invalid_input = accepted.size != spec_.fields || trial.size != spec_.fields ||
        sources.size != ns_ - 1 || mean_species.size != ns_ - 1 || !(dt > 0) ||
        !std::isfinite(dt) || !std::isfinite(1/dt) || cache.components!=4 ||
        !valid_cell_view(rho,cells_,0,1,0) || !valid_flux_view(flux,cells_,flux.revision);
    if(MPI_Allreduce(MPI_IN_PLACE,&invalid_input,1,MPI_UNSIGNED,MPI_MAX,
                     communicator)!=MPI_SUCCESS) return {StatusCode::mpi_failure,10215};
    if(invalid_input) return invalid();
    if(dynamic_tcr()) {
      const auto begun=dyn711() ? tcr_history.dyn711()->begin(step) : tcr_history.dynamic()->begin(step);
      if(!begun)return begun;
    }
    // Freeze the transport's extensive carrier before any chemistry. It is
    // distinct from each reactor's PH/EOS density. PDF-before-flow chemistry
    // uses the same frozen rho as its transport time term. The legacy
    // conservative remap path retains its equivalent transported carrier.
    std::size_t carrier_cell=0;
    for(int z=0;z<cells_.z;++z)for(int y=0;y<cells_.y;++y)
      for(int x=0;x<cells_.x;++x,++carrier_cell) {
        const Int3 c{x,y,z};
        const double accepted=rho.unchecked(c,0),volume=cell_volume(kernels,c);
        const double carrier=implicit_transport() && !fixed_chemistry_carrier_ && active(carrier_cell)
            ? fixed_density_carrier_mass(flux,c,accepted*volume,1/dt)/volume : accepted;
        if(!std::isfinite(accepted) || accepted<=0 || !std::isfinite(carrier) || carrier<=0)
          invalid_input=1;
        transport_carrier_density_[carrier_cell]=carrier;
      }
    if(MPI_Allreduce(MPI_IN_PLACE,&invalid_input,1,MPI_UNSIGNED,MPI_MAX,communicator)!=MPI_SUCCESS)
      return {StatusCode::mpi_failure,10215};
    if(invalid_input)return numerical();
    if(dyn711()) {
      std::size_t i{};
      for(int z=0;z<cells_.z;++z)for(int y=0;y<cells_.y;++y)for(int x=0;x<cells_.x;++x,++i) {
        if(!active(i))continue;
        long double all{},reactive{};
        for(std::size_t q=0;q<ns_;++q) {
          long double mean{};
          for(std::size_t f=0;f<spec_.fields;++f)
            mean+=accepted.data[f].unchecked({x,y,z},q)/static_cast<long double>(spec_.fields);
          const long double n=mean/gas.gas_identity().molecular_weights_kg_per_kmol[q];
          all+=n;if(!noble_[q])reactive+=n;
        }
        const double eta=static_cast<double>(reactive/all);
        if(!std::isfinite(eta) || eta<0 || eta>1)invalid_input=1;
        dyn_rates_[2*ns_*count_+i]=eta;
      }
      if(MPI_Allreduce(MPI_IN_PLACE,&invalid_input,1,MPI_UNSIGNED,MPI_MAX,communicator)!=MPI_SUCCESS)
        return {StatusCode::mpi_failure,10215};
      if(invalid_input)return numerical();
    }
    transport_density_authority_=rho;
    // One frozen global envelope per field/component for this attempt.
    // Signed maxima share the minimum reduction with the lower bounds.
    const auto size=tuple_.size();
    if(!deterministic_) {
    std::fill(noise_bounds_.begin(),noise_bounds_.end(),
              std::numeric_limits<double>::infinity());
    noise_bounds_.back()=0;
    std::size_t index{};
    for(int z=0;z<cells_.z;++z) for(int y=0;y<cells_.y;++y)
      for(int x=0;x<cells_.x;++x,++index) {
        if(!active(index)) continue;
        for(std::size_t f=0;f<spec_.fields;++f) for(std::size_t c=0;c<stride_;++c) {
          const double value=accepted.data[f].unchecked({x,y,z},c);
          const auto j=f*stride_+c;
          if(!std::isfinite(value)) noise_bounds_.back()=-1;
          noise_bounds_[j]=std::min(noise_bounds_[j],value);
          noise_bounds_[size+j]=std::min(noise_bounds_[size+j],-value);
        }
      }
    if(MPI_Allreduce(MPI_IN_PLACE,noise_bounds_.data(),int(noise_bounds_.size()),
                     MPI_DOUBLE,MPI_MIN,communicator)!=MPI_SUCCESS)
      return {StatusCode::mpi_failure,10215};
    if(noise_bounds_.back()<0) return numerical();
    for(std::size_t j=0;j<size;++j) {
      if(j%stride_<ns_) noise_bounds_[j]=std::max(0.,noise_bounds_[j]);
      noise_bounds_[size+j]=-noise_bounds_[size+j];
    }
    }
    const auto wiener=deterministic_ ? portable::Status::success : esf::detail::balanced_wiener(spec_.fields,dt,
        {spec_.seed,step,1,0,0,1},wiener_.data(),wiener_.size());
    if(wiener!=portable::Status::success) return invalid();
    auto scratch = scratch_view(rho, 1);
    KernelInvocation call{{}, {&scratch, 1}, {{0, 0, 0}, cells_}, 0, 0,
                          1,  flux.revision};
    Status status;
    if (!implicit_transport()) {
      status = cartesian_face_divergence(kernels, flux, call);
      if (!status) return status;
      std::copy(scratch_.begin(), scratch_.begin() + count_, mass_divergence_.begin());
    }
    ConstFieldView gamma = cache;
    gamma.components = 1;
    const auto mapping = gas.species_indices();
    for (std::size_t f = 0; f < spec_.fields; ++f) {
      const auto input = accepted.data[f];
      MixtureTransportFaces mixture;
      if (common_transport_ && !implicit_transport()) {
        for (std::size_t s = 0; s < mapping.size; ++s) {
          auto scalar = input;
          scalar.base += mapping.data[s] * scalar.component_stride;
          scalar.components = 1;
          mixture_species_[s] = scalar;
        }
        auto h = input;
        h.base += ns_ * h.component_stride;
        h.components = 1;
        status = prepare_mixture_faces(kernels, thermo,
            {mixture_species_.data(), mixture_species_.size()}, h, gamma,
            flux, generation, mixture);
        if (!status) return status;
      }
      for (std::uint8_t c = 0; c < stride_; ++c) {
        scratch = scratch_view(rho, 1);
        call.reads = {&input, 1};
        call.read_component_begin = c;
        call.required_face_flux_revision = flux.revision;
        auto scalar = input;
        scalar.base += c * scalar.component_stride;
        scalar.components = 1;
        if (!implicit_transport()) {
        status = common_transport_
            ? cartesian_mixture_transport(kernels, mixture, gamma, flux, call)
            : cartesian_convection(
                  kernels, c == ns_ ? enthalpy_scheme_ : species_scheme_, flux, call);
        if (status && immersed_) {
          IbmScalarTransport::Field field{IbmScalarTransport::Quantity::enthalpy,0};
          if (c == gas.dependent_index())
            field.quantity = IbmScalarTransport::Quantity::dependent_species;
          else if (c != ns_) {
            field.quantity = IbmScalarTransport::Quantity::independent_species;
            const auto found = std::find(mapping.data,mapping.data+mapping.size,c);
            if (found == mapping.data+mapping.size) return invalid();
            field.component = std::size_t(found-mapping.data);
          }
          status = common_transport_
              ? IbmScalarTransport::transport(*immersed_,field,scalar,gamma,flux,
                    {{0,0,0},cells_},scratch,mixture)
              : IbmScalarTransport::convection(*immersed_,field,
                    c == ns_ ? enthalpy_scheme_ : species_scheme_,scalar,flux,
                    {{0,0,0},cells_},scratch);
        }
        if (!status)
          return status;
        for (std::size_t i = 0; i < count_; ++i)
          rates_[slot(i, f, c)] = -scratch_[i];
        call.required_face_flux_revision = 0;
        if (!common_transport_)
          status = cartesian_diffusion(kernels, gamma, call);
        else
          std::fill_n(scratch_.begin(), count_, 0.0);
        if (status && immersed_ && !common_transport_)
          status = IbmScalarTransport::diffusion(*immersed_,scalar,gamma,
              {{0,0,0},cells_},scratch);
        if (status && c == ns_)
          status = apply_heat_flux_boundary(enthalpy_plan, kernels, scalar,
              gamma, {{0, 0, 0}, cells_}, scratch,
              immersed_ ? immersed_->cell_activity() : Span<const std::uint8_t>{});
        if (!status)
          return status;
        for (std::size_t i = 0; i < count_; ++i)
          rates_[slot(i, f, c)] += scratch_[i];
        }
        if(deterministic_)continue; // No Wiener forcing: no scalar noise gradients.
        call.required_face_flux_revision=0;
        scratch = scratch_view(rho, 3);
        status = cartesian_gradient(kernels, call);
        if (status && immersed_)
          // This native operator is the scalar homogeneous Neumann gradient;
          // it replaces each cut-link value using its sealed reconstruction.
          status = immersed_->correct_pressure_gradient(scalar, scratch);
        if (!status)
          return status;
        for (std::size_t i = 0; i < count_; ++i)
          for (std::size_t d = 0; d < 3; ++d)
            gradients_[3 * slot(i, f, c) + d] = scratch_[i + d * count_];
      }
    }
    for (int z = 0; z < cells_.z; ++z)
      for (int y = 0; y < cells_.y; ++y)
        for (int x = 0; x < cells_.x; ++x) {
          Int3 cell{x, y, z};
          const auto i = std::size_t(x) + std::size_t(cells_.x) *
                                              (y + std::size_t(cells_.y) * z);
          if (!active(i)) {
            for (std::size_t f = 0; f < spec_.fields; ++f)
              for (std::size_t c = 0; c < stride_; ++c)
                trial.data[f].unchecked(cell, c) =
                    accepted.data[f].unchecked(cell, c);
            for (std::size_t s = 0; s < sources.size; ++s)
              sources.data[s].unchecked(cell, 0) = 0;
            if (tcr_history.enabled() && !dynamic_tcr() && !tcr_history.stage_inactive(i, step))
              return numerical();
            continue;
          }
          const double density = rho.unchecked(cell, 0);
          if (!(density > 0) || !std::isfinite(density))
            return numerical();
          for (std::size_t f = 0; f < spec_.fields; ++f)
            for (std::size_t c = 0; c < stride_; ++c) {
              const double value = accepted.data[f].unchecked(cell, c);
              tuple_[f * stride_ + c] = value;
              // Specific transport uses the same committed mass flux, including
              // its continuity correction, rather than a second density solver.
              rates_[slot(i, f, c)] =
                  implicit_transport() ? 0. : (rates_[slot(i, f, c)] + value * mass_divergence_[i]) /
                  density;
            }
          const portable::Revision revision{step, generation, 1};
          if(!deterministic_ && noise_allowed(cell)) {
            for(std::size_t f=0;f<spec_.fields;++f) {
              const esf::detail::StochasticSourceRequest noise_request{
                  density,cache.unchecked(cell,2),cache.unchecked(cell,3),.7,
                  !implicit_transport() ? .7 : .5,dt,
                  wiener_[f],tuple_.data()+f*stride_,
                  gradients_.data()+3*slot(i,f,0),
                  noise_bounds_.data()+f*stride_,noise_bounds_.data()+size+f*stride_,stride_,
                  implicit_transport()};
              const auto result=esf::detail::stochastic_source(noise_request,noise_.data());
              if(result.status!=portable::Status::success) return numerical();
              for(std::size_t c=0;c<stride_;++c)
                rates_[slot(i,f,c)]+=implicit_transport() ? noise_[c] : noise_[c]/density;
            }
          }
          esf::detail::Request request;
          request.accepted = {revision, gas.chemistry_identity().fingerprint,
                              spec_.fields, ns_, tuple_.data()};
          request.expected_revision = revision;
          request.identity = &gas.chemistry_identity();
          request.dt_s = dt;
          esf::detail::IemSource mixing;
          // The existing c_z input maps to Cd=2/c_z; c_z=1 is GTMC Cd=2.
          // TCR control is applied once by Workspace::advance below.
          if (esf::detail::iem_source(cell_volume(kernels,cell),
                  cache.unchecked(cell,2),cache.unchecked(cell,3),
                  mixing_cd(),1,0,mixing)!=portable::Status::success ||
              !(mixing.implicit_sink_density>0)) return numerical();
          request.mixing_time_s = density/(2*mixing.implicit_sink_density);
          // The frozen, tuple-limited stochastic RHS is included above.
          request.turbulent_diffusivity_m2_s = 0;
          request.deterministic_rates = rates_.data() + slot(i, 0, 0);
          request.gradients = nullptr;
          request.random = {spec_.seed, step, 1, 0, 0, 1};
          if (tcr_history.enabled() && !dynamic_tcr()) {
            double sum = 0;
            for (std::size_t a = 0; a < mapping.size; ++a) {
              means_[mapping.data[a]] = mean_species.data[a].unchecked(cell, 0);
              sum += means_[mapping.data[a]];
            }
            means_[gas.dependent_index()] = 1 - sum;
            means_[ns_] = mean_h.unchecked(cell, 0);
            const double pressure = pressure_reference + pi.unchecked(cell, 0);
            auto& rates = field_rates_;
            double psr_rate{};
            status = progress_rate(gas, thermo, means_.data(), pressure,
                                   revision, psr_rate);
            for (std::size_t f = 0; f < spec_.fields && status; ++f)
              status = progress_rate(gas, thermo, tuple_.data() + f * stride_,
                                     pressure, revision, rates[f]);
            if (!status)
              return status;
            const auto &identity = gas.gas_identity();
            const auto mapped =
                tcr::detail::ideal_gas_reactant_mole_fraction(
                    {revision, revision, identity.composition_fingerprint,
                     identity.composition_fingerprint, means_.data(),
                     identity.molecular_weights_kg_per_kmol.data(), ns_,
                     reactants_.data(), reactants_.size(), rates.data(),
                     spec_.fields, psr_rate, spec_.tcr.weak_rate_threshold});
            const auto &history = tcr_history.accepted(i);
            tcr::detail::TrialRequest tcr_request;
            tcr_request.expected_revision = history.revision;
            tcr_request.mapping = mapped;
            tcr_request.mode = spec_.tcr.mode == TcrMode::shadow
                                   ? tcr::detail::Mode::shadow
                                   : tcr::detail::Mode::experimental;
            tcr_request.initialization_sign =
                history.initialized ? 0 : spec_.tcr.initialization_sign;
            if (gas.fold_provider() &&
                mapped.status == tcr::detail::Status::success) {
              const auto *provider = gas.fold_provider();
              const auto global_cell =
                  std::uint64_t(x + begin_.x) +
                  std::uint64_t(global_cells_.x) *
                      (std::uint64_t(y + begin_.y) +
                       std::uint64_t(global_cells_.y) * (z + begin_.z));
              const ProductTcrFoldQuery query{
                  global_cell,        history.revision,
                  revision,           history.initialized,
                  history.input.eta,  history.input.rate_ratio,
                  mapped.input.eta,   mapped.input.rate_ratio,
                  history.branch_sign};
              ProductTcrFoldEvidence evidence;
              if (provider->fingerprint() != gas.fold_identity())
                return invalid();
              status = provider->query(query, evidence);
              if (!status)
                return status;
              if (provider->fingerprint() != gas.fold_identity())
                return invalid();
              if (evidence.supplied) {
                if (evidence.source_identity != gas.fold_identity() ||
                    evidence.global_cell != global_cell ||
                    evidence.history_revision != history.revision ||
                    evidence.input_revision != revision)
                  return invalid();
                tcr_request.fold = {true,
                                    history.revision,
                                    {evidence.eta, evidence.rate_ratio},
                                    evidence.departure_sign};
              }
            }
            const auto candidate = tcr::detail::prepare(history, tcr_request);
            if (!candidate.available)
              return {StatusCode::numerical_failure,
                      10220U + static_cast<std::uint32_t>(candidate.status)};
            if (!tcr_history.stage(i, candidate, step))
              return numerical();
            request.tcr_control = candidate.mixer_control;
          }
          if (implicit_transport()) {
            for (std::size_t f=0;f<spec_.fields;++f) for (std::size_t c=0;c<stride_;++c)
              trial.data[f].unchecked(cell,c)=tuple_[f*stride_+c];
            continue;
          }
          auto moved = workspace_->advance(request);
          if (moved.status != portable::Status::success)
            return numerical();
          for (std::size_t f = 0; f < spec_.fields; ++f) {
            portable::GasSample sample;
            status = query(gas, thermo, moved.candidate.values + f * stride_,
                           pressure_reference + pi.unchecked(cell, 0), revision, sample);
            if (!status)
              return status;
            reactor_density_[i * spec_.fields + f] = sample.density_kg_per_m3;
            reactor_samples_[i*spec_.fields+f]=sample;
            for (std::size_t c = 0; c < stride_; ++c)
              trial.data[f].unchecked(cell, c) = moved.candidate.values[f * stride_ + c];
          }
        }
    transport_revision_ = {step, generation, 1};
    transport_time_ = time;
    transport_dt_ = dt;
    transport_ready_ = !implicit_transport();
    transport_pending_ = implicit_transport();
    return {};
  }
  Status finish_implicit_transport(const CartesianKernelPlan& kernels, ConstFieldView cache,
      const ProductReactionSources& gas,
      const ThermodynamicsPlan& thermo, Span<const FieldView> trial,
      ConstFieldView pi,double pressure,double time,double dt,
      std::uint64_t step,RevisionToken generation) noexcept {
    if (!implicit_transport() || !transport_pending_ || transport_ready_ || trial.size!=spec_.fields ||
        transport_revision_!=portable::Revision{step,generation,1} ||
        transport_time_!=time || transport_dt_!=dt) return invalid();
    transport_pending_=false;
    std::size_t i{};
    for(int z=0;z<cells_.z;++z) for(int y=0;y<cells_.y;++y) for(int x=0;x<cells_.x;++x,++i) {
      if(!active(i))continue;
      const Int3 cell{x,y,z};
      for(std::size_t f=0;f<spec_.fields;++f) {
        double sum=0;
        for(std::size_t c=0;c<stride_;++c) {
          const double q=trial.data[f].unchecked(cell,c);
          if(!std::isfinite(q) || (c<ns_ && (q<0 || q>1))) return numerical();
          tuple_[c]=q;if(c<ns_)sum+=q;
        }
        if(std::abs(sum-1)>2e-12)return numerical();
        portable::GasSample sample;
        const auto status=query(gas,thermo,tuple_.data(),pressure+pi.unchecked(cell,0),
            transport_revision_,sample,deterministic_);
        if(!status)return status;
        if(deterministic_) {
          double diffusion=0.,consumed=0.,consumption=0.,mass=0.,magnitude=0.;
          for(std::size_t q=0;q<ns_;++q) {
            if(!std::isfinite(query_rates_[q]) || !std::isfinite(diffusion_[q]) || diffusion_[q]<0)return numerical();
            mass+=query_rates_[q];magnitude+=std::abs(query_rates_[q]);
            diffusion+=tuple_[q]*diffusion_[q];
            if(query_rates_[q]<0) {consumed+=sample.density_kg_per_m3*tuple_[q];consumption-=query_rates_[q];}
          }
          if(std::abs(mass)>1e-12+1e-10*magnitude)return numerical();
          const auto& identity=gas.gas_identity();
          for(std::size_t e=0;e<identity.element_names.size();++e) {
            double residual=0.,scale=0.;
            for(std::size_t q=0;q<ns_;++q) {
              const double value=query_rates_[q]*identity.element_counts[q*identity.element_names.size()+e]/
                  identity.molecular_weights_kg_per_kmol[q];
              residual+=value;scale+=std::abs(value);
            }
            if(std::abs(residual)>1e-12+1e-10*scale)return numerical();
          }
          // A chemically inactive tuple has no interval increment. For an
          // active tuple evaluate kappa at the post-transport PH state.
          pasr_fraction_[i]=0.;
          if(consumption>0) {
            const auto fraction=combustion::evaluate_pasr_reacting_fraction(
                {std::cbrt(cell_volume(kernels,cell)),diffusion,
                 cache.unchecked(cell,3)/sample.density_kg_per_m3,sc_t_,c_z_},consumed/consumption);
            if(fraction.status!=combustion::PasrReactingFractionStatus::success)return numerical();
            pasr_fraction_[i]=fraction.kappa;
          }
        }
        reactor_density_[i*spec_.fields+f]=sample.density_kg_per_m3;
        reactor_samples_[i*spec_.fields+f]=sample;
      }
    }
    transport_ready_=true;return {};
  }
  // Enter only after all ranks have accepted the complete spatial/mixing
  // phase. Thermodynamic queries and TCR preparation precede this boundary;
  // the interval provider then reads the assembled field state.
  Status react(MPI_Comm communicator,const ProductReactionSources &gas, const ThermodynamicsPlan& thermo,
               Span<FieldView> trial, FieldView auxiliary,
               ConstFieldView carrier_density, ConstFieldView pi, double pressure_reference, double time,
               double dt, std::uint64_t step, RevisionToken generation,
               Span<FieldView> sources) noexcept {
    const portable::Revision revision{step, generation, 1};
    const bool ready = transport_ready_;
    transport_ready_ = false;
    correction_seed_ready_ = false;
    const bool invalid_state = !ready || transport_revision_ != revision || time != transport_time_ ||
        dt != transport_dt_ || trial.size != spec_.fields || sources.size != ns_ - 1 ||
        auxiliary.components!=stride_ ||
        carrier_density.base!=transport_density_authority_.base ||
        carrier_density.field!=transport_density_authority_.field ||
        carrier_density.revision!=transport_density_authority_.revision ||
        carrier_density.storage_identity!=transport_density_authority_.storage_identity ||
        carrier_density.revision_domain!=transport_density_authority_.revision_domain;
    int invalid_local=invalid_state,invalid_global=0;
    if(MPI_Allreduce(&invalid_local,&invalid_global,1,MPI_INT,MPI_MAX,communicator)!=MPI_SUCCESS || invalid_global)return invalid();
    int batch_bad=0;
    try {
      if(!chemistry_batch_)chemistry_batch_=std::make_unique<ChemistryBatch>(*gas.gas_advance(),chemistry_budget_);
      auto& batch=*chemistry_batch_;
      batch.reset(ns_,revision,time,dt,count_*(spec_.fields+std::size_t(dynamic_tcr())));
      std::size_t index=0;
      for(int z=0;z<cells_.z;++z)for(int y=0;y<cells_.y;++y)for(int x=0;x<cells_.x;++x,++index) {
        if(!active(index))continue;
        const Int3 cell{x,y,z};
        const double pressure=thermo.eos_pressure(pressure_reference+pi.unchecked(cell,0));
        const auto add=[&](const double* row,const portable::GasSample* cached=nullptr) {
          portable::GasSample sample;
          Status status;
          if(cached)sample=*cached;else status=query(gas,thermo,row,pressure,revision,sample);
          if(!status){batch_bad=1;return;}
          // A zero PaSR fraction gives the unreacted state exactly. Its
          // post-transport PH sample is already available for the ledger.
          const bool in_range=gas.allows_temperature(sample.temperature_k,chemistry_screen_);
          const bool hot = in_range && (deterministic_ ? pasr_fraction_[index]>0.0 :
                                        !chemistry_screen_ || fuels_.active(row));
          batch.add(pressure,row[ns_],row,hot,&sample,!in_range);
        };
        std::array<double,UINT8_MAX> row{},raw{};
        for(std::size_t f=0;f<spec_.fields;++f) {
          for(std::size_t q=0;q<stride_;++q)row[q]=trial.data[f].unchecked(cell,q);
          add(row.data(),&reactor_samples_[index*spec_.fields+f]);
        }
        if(dynamic_tcr()) {
          if(dyn711()) {
            for(std::size_t q=0;q<stride_;++q) {
              long double mean=0.;
              for(std::size_t f=0;f<spec_.fields;++f)mean+=trial.data[f].unchecked(cell,q)/static_cast<long double>(spec_.fields);
              row[q]=static_cast<double>(mean);
            }
          } else {
            for(std::size_t q=0;q<stride_;++q)raw[q]=auxiliary.unchecked(cell,q);
            const auto coords=esf::detail::auxiliary_eos_coordinates(
                {revision,gas.chemistry_identity().fingerprint,1,ns_,raw.data()},revision,row.data(),ns_);
            if(coords.status!=portable::Status::success)batch_bad=1;
            row[ns_]=coords.query_enthalpy_j_per_kg;
          }
          add(row.data());
        }
      }
    } catch(...) {batch_bad=1;}
    int global_bad=0;
    if(MPI_Allreduce(&batch_bad,&global_bad,1,MPI_INT,MPI_MAX,communicator)!=MPI_SUCCESS || global_bad)return numerical();
    auto& batch=*chemistry_batch_;
    const auto batch_status=batch.execute(communicator);
    if(!batch_status)return batch_status;
    const auto mapping = gas.species_indices();
    std::size_t i = 0;
    for (int z = 0; z < cells_.z; ++z)
      for (int y = 0; y < cells_.y; ++y)
        for (int x = 0; x < cells_.x; ++x, ++i) {
          const Int3 cell{x, y, z};
          if (!active(i)) {
            for (std::size_t s = 0; s < sources.size; ++s)
              sources.data[s].unchecked(cell, 0) = 0;
            continue;
          }
          auto& pressures = field_pressures_;
          for (std::size_t f = 0; f < spec_.fields; ++f) {
            pressures[f] = thermo.eos_pressure(pressure_reference + pi.unchecked(cell, 0));
            for (std::size_t c = 0; c < stride_; ++c)
              tuple_[f * stride_ + c] = trial.data[f].unchecked(cell, c);
          }
          const esf::detail::View transported{revision,
              gas.chemistry_identity().fingerprint, spec_.fields, ns_, tuple_.data()};
          const esf::detail::ReactionRequest reaction{transported, revision,
              &gas.chemistry_identity(), &gas.gas_identity(), pressures.data(),
              reactor_density_.data() + i * spec_.fields, time, dt,
              esf::detail::ReactionIntervals::full,true};
          const auto reacted = workspace_->react(reaction, batch);
          const double rho=transport_carrier_density_[i];
          if (reacted.status != portable::Status::success || !(rho>0) || !std::isfinite(rho) ||
              !reacted.mean_integrated_mass_fraction_delta)
            return numerical();
          std::array<double,UINT8_MAX> chemical_delta{},remix_y{};
          for(std::size_t q=0;q<ns_;++q)chemical_delta[q]=reacted.mean_integrated_mass_fraction_delta[q];
          bool remixed=false;double remix_h{};
          if(deterministic_) {
            remixed=true;remix_h=tuple_[ns_];
            const double kappa=pasr_fraction_[i];
            for(std::size_t q=0;q<ns_;++q) {
              // Form a convex combination directly: subtract/add cancellation
              // at kappa=1 must not create a negative depleted trace species.
              remix_y[q]=(1-kappa)*tuple_[q]+kappa*reacted.candidate.values[q];
              chemical_delta[q]=remix_y[q]-tuple_[q];
            }
          }
          if(dynamic_tcr()) {
            std::array<double,UINT8_MAX> raw{},normalized{},final_y{},delta{};
            for(std::size_t c=0;c<stride_;++c)raw[c]=auxiliary.unchecked(cell,c);
            double positive_weight=1;
            if(dyn711()) {
              // A well-mixed reference reactor starts at the physical ensemble
              // mean. Its one PH interval preserves the same mean enthalpy
              // that a conservative collapse will carry into every field.
              for(std::size_t q=0;q<stride_;++q) {
                long double mean{};
                for(std::size_t f=0;f<spec_.fields;++f)mean+=tuple_[f*stride_+q]/static_cast<long double>(spec_.fields);
                normalized[q]=static_cast<double>(mean);
              }
            } else {
              const auto coordinates=esf::detail::auxiliary_eos_coordinates(
                  {revision,gas.chemistry_identity().fingerprint,1,ns_,raw.data()},
                  revision,normalized.data(),ns_);
              if(coordinates.status!=portable::Status::success)return {StatusCode::numerical_failure,10238};
              normalized[ns_]=coordinates.query_enthalpy_j_per_kg;
              positive_weight=coordinates.positive_weight_sum;
            }
            portable::GasSample psr;
            auto s=query(gas,thermo,normalized.data(),pressures[0],revision,psr);
            if(!s)return s;
            const portable::GasQuery input{revision,gas.gas_identity().composition_fingerprint,
                portable::GasStateCoordinates::pressure_enthalpy,pressures[0],
                normalized[ns_],psr.temperature_k,normalized.data(),ns_};
            portable::GasAdvanceOutput output{{},final_y.data(),delta.data(),ns_};
            const auto advanced=batch.advance_gas({input,time,dt},output);
            if(advanced!=portable::Status::success ||
                output.final_mass_fractions!=final_y.data() ||
                output.integrated_species_density_delta_kg_per_m3!=delta.data() ||
                output.capacity!=ns_ || output.completed_duration_s!=dt ||
                output.final_sample.revision!=revision ||
                output.final_sample.composition_fingerprint!=input.composition_fingerprint ||
                !std::isfinite(output.final_sample.enthalpy_j_per_kg) ||
                std::abs(output.final_sample.enthalpy_j_per_kg-input.enthalpy_j_per_kg)>
                    1e-8*std::max(1.,std::abs(input.enthalpy_j_per_kg)) ||
                !std::isfinite(output.final_sample.pressure_pa) ||
                std::abs(output.final_sample.pressure_pa-input.pressure_pa)>
                    32*std::numeric_limits<double>::epsilon()*input.pressure_pa)
              return {StatusCode::numerical_failure,10239};
            double sum{};
            if(dyn711()) {
              const long double eta=dyn_rates_[2*ns_*count_+i];
              const long double pdf_heat=reacted.ensemble_heat_release_j_per_m3;
              const long double psr_heat=output.integrated_heat_release_j_per_m3;
              if(!std::isfinite(pdf_heat) || !std::isfinite(psr_heat))return numerical();
              const long double limit=eta>0 && eta<1 ? 1/(4*eta*(1-eta))+.3L :
                  std::numeric_limits<long double>::infinity();
              // Both heat releases belong to the same single interval. Source
              // heat rates use the same ratio after dividing both by dt.
              remixed=spec_.tcr.mode!=TcrMode::shadow && (pdf_heat*psr_heat<=0 ||
                  std::abs(pdf_heat/(psr_heat+1e-27L*dt))>limit);
              if(remixed) {
                remix_h=normalized[ns_];
                for(std::size_t q=0;q<ns_;++q) {
                  remix_y[q]=final_y[q];chemical_delta[q]=final_y[q]-normalized[q];
                }
              }
            }
            auto *history=dyn711() ? nullptr : tcr_history.dynamic()->candidate(i);
            for(std::size_t q=0;q<ns_;++q) {
              if(!std::isfinite(final_y[q]) || final_y[q]<0 || final_y[q]>1)return numerical();
              sum+=final_y[q];
              // Source rates are specific mole-number rates. Convert both
              // intervals by the same species molecular weight and time.
              const double mw=gas.gas_identity().molecular_weights_kg_per_kmol[q];
              // A zero stoichiometric row has no chemical control rate.
              // Dependent-species closure roundoff remains in the physical
              // increment ledger, rather than selecting a spurious TCR branch.
              const bool invariant=gas.gas_query()->chemically_invariant(q);
              const double pdf=invariant ? 0. : chemical_delta[q]/(dt*mw);
              const double rate=invariant ? 0. : positive_weight*(final_y[q]-normalized[q])/(dt*mw);
              if(dyn711()) {
                if(!std::isfinite(pdf) || !std::isfinite(rate))return numerical();
                dyn_rates_[q*count_+i]=pdf;dyn_rates_[(ns_+q)*count_+i]=rate;
                continue;
              }
              const auto control=tcr::detail::cdphyso_species_control(.3,pdf,rate,spec_.tcr.weak_rate_threshold);
              if(!control.available)return {StatusCode::numerical_failure,10240};
              history[5*q]=pdf;history[5*q+1]=rate;history[5*q+2]=control.selected;
              history[5*q+3]=control.effective;history[5*q+4]=unsigned(control.state);
            }
            if(std::abs(sum-1)>2e-12)return numerical();
          }
          for (std::size_t s = 0; s < mapping.size; ++s)
            sources.data[s].unchecked(cell, 0) =
                rho * chemical_delta[mapping.data[s]] / dt;
          std::array<double,UINT8_MAX> auxiliary_row{};
          for(std::size_t s=0;s<ns_;++s)
            auxiliary_row[s]=auxiliary.unchecked(cell,s)+chemical_delta[s];
          long double delta_h=0;
          for(std::size_t f=0;f<spec_.fields;++f)
            delta_h+=(static_cast<long double>(remixed ? remix_h : reacted.candidate.values[f*stride_+ns_])-tuple_[f*stride_+ns_])/spec_.fields;
          auxiliary_row[ns_]=auxiliary.unchecked(cell,ns_)+static_cast<double>(delta_h);
          // The first flow closure requests this same post-reactor tuple.
          // Retain its checked PH/Y result in the existing exact-key cache.
          const auto auxiliary_status=query_auxiliary(gas,thermo,auxiliary_row.data(),
              pressure_reference+pi.unchecked(cell,0),revision,nullptr,nullptr,
              deterministic_ ? count_*spec_.fields+i : SIZE_MAX);
          if(!auxiliary_status)return auxiliary_status;
          for(std::size_t c=0;c<stride_;++c)auxiliary.unchecked(cell,c)=auxiliary_row[c];
          for (std::size_t f = 0; f < spec_.fields; ++f)
            for (std::size_t c = 0; c < stride_; ++c)
              trial.data[f].unchecked(cell, c) = remixed ? (c==ns_ ? remix_h : remix_y[c]) :
                  reacted.candidate.values[f * stride_ + c];
        }
    // Spatial gradients have completed their only use in this proposal.
    // Reuse their owned payload for immutable post-reactor tuples, in native
    // component-major field layout. Outer pressure corrections can restart
    // from these exact tuples without advancing chemistry or recentering Y.
    if (implicit_transport()) {
      std::size_t cell_index{};
      for (int z=0;z<cells_.z;++z) for (int y=0;y<cells_.y;++y)
        for (int x=0;x<cells_.x;++x,++cell_index) {
          const Int3 cell{x,y,z};
          for (std::size_t f=0;f<=spec_.fields;++f)
            for (std::size_t c=0;c<stride_;++c)
              gradients_[(f*stride_+c)*count_+cell_index]=f==spec_.fields
                  ? auxiliary.unchecked(cell,c) : trial.data[f].unchecked(cell,c);
        }
      correction_seed_ready_=true;
    }
    return dynamic_tcr() ? Status{} : tcr_history.seal();
  }
  // Random fields occupy [0,fields); the independent signed auxiliary tuple
  // occupies fields. Views are valid through this proposal's correction
  // phase; every subsequent prepare/react invalidates the phase identity.
  Status correction_seed(std::size_t field, FieldId semantic,
      portable::Revision revision, ConstFieldView& out) const noexcept {
    if (!implicit_transport() || !correction_seed_ready_ || field>spec_.fields ||
        revision!=transport_revision_) return invalid();
    ConstFieldView view;
    view.base=gradients_.data()+field*stride_*count_;
    view.interior=cells_;view.components=static_cast<std::uint8_t>(stride_);
    view.stride_y=cells_.x;view.stride_z=std::size_t(cells_.x)*cells_.y;
    view.component_stride=count_;view.field=semantic;view.revision=revision.input_revision;
    view.storage_identity=reinterpret_cast<StorageIdentity>(gradients_.data());
    view.revision_domain=reinterpret_cast<RevisionDomainIdentity>(this);
    out=view;
    return {};
  }
  // Restart images store an AoS tuple. Reuse the same raw field0 closure
  // used by the live pressure corrector without constructing a strided view.
  Status auxiliary_pressure(Span<const double> row, double pressure,
      const ProductReactionSources& gas, const ThermodynamicsPlan& thermo,
      portable::Revision revision, esf::detail::AuxiliaryPressureState& out) noexcept {
    if (!std::isfinite(pressure)) return invalid();
    pressure=thermo.eos_pressure(pressure);
    if (!implicit_transport() || gas.fingerprint()!=gas_fingerprint_ ||
        !row.data || row.size!=stride_ || revision.algorithm_version!=1 ||
        revision.input_revision==0 || !(pressure>0) || !std::isfinite(pressure))
      return invalid();
    return query_auxiliary(gas,thermo,row.data,pressure,revision,&out);
  }
  struct DualState {
    // Physical temperature/material EOS remains explicitly distinct from
    // the density and tangents selected by pressure coupling.
    ThermoState physical{};
    esf::detail::AuxiliaryPressureState pressure{};
    double statistical_density{};
    double physical_enthalpy{};
    double auxiliary_enthalpy{};
    double auxiliary_temperature{};
    double enthalpy_increment{};
  };
  // The field/auxiliary tuples are the same frozen flux-correction anchor.
  // A common pressure-work increment shifts every h_f and h0 by delta_h;
  // their compositions and enthalpy offsets remain independent. Derivatives
  // in pressure are therefore also derivatives with respect to physical h.
  // This read-only closure also serves accepted/restarted states. The caller
  // supplies their revision; proposal-seed access has its separate lifetime
  // checks. Evaluate into scratch first: an EOS failure preserves outputs.
  // A density root first needs only field zero's pressure derivative.
  // Use its ordinary normalization, revision, EOS and cache slot. All
  // physical fields are still validated at the resulting pressure.
  Status evaluate_pressure_field(Int3 cell, ConstFieldView auxiliary, double pressure,
      double delta_h, const ProductReactionSources& gas, const ThermodynamicsPlan& thermo,
      portable::Revision revision, double& psi) noexcept {
    if (!implicit_transport() || gas.fingerprint()!=gas_fingerprint_ ||
        revision.algorithm_version!=1 || revision.input_revision==0 ||
        !std::isfinite(pressure) || pressure<=0 || !std::isfinite(delta_h) ||
        cell.x<0 || cell.x>=cells_.x || cell.y<0 || cell.y>=cells_.y ||
        cell.z<0 || cell.z>=cells_.z || !valid_cell_view(auxiliary,cells_,0,stride_,0))
      return invalid();
    std::array<double,UINT8_MAX> row;
    for (std::size_t j=0; j<stride_; ++j)
      row[j]=auxiliary.unchecked(cell,j)+(j==ns_ ? delta_h : 0.);
    esf::detail::AuxiliaryPressureState state;
    const auto index=(std::size_t(cell.z)*cells_.y+cell.y)*cells_.x+cell.x;
    auto status=query_auxiliary(gas,thermo,row.data(),pressure,revision,&state,
                                nullptr,count_*spec_.fields+index);
    if (status) psi=state.density_pressure_derivative;
    return status;
  }
  Status evaluate_dual_state_cell(Int3 cell, Span<const FieldView> fields,
      ConstFieldView auxiliary, double pressure, double delta_h, Real3 velocity,
      const ProductReactionSources& gas, const ThermodynamicsPlan& thermo,
      portable::Revision revision, Span<double> physical_mean, DualState& out,
      bool pressure_trial=false) noexcept {
    if (!std::isfinite(pressure)) return invalid();
    pressure=thermo.eos_pressure(pressure);
    if (!implicit_transport() || gas.fingerprint()!=gas_fingerprint_ ||
        revision.algorithm_version!=1 || revision.input_revision==0 ||
        fields.size!=spec_.fields || !fields.data || physical_mean.size!=stride_ ||
        !physical_mean.data || !std::isfinite(pressure) || !(pressure>0) ||
        !std::isfinite(delta_h) || cell.x<0 || cell.x>=cells_.x ||
        cell.y<0 || cell.y>=cells_.y || cell.z<0 || cell.z>=cells_.z ||
        !valid_cell_view(auxiliary,cells_,0,stride_,0)) return invalid();
    for (std::size_t f=0;f<fields.size;++f)
      if (!valid_cell_view(as_const(fields.data[f]),cells_,0,stride_,0)) return invalid();
    if (field_view_overlaps_storage(auxiliary,physical_mean.data,stride_)) return invalid();
    for (std::size_t f=0;f<fields.size;++f)
      if (field_view_overlaps_storage(fields.data[f],physical_mean.data,stride_)) return invalid();
    std::array<double,UINT8_MAX> raw_auxiliary;
    auto& densities = field_densities_;
    for (std::size_t c=0;c<stride_;++c)
      raw_auxiliary[c]=auxiliary.unchecked(cell,c)+(c==ns_ ? delta_h : 0.);
    esf::detail::AuxiliaryPressureState pressure_state;
    double auxiliary_temperature{};
    const auto cell_index=(std::size_t(cell.z)*cells_.y+cell.y)*cells_.x+cell.x;
    auto status=query_auxiliary(gas,thermo,raw_auxiliary.data(),pressure,revision,
                                &pressure_state,&auxiliary_temperature,count_*spec_.fields+cell_index);
    if (!status) return status;
    ThermoState physical_native;
    for (std::size_t f=0;f<fields.size;++f) {
      for (std::size_t c=0;c<stride_;++c)
        tuple_[f*stride_+c]=fields.data[f].unchecked(cell,c)+(c==ns_ ? delta_h : 0.);
      portable::GasSample sample;
      status=query(gas,thermo,tuple_.data()+f*stride_,pressure,revision,sample,false,cell_index*spec_.fields+f,
                   deterministic_ ? &physical_native : nullptr,
                   pressure_trial && native_trial_ ? auxiliary_temperature : 0.);
      if (!status) return status;
      densities[f]=sample.density_kg_per_m3;
    }
    const auto moments=esf::detail::dual_state_moments(
        {{revision,gas.chemistry_identity().fingerprint,spec_.fields,ns_,tuple_.data()},
         {revision,gas.chemistry_identity().fingerprint,1,ns_,raw_auxiliary.data()},
         revision,densities.data(),pressure_state.density_kg_per_m3},
        {means_.data(),noise_.data(),stride_});
    if (moments.status!=portable::Status::success) return numerical();
    const auto mapping=gas.species_indices();
    for (std::size_t c=0;c<mapping.size;++c) independent_[c]=means_[mapping.data[c]];
    DualState candidate;
    if(deterministic_ && std::equal(means_.begin(),means_.end(),tuple_.begin())) {
      // The physical mean is this exact single tuple. Reuse the native EOS
      // already checked against the gas provider for the same PH/Y request;
      // velocity changes only Mach. Never substitute native values for the
      // gas-provider sample used by the auxiliary/statistical closure.
      candidate.physical=physical_native;
      const double speed_squared=velocity.x*velocity.x+velocity.y*velocity.y+velocity.z*velocity.z;
      candidate.physical.mach=std::sqrt(speed_squared)/physical_native.sound_speed;
      if(!std::isfinite(velocity.x) || !std::isfinite(velocity.y) || !std::isfinite(velocity.z) ||
          !std::isfinite(candidate.physical.mach))return numerical();
    } else status=thermo.evaluate(pressure,means_[ns_],{independent_.data(),independent_.size()},
                                  velocity,candidate.physical);
    if (!status) return status;
    candidate.pressure=pressure_state;
    // The two intermediate pressure refreshes consume only the physical
    // mean and auxiliary pressure closure. Do not expose a trial statistic.
    if (!pressure_trial) candidate.statistical_density=moments.statistical_density_kg_per_m3;
    candidate.physical_enthalpy=means_[ns_];
    candidate.auxiliary_enthalpy=raw_auxiliary[ns_];
    candidate.auxiliary_temperature=auxiliary_temperature;
    candidate.enthalpy_increment=delta_h;
    for (std::size_t c=0;c<stride_;++c)physical_mean.data[c]=means_[c];
    out=candidate;
    return {};
  }
  // Finalize one uncommitted cell after its pressure/energy correction.
  // Y is published solely from the random fields. A common h increment
  // preserves their spread and the independent field0 enthalpy offset.
  // Callers retain the immutable proposal seed for any outer-loop replay.
  Status publish_dual_state_cell(Int3 cell, Span<FieldView> fields,
      FieldView auxiliary, FieldView physical_mean, double pressure,
      double delta_h, Real3 velocity, const ProductReactionSources& gas,
      const ThermodynamicsPlan& thermo, portable::Revision revision,
      DualState& out) noexcept {
    if (!correction_seed_ready_ || revision!=transport_revision_ ||
        !valid_cell_view(as_const(physical_mean),cells_,0,stride_,0) ||
        !valid_cell_view(as_const(auxiliary),cells_,0,stride_,0) ||
        fields.size!=spec_.fields || !fields.data ||
        field_views_overlap(physical_mean,auxiliary)) return invalid();
    for (std::size_t f=0;f<fields.size;++f) {
      if (!valid_cell_view(as_const(fields.data[f]),cells_,0,stride_,0) ||
          field_views_overlap(fields.data[f],physical_mean) ||
          field_views_overlap(fields.data[f],auxiliary)) return invalid();
      for (std::size_t g=0;g<f;++g)
        if (field_views_overlap(fields.data[f],fields.data[g])) return invalid();
    }
    std::array<double,UINT8_MAX> mean;
    DualState candidate;
    auto status=evaluate_dual_state_cell(cell,{fields.data,fields.size},as_const(auxiliary),
        pressure,delta_h,velocity,gas,thermo,revision,{mean.data(),stride_},candidate);
    if (!status) return status;
    for (std::size_t f=0;f<fields.size;++f)fields.data[f].unchecked(cell,ns_)+=delta_h;
    auxiliary.unchecked(cell,ns_)+=delta_h;
    for (std::size_t c=0;c<stride_;++c)physical_mean.unchecked(cell,c)=mean[c];
    out=candidate;
    return {};
  }
  // Only collect statistics during a complete outer solve. Endpoint audits
  // and chemistry have different query populations and are excluded here.
  void begin_ph_report() noexcept {
    ph_ = {};
    ph_.active = true;
  }
  Status end_ph_report(MPI_Comm comm, int rank, unsigned outer,
                       double before_h, double after_h) noexcept {
    ph_.active = false;
    int size{};
    const unsigned long long counts[]{ph_.calls, ph_.iterations, ph_.fallbacks, ph_.trial_densities};
    unsigned long long total[4]{};
    const double times[]{before_h, after_h};
    double sum[2]{};
    const double peaks[]{before_h, after_h, ph_.max_delta_k};
    double peak[3]{};
    if (MPI_Comm_size(comm, &size) != MPI_SUCCESS ||
        MPI_Reduce(counts, total, 4, MPI_UNSIGNED_LONG_LONG, MPI_SUM, 0, comm) != MPI_SUCCESS ||
        MPI_Reduce(times, sum, 2, MPI_DOUBLE, MPI_SUM, 0, comm) != MPI_SUCCESS ||
        MPI_Reduce(peaks, peak, 3, MPI_DOUBLE, MPI_MAX, 0, comm) != MPI_SUCCESS)
      return {StatusCode::mpi_failure, 10237};
    if (!rank)
      std::fprintf(stdout, "esf_ph_outer outer=%u hinted=%llu iterations=%llu "
          "fallbacks=%llu max_delta_K=%.17g pre_mean_s=%.9g pre_max_s=%.9g "
          "post_mean_s=%.9g post_max_s=%.9g trial_densities=%llu\n", outer, total[0], total[1],
          total[2], peak[2], sum[0] / size, peak[0], sum[1] / size, peak[1], total[3]);
    return {};
  }
  Status report_queries(MPI_Comm communicator) noexcept {
    unsigned long long local[3]{query_calls_,query_hits_,pressure_reuses_},global[3]{};
    if (MPI_Reduce(local,global,3,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,communicator)!=MPI_SUCCESS)
      return {StatusCode::mpi_failure,10237};
    int rank{};
    if (MPI_Comm_rank(communicator,&rank)!=MPI_SUCCESS) return {StatusCode::mpi_failure,10237};
    if(rank==0)std::fprintf(stdout,"thermo_queries calls=%llu cache_hits=%llu state=physical_and_auxiliary native_eos=%d\n",global[0],global[1],int(native_eos_compatible_));
    if(rank==0 && thermal_reuse_)std::fprintf(stdout,"thermo_pressure_reuses calls=%llu\n",global[2]);
    if(rank==0 && iem_)
      std::fprintf(stdout,"mixing_model name=%s id=%u cd=%.17g fields=%u source_batches=%llu rank=0\n",
          comb::kIem.name, comb::kIem.id, iem_->cd, unsigned(spec_.fields),
          static_cast<unsigned long long>(mixing_batches_));
    pressure_reuses_=query_calls_=query_hits_=0;
    return {};
  }
  void discard() noexcept {
    transport_ready_=transport_pending_=correction_seed_ready_=false;
    tcr_history.discard();
  }
  void commit() noexcept {
    transport_ready_=transport_pending_=correction_seed_ready_=false;
    tcr_history.commit();
  }
  Status reconcile(Span<FieldView> fields, Span<const ConstFieldView> species,
                   ConstFieldView h, ConstFieldView pi, double pressure,
                   const ProductReactionSources &gas,
                   const ThermodynamicsPlan &thermo,
                   portable::Revision revision) noexcept {
    const auto mapping = gas.species_indices();
    for (int z = 0; z < cells_.z; ++z)
      for (int y = 0; y < cells_.y; ++y)
        for (int x = 0; x < cells_.x; ++x) {
          Int3 cell{x, y, z};
          const auto i = std::size_t(x) + std::size_t(cells_.x) *
                                              (y + std::size_t(cells_.y) * z);
          if (!active(i))
            continue;
          double sum = 0;
          for (std::size_t s = 0; s < mapping.size; ++s) {
            const double target = species.data[s].unchecked(cell, 0);
            sum += target;
            means_[mapping.data[s]] = target;
          }
          means_[gas.dependent_index()] = 1 - sum;
          means_[ns_] = h.unchecked(cell, 0);
          for(std::size_t f=0;f<spec_.fields;++f)
            for(std::size_t c=0;c<stride_;++c)
              tuple_[f*stride_+c]=fields.data[f].unchecked(cell,c);
          const auto centered=workspace_->recenter(
              {revision,gas.chemistry_identity().fingerprint,spec_.fields,ns_,tuple_.data()},
              means_.data());
          if(centered.status!=portable::Status::success) return numerical();
          for (std::size_t f = 0; f < spec_.fields; ++f) {
            const auto *row = centered.candidate.values + f * stride_;
            portable::GasSample sample;
            auto status =
                query(gas, thermo, row, pressure + pi.unchecked(cell, 0),
                      revision, sample);
            if (!status)
              return status;
            for (std::size_t c = 0; c < stride_; ++c)
              fields.data[f].unchecked(cell, c) = row[c];
          }
        }
    return {};
  }

private:
  PlanFingerprint molecular_transport_identity_{};
  std::vector<double> molecular_transport_cache_;
  bool deterministic_{},restart_carrier_{};
  bool native_eos_compatible_{},thermal_reuse_{};
  bool pressure_sample_{},native_trial_{};
  struct ThermalEntry {
    PlanFingerprint plan{};
    double temperature{},cp{},psi{};
  };
  std::vector<ThermalEntry> thermal_entries_;
  std::uint64_t pressure_reuses_{};
  struct PhReport {
    bool active{};
    std::uint64_t calls{}, iterations{}, fallbacks{}, trial_densities{};
    double max_delta_k{};
  } ph_;
  std::vector<double> pasr_fraction_;
  bool noise_allowed(Int3 cell) const noexcept {
    const int position[]{cell.x+begin_.x,cell.y+begin_.y,cell.z+begin_.z};
    const int dimensions[]{global_cells_.x,global_cells_.y,global_cells_.z};
    for(unsigned a=0;a<3;++a)
      if((position[a]==0 && physical_boundary_[2*a]) ||
         (position[a]==dimensions[a]-1 && physical_boundary_[2*a+1])) return false;
    return true;
  }
  bool active(std::size_t cell) const noexcept {
    return !immersed_ || immersed_->cell_activity().data[cell] !=
                             static_cast<std::uint8_t>(RegionFlag::solid);
  }
  RemoteDonorExchangePlan immersed_halo_;
  const IbmEquationInterfacePlan *immersed_{};
  std::uint64_t immersed_bytes_{};
  bool immersed_exchange_{};
  static Status invalid() noexcept { return {StatusCode::invalid_plan, 10215}; }
  static Status numerical() noexcept {
    return {StatusCode::numerical_failure, 10216};
  }
  std::size_t slot(std::size_t i, std::size_t f, std::size_t c) const noexcept {
    return (i * spec_.fields + f) * stride_ + c;
  }
  FieldView scratch_view(ConstFieldView authority,
                         std::uint8_t components) noexcept {
    return {scratch_.data(),
            cells_,
            {},
            components,
            std::size_t(cells_.x),
            std::size_t(cells_.x) * cells_.y,
            count_,
            0,
            authority.field,
            authority.revision,
            reinterpret_cast<std::uintptr_t>(scratch_.data()),
            authority.revision_domain};
  }
  Status query_auxiliary(const ProductReactionSources& gas,
      const ThermodynamicsPlan& thermo,const double* row,double pressure,
      portable::Revision revision, esf::detail::AuxiliaryPressureState* output=nullptr,
      double* temperature=nullptr,std::size_t cache_slot=SIZE_MAX) noexcept {
    std::array<double,UINT8_MAX> normalized;
    const auto coordinates=esf::detail::auxiliary_eos_coordinates(
        {revision,gas.chemistry_identity().fingerprint,1,ns_,row},revision,normalized.data(),ns_);
    if(coordinates.status!=portable::Status::success)return numerical();
    normalized[ns_]=coordinates.query_enthalpy_j_per_kg;
    portable::GasSample sample;
    const auto status=query(gas,thermo,normalized.data(),pressure,revision,sample,false,cache_slot);
    if(!status)return status;
    esf::detail::AuxiliaryPressureState pressure_state;
    if (esf::detail::auxiliary_pressure_state(coordinates,sample,revision,
        gas.gas_identity().composition_fingerprint,pressure_state)!=portable::Status::success)
      return numerical();
    if (output) *output=pressure_state;
    if (temperature) *temperature=sample.temperature_k;
    return {};
  }
  Status query(const ProductReactionSources &gas,
               const ThermodynamicsPlan &thermo, const double *row,
               double pressure, portable::Revision revision,
               portable::GasSample &sample,bool rates=false,std::size_t cache_slot=SIZE_MAX,
               ThermoState* native_state=nullptr,double trial_temperature=0.) noexcept {
    pressure=thermo.eos_pressure(pressure);
    ++query_calls_;
    double* key=cache_slot<query_samples_.size() && !rates ? query_keys_.data()+cache_slot*(ns_+2) : nullptr;
    if(key && deterministic_ && cache_slot<2*count_) {
      // Physical and auxiliary tuples often coincide for a single population.
      // Reuse only an exactly matching PH/Y request, including revision; retain
      // both EOS authorities when normalization makes their coordinates differ.
      const auto other=cache_slot<count_ ? cache_slot+count_ : cache_slot-count_;
      const auto& saved=query_samples_[other];
      const auto* previous=query_keys_.data()+other*(ns_+2);
      if(saved.density_kg_per_m3>0 && saved.revision==revision &&
          saved.composition_fingerprint==gas.gas_identity().composition_fingerprint &&
          previous[0]==pressure && std::equal(row,row+stride_,previous+1)) {
        ++query_hits_;sample=saved;if(native_state)*native_state=query_native_[other];return {};
      }
    }
    if(key) {
      const auto& saved=query_samples_[cache_slot];
      if(saved.density_kg_per_m3>0 && saved.revision==revision &&
          saved.composition_fingerprint==gas.gas_identity().composition_fingerprint &&
          key[0]==pressure && std::equal(row,row+stride_,key+1)) {
        ++query_hits_;sample=saved;if(native_state)*native_state=query_native_[cache_slot];return {};
      }
    }
    // A pressure-only miss may reuse the two independently checked
    // inversion results. Never extrapolate a density, scale a rate or
    // reuse a different field, caloric model, composition or enthalpy.
    if (key && thermal_reuse_ && !native_state && pressure>0 && std::isfinite(pressure)) {
      auto& saved=query_samples_[cache_slot];
      const auto& t=thermal_entries_[cache_slot];
      if (saved.density_kg_per_m3>0 && saved.revision==revision &&
          saved.composition_fingerprint==gas.gas_identity().composition_fingerprint &&
          t.plan && t.plan==thermo.fingerprint() &&
          std::memcmp(key+1,row,stride_*sizeof(double))==0 &&
          portable::same_gas_identity(gas.gas_identity(),gas.gas_query()->gas_identity())) {
        // Same operations as ThermodynamicsPlan::complete_pressure_state.
        const double rho=pressure*t.psi;
        const double chi=pressure*(-t.psi/(t.temperature*t.cp));
        portable::GasQuery q{revision,saved.composition_fingerprint,
            portable::GasStateCoordinates::pressure_temperature,pressure,
            row[ns_],saved.temperature_k,row,ns_};
        portable::GasQueryOutput result{
            {},diffusion_.data(),enthalpies_.data(),query_rates_.data(),ns_};
        const auto close=[](double a,double b) {
          return std::isfinite(a) && std::isfinite(b) &&
              std::abs(a-b)<=1e-8*std::max({1.,std::abs(a),std::abs(b)});
        };
        const auto& v=result.sample;
        // Ask the provider for the same PT state at the new pressure.
        // A pressure-only operation is optional. Both paths must reproduce
        // the accepted PH solution exactly before refreshing the cache.
        if (rho>0 && std::isfinite(rho) && chi<0 && std::isfinite(chi) &&
            ((pressure_sample_ && gas.gas_query()->try_thermo_pressure(q,saved,result.sample)) ||
             gas.gas_query()->query_thermo(q,result)==portable::Status::success) &&
            result.capacity==ns_ && result.diffusivities_m2_per_s==diffusion_.data() &&
            result.species_enthalpies_j_per_kg==enthalpies_.data() &&
            result.net_mass_rates_kg_per_m3_s==query_rates_.data() &&
            v.revision==revision && v.composition_fingerprint==q.composition_fingerprint &&
            v.temperature_k==saved.temperature_k && v.cp_j_per_kg_k==saved.cp_j_per_kg_k &&
            v.enthalpy_j_per_kg==saved.enthalpy_j_per_kg &&
            std::abs(v.enthalpy_j_per_kg-row[ns_])<=1e-10*std::max(1.,std::abs(row[ns_])) &&
            close(v.pressure_pa,pressure) && close(v.density_kg_per_m3,rho) &&
            close(v.temperature_k,t.temperature) && close(v.cp_j_per_kg_k,t.cp)) {
          key[0]=pressure;
          sample=saved=v;
          ++pressure_reuses_;
          return {};
        }
      }
    }
    if(key && native_eos_compatible_ && pressure>0 && std::isfinite(pressure)) {
      // The certified native ideal-gas thermal state depends only on h/Y.
      // Pressure corrections need the same arithmetic as the native pressure
      // closure, not another polynomial inversion. No provider rates or
      // transport outputs are cached by this path.
      const auto other=cache_slot<count_ ? cache_slot+count_ : cache_slot-count_;
      for(const auto slot : {cache_slot,other}) {
        const auto& saved=query_samples_[slot];
        const auto* previous=query_keys_.data()+slot*(ns_+2);
        if(!(saved.density_kg_per_m3>0) || saved.revision!=revision ||
            saved.composition_fingerprint!=gas.gas_identity().composition_fingerprint ||
            !std::equal(row,row+stride_,previous+1))continue;
        auto native=query_native_[slot];
        native.rho=pressure*native.drho_dp_hY;
        native.drho_dh_pY=pressure*(-native.drho_dp_hY/(native.temperature*native.cp));
        if(!std::isfinite(native.rho) || native.rho<=0 ||
            !std::isfinite(native.drho_dh_pY) || native.drho_dh_pY>=0)return numerical();
        sample={revision,gas.gas_identity().composition_fingerprint,pressure,
            native.temperature,native.rho,row[ns_],native.cp,0.,0.};
        if(native_state)*native_state=native;
        key[0]=pressure;std::copy_n(row,stride_,key+1);
        query_samples_[cache_slot]=sample;query_native_[cache_slot]=native;
        ++query_hits_;return {};
      }
    }
    double sum = 0;
    for (std::size_t s = 0; s < ns_; ++s) {
      if (!std::isfinite(row[s]) || row[s] < 0 || row[s] > 1)
        return numerical();
      sum += row[s];
    }
    if (std::abs(sum - 1) > 2e-12 || !std::isfinite(row[ns_]))
      return numerical();
    const auto mapping = gas.species_indices();
    for (std::size_t s = 0; s < mapping.size; ++s)
      independent_[s] = row[mapping.data[s]];
    ThermoState native;
    // Keep the provider's PH solution unchanged. For a fresh ESF thermal
    // query use its temperature only to start the independent Newton solve.
    // No hint is carried between cells, revisions or restart generations.
    const bool hint_native = key && pressure_sample_ && !native_state &&
                             !deterministic_ && !native_eos_compatible_;
    const auto invert = [&](double hint, ThermoInversionDiagnostic* diagnostic = nullptr) {
      return thermo.evaluate(pressure, row[ns_],
                             {independent_.data(), independent_.size()}, {},
                             native, hint, diagnostic);
    };
    // Only the physical tuples in an intermediate pressure trial can
    // take this path. Validate each shifted h/Y with the certified NASA7
    // model. The temporary density is used only for the moments preflight.
    // Never populate a provider slot with it. In particular, publication,
    // terminal checks and snapshots must still request the full closure.
    // The auxiliary temperature is only a same-cell starting point.
    // A failed trial inversion falls through to the full provider path.
    if (trial_temperature>0 && hint_native && invert(trial_temperature) &&
        portable::same_gas_identity(gas.gas_identity(),gas.gas_query()->gas_identity())) {
      sample.density_kg_per_m3=native.rho;
      if (ph_.active) ++ph_.trial_densities;
      return {};
    }
    if (!hint_native && !invert(0.0))
      return numerical();
    portable::GasQuery request{revision,
                               gas.gas_identity().composition_fingerprint,
                               portable::GasStateCoordinates::pressure_enthalpy,
                               pressure,
                               row[ns_],
                               0,
                               row,
                               ns_};
    portable::GasQueryOutput output{
        {}, diffusion_.data(), enthalpies_.data(), query_rates_.data(), ns_};
    // TCR probes measure the intrinsic response before mixing. Only the
    // split PaSR query here supplies rates to the physical gas interval.
    const bool interval_rates=rates && deterministic_;
    const bool skip_rates=interval_rates && !hint_native && !gas.allows_temperature(native.temperature);
    const bool native_only=native_eos_compatible_ && !rates;
    if(native_only)
      output.sample={revision,gas.gas_identity().composition_fingerprint,pressure,
          native.temperature,native.rho,row[ns_],native.cp,0.,0.};
    if (!portable::same_gas_identity(gas.gas_identity(),
                                     gas.gas_query()->gas_identity()) ||
        (!native_only && (skip_rates ? gas.gas_query()->query_thermo(request,output) :
         rates ? gas.gas_query()->query_gas(request, output) :
         key ? gas.gas_query()->query_thermo(request, output) :
         gas.gas_query()->query_sample(request, output)) !=
            portable::Status::success) ||
        output.diffusivities_m2_per_s != diffusion_.data() ||
        output.species_enthalpies_j_per_kg != enthalpies_.data() ||
        output.net_mass_rates_kg_per_m3_s != query_rates_.data() ||
        output.capacity != ns_)
      return numerical();
    const auto close = [](double a, double b) {
      return std::isfinite(a) && std::isfinite(b) &&
             std::abs(a - b) <= 1e-8 * std::max({1., std::abs(a), std::abs(b)});
    };
    const auto &v = output.sample;
    const auto agrees = [&]() {
      return close(v.temperature_k, native.temperature) &&
             close(v.density_kg_per_m3, native.rho) &&
             matches_heat_capacity(thermo, {independent_.data(), independent_.size()},
                                   native.temperature, native.cp, v, close);
    };
    if (hint_native) {
      ThermoInversionDiagnostic diagnostic;
      const bool ok = invert(v.temperature_k, ph_.active ? &diagnostic : nullptr) && agrees();
      if (!ok && !invert(0.0)) return numerical();
      if (ph_.active) {
        ++ph_.calls;
        ph_.iterations += diagnostic.iterations;
        ph_.fallbacks += !ok;
        ph_.max_delta_k = std::max(ph_.max_delta_k,
                                   std::abs(v.temperature_k - native.temperature));
      }
    }
    if (v.revision != revision ||
        v.composition_fingerprint != request.composition_fingerprint ||
        !close(v.pressure_pa, pressure) ||
        !close(v.enthalpy_j_per_kg, row[ns_]) ||
        !agrees() || !(v.cp_j_per_kg_k > 0))
      return numerical();
    if (interval_rates) {
      if (!gas.allows_temperature(v.temperature_k)) {
        std::fill(query_rates_.begin(),query_rates_.end(),0.);
        std::fill(diffusion_.begin(),diffusion_.end(),0.);
      } else if (skip_rates) {
        // A provider PH root can sit on the other side of an endpoint by
        // roundoff. Its own reactor entrance decides the rate selection.
        if (gas.gas_query()->query_gas(request,output)!=portable::Status::success ||
            !agrees() || !gas.allows_temperature(v.temperature_k)) return numerical();
      }
    }
    sample = v;
    if(native_state)*native_state=native;
    if(key) {
      key[0]=pressure;std::copy_n(row,stride_,key+1);query_samples_[cache_slot]=v;
      if(deterministic_)query_native_[cache_slot]=native;
      if(thermal_reuse_)thermal_entries_[cache_slot]={
          thermo.fingerprint(),native.temperature,native.cp,native.drho_dp_hY};
    }
    return {};
  }
  Status progress_rate(const ProductReactionSources &gas,
                       const ThermodynamicsPlan &thermo, const double *row,
                       double pressure, portable::Revision revision,
                       double &rate) noexcept {
    portable::GasSample sample;
    auto status = query(gas, thermo, row, pressure, revision, sample,true);
    if (!status)
      return status;
    double total = 0, magnitude = 0;
    rate = 0;
    for (std::size_t a = 0; a < ns_; ++a) {
      const double value = query_rates_[a];
      if (!std::isfinite(value))
        return numerical();
      total += value;
      magnitude += std::abs(value);
      rate += spec_.tcr.progress_weights[a] * value / sample.density_kg_per_m3;
    }
    if (!std::isfinite(rate) || !std::isfinite(magnitude) ||
        std::abs(total) > 1e-12 + 1e-10 * magnitude)
      return numerical();
    const auto &identity = gas.gas_identity();
    for (std::size_t e = 0; e < identity.element_names.size(); ++e) {
      total = magnitude = 0;
      for (std::size_t a = 0; a < ns_; ++a) {
        const double value =
            query_rates_[a] *
            identity.element_counts[a * identity.element_names.size() + e] /
            identity.molecular_weights_kg_per_kmol[a];
        total += value;
        magnitude += std::abs(value);
      }
      if (!std::isfinite(magnitude) ||
          std::abs(total) > 1e-12 + 1e-10 * magnitude)
        return numerical();
    }
    return {};
  }
  std::vector<std::size_t> reactants_;
  std::optional<DynamicTcrPlan> dynamic_plan_;
  std::array<std::size_t,3> dynamic_groups_{};
  std::vector<tcr::detail::MixingGroup> mixing_groups_;
  std::size_t fuel_{}, product_species_{}, mixture_scalar_{SIZE_MAX};
  std::vector<double> dyn_rates_, mixture_weights_;
  std::vector<std::uint8_t> noble_;
  double mixture_offset_{};
  EsfSpec spec_;
  std::optional<comb::Iem> iem_;
  std::uint64_t mixing_batches_{};
  Int3 cells_{}, begin_{}, global_cells_{};
  std::size_t ns_{}, stride_{}, count_{};
  PlanFingerprint gas_fingerprint_{};
  double c_z_{}, sc_t_{};
  std::vector<std::array<double, 2>> passive_schmidt_;
  ConvectionScheme species_scheme_{}, enthalpy_scheme_{};
  bool common_transport_{};
  bool transport_ready_{},transport_pending_{},correction_seed_ready_{};
  portable::Revision transport_revision_{};
  double transport_time_{}, transport_dt_{};
  std::array<bool,6> physical_boundary_{};
  FaceFluxStorage mixture_storage_;
  std::vector<double> transport_bound_cells_;
  bool transport_bounds_active_{};
  std::vector<ConstFieldView> mixture_species_;
  std::vector<double> thermal_coordinate_;
  std::vector<std::array<double, 3>> wiener_;
  std::vector<double> field_rates_, field_pressures_, field_densities_;
  std::vector<portable::GasSample> reactor_samples_,query_samples_;
  std::vector<ThermoState> query_native_;
  std::vector<double> query_keys_;
  std::uint64_t query_calls_{},query_hits_{};
  std::size_t chemistry_budget_{};
  std::unique_ptr<ChemistryBatch> chemistry_batch_;
  bool chemistry_screen_{},fixed_chemistry_carrier_{};
  FuelMap fuels_;
  std::unique_ptr<esf::detail::Workspace> workspace_;
  std::vector<ColdPressureRow> transport_rows_;
  std::unique_ptr<ColdPressureDilu> transport_pc_;
  std::vector<ColdPressureDilu::Sweep> pdf_sweeps_,pressure_sweeps_;
  std::vector<std::uint8_t> stencil_storage_;
  std::vector<ColdStencilCoefficients> coefficient_storage_;
  std::vector<std::uint64_t> line_storage_;
  std::vector<FluxStencilRow> flux_stencil_;
  std::vector<OuterAcceleration::History> outer_history_;
  std::unique_ptr<ScalarDiffusionFaces> diffusion_cache_;
  std::vector<double> rates_, gradients_, scratch_, mass_divergence_, tuple_,
      means_, noise_bounds_, noise_, reactor_density_, transport_carrier_density_;
  ConstFieldView transport_density_authority_{};
  std::vector<double> independent_, diffusion_, enthalpies_, query_rates_;
};
} // namespace hundun::detail
