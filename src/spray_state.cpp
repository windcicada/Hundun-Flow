// SPDX-License-Identifier: Apache-2.0
#include "spray_detail.hpp"
#include "spray_block_detail.hpp"
#include "spray_feed_detail.hpp"
#include <climits>

namespace hundun::detail {
Status ProductSpray::agree(Status local) const noexcept {
  int failing = local ? INT_MAX : rank_, first = 0;
  if (MPI_Allreduce(&failing, &first, 1, MPI_INT, MPI_MIN, comm_) !=
      MPI_SUCCESS)
    return {StatusCode::mpi_failure, 10341};
  if (first == INT_MAX)
    return {};
  std::uint32_t words[]{static_cast<std::uint32_t>(local.code), local.detail};
  if (MPI_Bcast(words, 2, MPI_UINT32_T, first, comm_) != MPI_SUCCESS)
    return {StatusCode::mpi_failure, 10341};
  return {static_cast<StatusCode>(words[0]), words[1]};
}
Status ProductSpray::bind_asset(const SpraySpec& spec,
                                const std::filesystem::path& root,
                                GasPhaseView phase) {
  if (!phase) return invalid();
  auto loaded = spray::detail::load_liquid_asset(root / spec.liquid_file,
                                                 spec.liquid_fingerprint,
                                                 *phase.identity,
                                                 phase.query->ideal_gas_nasa7());
  if (!loaded.available)
    return invalid();
  asset_ = std::move(loaded.asset);
  return {};
}

Status ProductSpray::configure_local(const ValidatedModel &model,
                                     GasPhaseView phase,
                                     const CartesianGeometryPlan &geometry,
                                     MeshPatch patch, int rank,
                                     RestartCellRecordsView tcr,
                                     const ImmersedSurfacePlan *surface,
                                     const EBTopology *topology,
                                     const TransportPlan *transport) {
  if (!model.spray)
    return {};
  if (model.time.scheme != TimeScheme::backward_euler &&
      model.time.scheme != TimeScheme::cn_be)
    return invalid();
  SprayDomain domain;
  domain.fixed_pressure_pa = model.thermophysics.fixed_pressure_pa;
  domain.identity = model.fingerprint;
  domain.maximum_bytes = model.mesh.limits.max_memory_bytes_per_rank;
  for (unsigned d = 0; d < 3; ++d) {
    domain.periodic[d] = model.boundaries[2 * d].flow_kind == BoundaryKind::periodic;
    if (domain.periodic[d] !=
        (model.boundaries[2 * d + 1].flow_kind == BoundaryKind::periodic))
      return invalid();
  }
  for (unsigned face = 0; face < 6; ++face) {
    switch (model.boundaries[face].flow_kind) {
    case BoundaryKind::no_slip_wall:
    case BoundaryKind::slip:
    case BoundaryKind::symmetry:
      domain.walls[face] = true;
      break;
    case BoundaryKind::moving_wall:
      // The current event law has a stationary wall energy/impulse ledger.
      return invalid();
    default:
      break;
    }
  }
  if (model.patch_inlets) {
    for (const auto& p : model.patch_inlets->patches) {
      if (p.immersed) continue;
      if (p.face >= 6) return invalid();
      if (model.patch_inlets->wall_inlet(model.boundaries[p.face], p))
        domain.apertures.add(p.face,p.window,p.rows);
    }
  }
  const bool marker = model.immersed_boundary &&
                      model.immersed_boundary->marker_file &&
                      model.immersed_boundary->stl_file.empty();
  if (model.immersed_boundary.has_value() != (topology != nullptr) ||
      ((surface != nullptr) != (topology != nullptr && !marker)) ||
      (topology && topology->geometry_fingerprint() != geometry.fingerprint()) ||
      (surface && topology->surface_fingerprint() != surface->fingerprint()))
    return invalid();
  if (topology) {
    domain.region = topology->region();
    domain.fluid_side = topology->fluid_side();
  }
  domain.surface = surface;
  return configure_domain(domain, *model.spray, phase, geometry, patch, rank, tcr, transport);
}

Status ProductSpray::configure_domain(const SprayDomain &domain, const SpraySpec &spec,
                                      GasPhaseView phase,
                                      const CartesianGeometryPlan &geometry,
                                      MeshPatch patch, int rank,
                                      RestartCellRecordsView tcr,
                                      const TransportPlan *transport) {
  const auto cells = std::size_t(patch.cells.x) * patch.cells.y * patch.cells.z;
  if (enabled() || !phase || !domain.identity || !domain.maximum_bytes ||
      (spec.reversible && (!domain.blocks ||
          spec.evaporation != spray::EvaporationModel::abramzon_sirignano)) ||
      (domain.blocks && domain.blocks->reversible() != spec.reversible) ||
      (domain.region.size && (!domain.region.data || domain.region.size != cells)) ||
      (domain.surface && !domain.region.size))
    return invalid();
  fixed_pressure_ = domain.fixed_pressure_pa;
  periodic_ = domain.periodic;
  surface_ = domain.surface;
  spec_ = spec;
  maximum_bytes_ = domain.maximum_bytes;
  const auto ns = phase.identity->species_names.size();
  if (ns < 2 || ns > 252 || spec_.injectors.empty() ||
      spec_.injectors.size() > 64)
    return invalid();
  // A bounded asset contains <=65536 bytes. Reserve an additional MiB for its
  // parsed identity/strings and the cold control vectors; no solver arena is
  // hidden in this allowance. Injector SoA and ID scratch are charged per row.
  local_bytes_ =
      sizeof(*this) + UINT64_C(1048576) +
      spec_.injectors.size() *
          (sizeof(ProductSprayHistory::Injector) +
           std::uint64_t(spec_.maximum_local_parcels) *
               (sizeof(spray::SprayParcelState) + sizeof(spray::ParcelId))) +
      ns * (sizeof(std::size_t) + 2 * sizeof(ConstFieldView) +
            13 * sizeof(double));
  if (local_bytes_ > maximum_bytes_)
    return {StatusCode::allocation_failure, 10342};
  if (vapor_index()>=ns || asset_.content_fingerprint!=spec_.liquid_fingerprint)
    return invalid();
  if (domain.blocks && (domain.ranks<=0 || !domain.blocks->sites.cells().mapped() ||
      domain.region.size || domain.surface || domain.fixed_pressure_pa!=0. ||
      spec.breakup==SprayBreakupModel::stochastic_sgs)) return invalid();
  blocks_ = domain.blocks;
  geometry_ = blocks_ ? nullptr : &geometry;
  patch_ = patch;
  rank_ = rank;
  Status status;
  const spray::detail::ParcelLocationProvider* location_provider = &gas_;
  if (blocks_) {
    location_provider = &blocks_->sites;
    local_bytes_ += blocks_->sites.owned_bytes();
  } else {
    status = gas_.configure(geometry, patch, periodic_,
                                 phase.identity->composition_fingerprint,
                                 phase.independent,
                                 phase.closure, true);
    if (status)
      status = events_.configure(geometry, periodic_, domain.walls, surface_,
                                 domain.fluid_side);
    if (!status)
      return status;
    if (!events_.bind_openings(domain.apertures)) return invalid();
    local_bytes_ += events_.opening_bytes();
  }
  if (local_bytes_ > maximum_bytes_)
    return {StatusCode::allocation_failure, 10342};
  spray::detail::LiquidPropertyService liquid(&asset_.pack, 1);
  for (const auto &input : spec_.injectors) {
    if (input.number_distribution) {
      local_bytes_ += input.number_distribution->knots.capacity()*sizeof(SprayNumberSpec::Knot);
      if (local_bytes_ > maximum_bytes_) return {StatusCode::allocation_failure,10342};
    }
    spray::detail::ParcelLocation location{};
    if (!input.ring) {
      const spray::Vector3 position{input.origin_m.x, input.origin_m.y,
                                    input.origin_m.z};
      status = location_provider->locate(position, {0, 1, 1}, location);
      if (!status)
        return status;
      if (location.owner_rank != rank)
        continue;
      if (domain.region.size && !surface_) {
        const auto size = geometry.global_cells();
        const auto id = location.global_cell;
        const auto row = id / size.x;
        const int x = int(id % size.x) - patch.begin.x;
        const int y = int(row % size.y) - patch.begin.y;
        const int z = int(row / size.y) - patch.begin.z;
        if (x < 0 || y < 0 || z < 0 || x >= patch.cells.x ||
            y >= patch.cells.y || z >= patch.cells.z ||
            domain.region.data[x + std::size_t(patch.cells.x) *
                                     (y + std::size_t(patch.cells.y) * z)] != 1)
          return invalid();
      }
    }
    const auto properties = liquid.evaluate(
        {asset_.pack.material_fingerprint, input.temperature_k});
    if (!properties.succeeded())
      return invalid();
    auto injector = std::make_unique<ProductSprayHistory::Injector>();
    const auto injection=make_injector(input, spec_.seed,
        properties.properties.density_kg_per_m3, asset_.pack.material_fingerprint,
        location.global_cell);
    if (input.ring) {
      // A ring can surround a solid. Only its actual sites require gas.
      const auto grid = patch.process_grid;
      if (!ring_)
        ring_ = std::make_unique<spray::detail::RingDispatch>(
            *location_provider, rank, blocks_ ? domain.ranks : grid.x * grid.y * grid.z);
      const auto &r = *input.ring;
      const auto count = r.sites.empty() ? r.count : r.sites.size();
      if (count > (maximum_bytes_ - local_bytes_) / sizeof(spray::detail::RingSample))
        return {StatusCode::allocation_failure, 10342};
      local_bytes_ += r.sites.capacity() * sizeof(SprayInjectionSite);
      status = ring_->bind(*injector, injection, spray_sites(input), {0, 1, 1});
      if (!status) return status;
      if (!injector->configured()) continue;
      local_bytes_ += injector->site_bytes();
      if (local_bytes_ > maximum_bytes_)
        return {StatusCode::allocation_failure, 10342};
    } else {
      status = injector->configure(injection);
    }
    if (status)
      status = injector->reserve(spec_.maximum_local_parcels);
    if (!status)
      return status;
    if (input.number_distribution) {
      namespace meter = spray::detail::meter;
      const auto &d=*input.number_distribution;
      const std::size_t sites=input.ring ?
          (input.ring->sites.empty()?input.ring->count:input.ring->sites.size()) : 1;
      const auto bytes=d.knots.size()*sizeof(meter::Knot) +
          spec_.maximum_local_parcels*sizeof(meter::Sample) +
          (d.last_at_site ? sites*sizeof(meter::Workspace::Bin) : 0);
      if (bytes > maximum_bytes_ - local_bytes_) return {StatusCode::allocation_failure,10342};
      std::vector<meter::Knot> table;
      table.reserve(d.knots.size());
      for (const auto &p:d.knots) table.push_back({p.diameter_m,p.cdf});
      meter::Spec law{sites,d.multiplicity,properties.properties.density_kg_per_m3};
      if (d.nearest) law.sites=meter::SiteLaw::nearest;
      if (d.last_at_site) law.repeats=meter::RepeatLaw::last_at_site;
      status=injector->configure_number(law,std::move(table));
      if (!status) return status;
      local_bytes_ += injector->sampling_bytes();
      if (local_bytes_ > maximum_bytes_) return {StatusCode::allocation_failure,10342};
    }
    injector_views_.push_back(injector.get());
    injectors_.push_back(std::move(injector));
  }
  if (ring_) {
    local_bytes_ += sizeof(*ring_) + ring_->owned_bytes();
    if (local_bytes_ > maximum_bytes_)
      return {StatusCode::allocation_failure, 10342};
  }
  PlanFingerprint identity =
      (domain.identity ^ UINT64_C(0x5350524159000001)) *
      UINT64_C(1099511628211);
  if (!identity)
    identity = 1;
  const auto layout = blocks_ ? blocks_->sites.cells()
                              : spray::detail::ParcelCells(geometry.global_cells(),patch);
  status = history.configure(identity, layout,
                             spec_.maximum_local_parcels,
                             asset_.pack.material_fingerprint,
                             {injector_views_.data(), injector_views_.size()},
                             tcr, maximum_bytes_ - local_bytes_,
                             spec_.breakup == SprayBreakupModel::stochastic_sgs,
                             domain.physical_start);
  if (!status)
    return status;
  local_bytes_ += history.owned_bytes();
  if (spec_.evaporation == spray::EvaporationModel::thick_exchange) {
    // The enclosing product freeze fills this stable plan object in its
    // thermophysical phase before publishing any runnable state.
    if (!transport) return invalid();
    transport_ = std::make_unique<ProductSprayTransport>(
        *transport, phase.identity->composition_fingerprint,
        phase.independent);
  }
  film_ = std::make_unique<spray::detail::FilmEnvironmentBridge>(
      asset_, *phase.query, blocks_ ?
          static_cast<const spray::detail::ParcelGasStateProvider&>(*blocks_) : gas_,
      portable::Revision{0, 1, 1},
      spec_.evaporation, transport_.get());
  if (!film_->compatible()) return invalid();
  advance_ =
      std::make_unique<ProductParcelAdvance>(gas_, events_, asset_, *film_, ring_.get());
  if (blocks_) {
    identity_ = identity;
    return {};
  }
  halo_views_.resize(ns + 2);
  species_views_.resize(ns - 1);
  const auto n = geometry.global_cells();
  // Gather the entire accepted sampling fringe, including U/p faces which
  // are not part of the thermophysical predictor's primary field Halo.
  for (int z = -2; z < patch.cells.z + 2; ++z)
    for (int y = -2; y < patch.cells.y + 2; ++y)
      for (int x = -2; x < patch.cells.x + 2; ++x) {
        if (x >= 0 && x < patch.cells.x && y >= 0 && y < patch.cells.y &&
            z >= 0 && z < patch.cells.z)
          continue;
        auto wrap = [](int v, int count) {
          const int r = v % count;
          return r < 0 ? r + count : r;
        };
        int index[]{x + patch.begin.x, y + patch.begin.y, z + patch.begin.z};
        const int extent[]{n.x, n.y, n.z};
        bool physical_ghost = false;
        for (unsigned d = 0; d < 3; ++d) {
          if (periodic_[d])
            index[d] = wrap(index[d], extent[d]);
          else if (index[d] < 0 || index[d] >= extent[d])
            physical_ghost = true;
        }
        // Sampling/deposition use one-sided interior cell values at physical
        // boundaries. Preserve the native gas solver's physical ghost closure.
        if (physical_ghost)
          continue;
        const Int3 g{index[0], index[1], index[2]};
        halo_cells_.push_back(std::uint64_t(g.x) +
                              std::uint64_t(n.x) * (std::uint64_t(g.y) +
                                                    std::uint64_t(n.y) * g.z));
        halo_indices_.push_back({x, y, z});
      }
  if (domain.region.size) {
    const std::uint64_t sy = std::uint64_t(patch.cells.x) + 4,
                        sz = sy * (std::uint64_t(patch.cells.y) + 4),
                        count = sz * (std::uint64_t(patch.cells.z) + 4);
    if (count > SIZE_MAX / sizeof(double) ||
        count > (maximum_bytes_ - local_bytes_) / sizeof(double))
      return {StatusCode::allocation_failure, 10342};
    fluid_mask_storage_.assign(std::size_t(count), 0.);
    local_bytes_ += fluid_mask_storage_.capacity() * sizeof(double);
    fluid_mask_.base = fluid_mask_storage_.data() + 2 + 2 * sy + 2 * sz;
    fluid_mask_.interior = patch.cells;
    fluid_mask_.ghosts = {2, 2, 2};
    fluid_mask_.components = 1;
    fluid_mask_.stride_y = sy;
    fluid_mask_.stride_z = sz;
    fluid_mask_.component_stride = count;
    fluid_mask_.field = 1;
    fluid_mask_.revision = 1;
    fluid_mask_.revision_domain = identity;
    fluid_mask_.storage_identity =
        reinterpret_cast<std::uintptr_t>(fluid_mask_storage_.data());
    for (int z = 0; z < patch.cells.z; ++z)
      for (int y = 0; y < patch.cells.y; ++y)
        for (int x = 0; x < patch.cells.x; ++x)
          fluid_mask_.unchecked({x, y, z}, 0) = domain.region.data[
              x + std::size_t(patch.cells.x) * (y + std::size_t(patch.cells.y) * z)];
  }
  if (spec_.breakup == SprayBreakupModel::stochastic_sgs) {
    const std::uint64_t sy = std::uint64_t(patch.cells.x) + 4,
                        sz = sy * (std::uint64_t(patch.cells.y) + 4),
                        count = sz * (std::uint64_t(patch.cells.z) + 4);
    if (local_bytes_ > maximum_bytes_ || count > SIZE_MAX / (3 * sizeof(double)) ||
        count > (maximum_bytes_ - local_bytes_) / (3 * sizeof(double)))
      return {StatusCode::allocation_failure, 10342};
    sgs_storage_.assign(3 * std::size_t(count), 0.);
    local_bytes_ += sgs_storage_.capacity() * sizeof(double);
    sgs_view_.base = sgs_storage_.data() + 2 + 2 * sy + 2 * sz;
    sgs_view_.interior = patch.cells;
    sgs_view_.ghosts = {2, 2, 2};
    sgs_view_.components = 3;
    sgs_view_.stride_y = sy;
    sgs_view_.stride_z = sz;
    sgs_view_.component_stride = count;
    sgs_view_.field = 1;
    sgs_view_.revision = 1;
    sgs_view_.revision_domain = identity;
    sgs_view_.storage_identity = reinterpret_cast<std::uintptr_t>(sgs_storage_.data());
  }
  identity_ = identity;
  return {};
}
Status
ProductSpray::configure_collective(MPI_Comm comm,
                                   Span<const RemoteDonorFieldSpec> fields) {
  if (!enabled())
    return {};
  comm_ = comm;
  Status status =
      agree(fields.size == halo_views_.size() ? Status{} : invalid());
  if (!status)
    return status;
  RemoteDonorTargets targets{};
  std::uint64_t fringe = 0;
  if (!blocks_) {
    targets = {
        geometry_->fingerprint(),
        2,
        periodic_,
        {halo_cells_.data(), halo_cells_.size()},
        {halo_indices_.data(), halo_indices_.size()}};
    status = RemoteDonorExchangePlan::analyze_cells(
        comm, geometry_->global_cells(), patch_, targets, fields, 10, halo_);
    if (!status)
      return status;
    const auto stats = halo_.stats();
    // Conservative bound for donor metadata, requests and scalar send/receive
    // buffers, including target aliases retained by the prepared plan.
    fringe =
        (stats.received_cells + stats.supplied_cells) * 256 +
        2 * stats.bytes_per_exchange +
        halo_cells_.capacity() * sizeof(GlobalCellId) +
        halo_indices_.capacity() * sizeof(Int3);
  }
  const auto np = spec_.maximum_local_parcels,
             ns = spec_.maximum_local_segments;
  int ranks = 0;
  if (MPI_Comm_size(comm, &ranks) != MPI_SUCCESS)
    return {StatusCode::mpi_failure, 10341};
  const std::uint64_t restore =
      std::uint64_t(ranks) * 5 * sizeof(int) +
      std::uint64_t(np) * (sizeof(int) + 2 * spray::detail::kParcelMigrationWireLanes * sizeof(std::uint64_t) +
                           sizeof(ProductSprayHistory::Parcel)) +
      std::uint64_t(ns) *
          (2 * sizeof(std::uint64_t) + sizeof(spray::ParcelId)) +
      24;
  status = agree(local_bytes_ > maximum_bytes_ ||
                         fringe > maximum_bytes_ - local_bytes_ ||
                         restore > maximum_bytes_ - local_bytes_ - fringe
                     ? Status{StatusCode::allocation_failure, 10342}
                     : Status{});
  if (!status)
    return status;
  local_bytes_ += fringe + restore;
  if (!blocks_) status = halo_.bind(comm);
  if (status && sgs_enabled()) {
    const RemoteDonorFieldSpec field{sgs_view_.field, 3};
    status = RemoteDonorExchangePlan::analyze_cells(
        comm, geometry_->global_cells(), patch_, targets, {&field, 1}, 10, sgs_halo_);
    if (status) {
      const auto s = sgs_halo_.stats();
      const auto bytes = (s.received_cells + s.supplied_cells) * 256 +
                         2 * s.bytes_per_exchange;
      status = agree(bytes > maximum_bytes_ - local_bytes_
                         ? Status{StatusCode::allocation_failure, 10342} : Status{});
      if (status) local_bytes_ += bytes;
    }
    if (status) status = sgs_halo_.bind(comm);
  }
  if (status && fluid_mask_.base) {
    // A separate cold exchange seals the binary topology mask, including
    // periodic corners. Do not infer remote fluid flags from local EB halos.
    RemoteDonorExchangePlan mask_halo;
    const RemoteDonorFieldSpec field{fluid_mask_.field, 1};
    status = RemoteDonorExchangePlan::analyze_cells(
        comm, geometry_->global_cells(), patch_, targets, {&field, 1}, 10,
        mask_halo);
    if (status) {
      const auto stats = mask_halo.stats();
      const auto transient =
          (stats.received_cells + stats.supplied_cells) * 256 +
          2 * stats.bytes_per_exchange;
      status = agree(transient > maximum_bytes_ - local_bytes_
                         ? Status{StatusCode::allocation_failure, 10342}
                         : Status{});
    }
    if (status)
      status = mask_halo.bind(comm);
    if (status)
      status = agree(mask_halo.preflight_exchange(10, {&fluid_mask_, 1}));
    if (status)
      status = mask_halo.exchange(10, {&fluid_mask_, 1});
    if (status) {
      const auto view = as_const(fluid_mask_);
      const auto key = geometry_->fingerprint();
      status = agree(surface_ ? gas_.bind_immersed(*surface_, view, key)
                              : gas_.bind_marker(view, key));
      if (status && !surface_) events_.bind_marker(gas_.marker());
    }
    if (status) {
      Status local;
      for (const auto &input : spec_.injectors) {
        if (input.ring) continue;
      // Raw ownership was checked on every rank before the mask existed.
        // Only this rank's injector locations can read its sealed mask fringe.
        const auto raw = spray::detail::build_parcel_grid_coupling_stencil(
            *geometry_, patch_,
            {input.origin_m.x, input.origin_m.y, input.origin_m.z}, periodic_);
        bool nearby = false;
        for (unsigned i = 0; i < raw.entry_count; ++i)
          nearby |= raw.entries[i].owner_rank == rank_;
        if (!nearby)
          continue;
        spray::detail::ParcelLocation location;
        local =
            gas_.locate({input.origin_m.x, input.origin_m.y, input.origin_m.z},
                        {0, 1, 1}, location);
        if (!local)
          break;
      }
      status = agree(local);
    }
  }
  // Every owner validates its own sites once, with the physical mask
  // installed. A failed site invalidates the same plan on all ranks.
  if (status && ring_) status = agree(ring_->seal({0, 1, 1}));
  if (status) {
    const auto layout = blocks_ ? blocks_->sites.cells()
                                : spray::detail::ParcelCells(geometry_->global_cells(),patch_);
    status = restore_migration_.configure(comm,layout,np,ns);
  }
  if (status) {
    const auto budget=maximum_bytes_-local_bytes_;
    status = blocks_ ? advance_->configure(comm,*blocks_,spec_,budget)
                     : advance_->configure(comm,*geometry_,patch_,spec_,budget);
  }
  if (status)
    owned_bytes_ = local_bytes_ + advance_->owned_bytes();
  return status;
}
Status ProductSpray::configure_source_transport(
    Span<const RemoteDonorFieldSpec> fields) {
  if (!enabled() || source_halo_bound_ || fields.size == 0)
    return invalid();
  const RemoteDonorTargets targets{
      geometry_->fingerprint(),
      2,
      periodic_,
      {halo_cells_.data(), halo_cells_.size()},
      {halo_indices_.data(), halo_indices_.size()}};
  auto status = RemoteDonorExchangePlan::analyze_cells(
      comm_, geometry_->global_cells(), patch_, targets, fields, 10,
      source_halo_);
  if (!status)
    return status;
  const auto stats = source_halo_.stats();
  status = agree(stats.peer_messages > UINT32_MAX - halo_.stats().peer_messages
                     ? invalid() : Status{});
  if (!status)
    return status;
  const auto bytes = (stats.received_cells + stats.supplied_cells) * 256 +
                     2 * stats.bytes_per_exchange;
  status = agree(owned_bytes_ > maximum_bytes_ ||
                         bytes > maximum_bytes_ - owned_bytes_
                     ? Status{StatusCode::allocation_failure, 10342}
                     : Status{});
  if (status)
    status = source_halo_.bind(comm_);
  if (status) {
    owned_bytes_ += bytes;
    source_halo_bound_ = true;
  }
  return status;
}
Status ProductSpray::exchange_source_transport(
    Span<FieldView> fields, RevisionToken boundary,
    Span<ThermophysicalGhostAuthority> ghosts) noexcept {
  auto status = agree(source_halo_bound_ && ghosts.size == fields.size &&
                              ghosts.data && boundary
                          ? Status{}
                          : invalid());
  if (status)
    status =
        agree(source_halo_.preflight_exchange(10, {fields.data, fields.size}));
  if (status)
    status = source_halo_.exchange(10, fields);
  if (!status)
    return status;
  for (std::size_t i = 0; i < fields.size; ++i) {
    const auto f = fields.data[i];
    ghosts.data[i] = {reinterpret_cast<std::uintptr_t>(&source_halo_),
                      f.field,
                      f.revision,
                      f.storage_identity,
                      f.revision_domain,
                      geometry_->topology_revision(),
                      boundary,
                      2};
  }
  return {};
}
Status ProductSpray::prepare_blocks(portable::Revision revision, double duration,
                                    const metric::VaporInventory* inventory) noexcept {
  if (!blocks_ || !enabled()) return invalid();
  discard();
  auto status = advance_->prepare(history.accepted_parcels(),
                                  {injector_views_.data(),injector_views_.size()},
                                  revision,duration,{},{},inventory);
  if (status) revision_=revision;
  return status;
}
Status ProductSpray::prepare(portable::Revision revision, double duration,
                             double pressure_reference, ConstFieldView density,
                             FieldView pressure, FieldView enthalpy,
                             FieldView velocity,
                             Span<const FieldView> independent,
                             const TurbulencePlan *turbulence,
                             ConstFieldView molecular_viscosity,
                             ConstFieldView velocity_gradient) noexcept {
  if (!enabled())
    return {};
  if (blocks_) return invalid();
  discard();
  auto status =
      agree(independent.size == species_views_.size() && independent.data
                ? Status{}
                : invalid());
  if (!status)
    return status;
  halo_views_[0] = pressure;
  halo_views_[1] = enthalpy;
  halo_views_[2] = velocity;
  for (std::size_t i = 0; i < independent.size; ++i)
    halo_views_[i + 3] = independent.data[i];
  status = agree(
      halo_.preflight_exchange(10, {halo_views_.data(), halo_views_.size()}));
  if (status)
    status = halo_.exchange(10, {halo_views_.data(), halo_views_.size()});
  if (!status)
    return status;
  for (std::size_t i = 0; i < independent.size; ++i)
    species_views_[i] = as_const(halo_views_[i + 3]);
  status = agree(gas_.bind(revision, duration, pressure_reference,
                           as_const(halo_views_[0]), as_const(halo_views_[1]),
                           as_const(halo_views_[2]),
                           {species_views_.data(), species_views_.size()},fixed_pressure_));
  if (status && sgs_enabled()) {
    if (!turbulence || !valid_cell_view(density, patch_.cells, 0, 1, 0) ||
        !valid_cell_view(molecular_viscosity, patch_.cells, 0, 1, 0) ||
        !valid_cell_view(velocity_gradient, patch_.cells, 0, 9, 0))
      status = invalid();
    for (int z = 0; z < patch_.cells.z && status; ++z)
      for (int y = 0; y < patch_.cells.y && status; ++y)
        for (int x = 0; x < patch_.cells.x && status; ++x) {
          const Int3 cell{x, y, z};
          const double rho = density.unchecked(cell, 0);
          const double mu = molecular_viscosity.unchecked(cell, 0);
          SgsState state;
          if (!fluid_mask_.base || fluid_mask_.unchecked(cell, 0) == 1) {
            VelocityGradient gradient;
            for (unsigned c = 0; c < 9; ++c)
              gradient.value[c] = velocity_gradient.unchecked(cell, c);
            status = turbulence->evaluate_sgs_cell(cell, gradient, rho, mu, state);
          }
          if (status) {
            sgs_view_.unchecked(cell, 0) = state.dissipation_w_m3;
            sgs_view_.unchecked(cell, 1) = rho;
            sgs_view_.unchecked(cell, 2) = mu;
          }
        }
    status = agree(status);
    if (status) {
      sgs_view_.revision = revision.input_revision;
      status = agree(sgs_halo_.preflight_exchange(10, {&sgs_view_, 1}));
    }
    if (status) status = sgs_halo_.exchange(10, {&sgs_view_, 1});
    if (status) status = agree(gas_.bind_sgs(revision, as_const(sgs_view_)));
  }
  if (status)
    status = advance_->prepare(history.accepted_parcels(),
                               {injector_views_.data(), injector_views_.size()},
                               revision, duration, density,
                               as_const(halo_views_[2]));
  if (status)
    revision_ = revision;
  return status;
}
Status ProductSpray::stage(RestartCellRecordsView tcr) noexcept {
  if (!enabled())
    return {};
  return agree(
      history.stage_next(advance_->parcels(), revision_.accepted_step, tcr));
}
Status ProductSpray::stage_restore(const RestartImage &image) noexcept {
  if (!enabled())
    return invalid();
  discard();
  return bind_restore(history.stage_restore(image), image.step);
}
Status ProductSpray::stage_records(std::uint64_t step, RestartCellRecordsView records) noexcept {
  if (!enabled()) return invalid();
  discard();
  return bind_restore(history.stage_records(step, records), step);
}
Status ProductSpray::bind_restore(Status local, std::uint64_t step) noexcept {
  auto status = agree(local);
  if (status) {
    revision_ = {step, 1, 1};
    if (!blocks_) status = agree(gas_.bind_location_revision(revision_));
  }
  return status;
}
Status ProductSpray::validate_restored_positions() noexcept {
  auto values = history.prepared_parcels();
  Status local;
  spray::detail::LiquidPropertyService liquid(&asset_.pack, 1);
  for (std::size_t i = 0; i < values.size; ++i) {
    const auto &p = values.data[i].parcel;
    const auto properties =
        liquid.evaluate({p.liquid_material_fingerprint, p.temperature_k});
    if ((blocks_ && !blocks_->sites.contains(p.owner_global_cell,p.position_m)) ||
        p.liquid_material_fingerprint != asset_.pack.material_fingerprint ||
        !properties.succeeded()) {
      local = invalid();
      break;
    }
    const double expected_mass = properties.properties.density_kg_per_m3 *
                                 std::acos(-1.) / 6 * p.droplet_diameter_m *
                                 p.droplet_diameter_m * p.droplet_diameter_m;
    if (!std::isfinite(expected_mass) || expected_mass <= 0 ||
        std::abs(expected_mass - p.droplet_mass_kg) >
            1e-10 * std::max(expected_mass, p.droplet_mass_kg)) {
      local = invalid();
      break;
    }
  }
  auto status = agree(local);
  if (!status)
    return status;
  spray::detail::ParcelMigrationReport report;
  if (blocks_) return restore_migration_.prepare(values,report);
  return restore_migration_.prepare_checked(values, gas_, revision_, report);
}
} // namespace hundun::detail
