// SPDX-License-Identifier: Apache-2.0
#include "data_case_ids.hpp"
#include "spray_advance_detail.hpp"
#include "spray_block_detail.hpp"
#include <climits>
#include <cmath>
#include <cstring>
#include <limits>

namespace hundun::detail {
namespace {
Status invalid(std::uint32_t detail = 10260) noexcept {
  return {StatusCode::invalid_plan, detail};
}
Status capacity() noexcept { return {StatusCode::allocation_failure, 10261}; }
Status unavailable() noexcept { return {StatusCode::rejected_step, 10262}; }
std::uint64_t cell_id(Int3 p, Int3 n) noexcept {
  return std::uint64_t(p.x) +
         std::uint64_t(n.x) *
             (std::uint64_t(p.y) + std::uint64_t(n.y) * std::uint64_t(p.z));
}
bool storage(const spray::detail::LiquidAsset& asset, const spray::SprayParcelState& p,
             double y, double rate, TabEnergy& out) noexcept {
  if (p.droplet_mass_kg == 0.) {
    out = {};
    return true;
  }
  const auto liquid = spray::detail::LiquidPropertyService(&asset.pack, 1).evaluate(
      {p.liquid_material_fingerprint, p.temperature_k});
  if (!liquid.succeeded() || !(p.droplet_diameter_m > 0. && p.multiplicity > 0.))
    return false;
  const auto& data = liquid.properties;
  out = tab_energy(.5*p.droplet_diameter_m, p.multiplicity, data.surface_tension_n_per_m,
                   data.density_kg_per_m3, y, rate);
  return out.surface_j > 0. && out.deformation_j >= 0. &&
         std::isfinite(out.surface_j + out.deformation_j);
}
} // namespace
Status ProductParcelAdvance::agree(Status local) noexcept {
  int failed = local ? INT_MAX : rank_, first = 0;
  if (MPI_Allreduce(&failed, &first, 1, MPI_INT, MPI_MIN, comm_) != MPI_SUCCESS)
    return {StatusCode::mpi_failure, 10263};
  if (first == INT_MAX)
    return {};
  std::uint32_t value[]{static_cast<std::uint32_t>(local.code), local.detail};
  if (MPI_Bcast(value, 2, MPI_UINT32_T, first, comm_) != MPI_SUCCESS)
    return {StatusCode::mpi_failure, 10263};
  return {static_cast<StatusCode>(value[0]), value[1]};
}
Status ProductParcelAdvance::configure(MPI_Comm comm,
                                       const CartesianGeometryPlan &geometry,
                                       MeshPatch patch, const SpraySpec &spec,
                                       std::uint64_t maximum_bytes) noexcept {
  return setup(comm,&geometry,nullptr,patch,spec,maximum_bytes);
}
Status ProductParcelAdvance::setup(MPI_Comm comm,const CartesianGeometryPlan* geometry,
                                   metric::BlockCloud* blocks,MeshPatch patch,
                                   const SpraySpec& spec,std::uint64_t maximum_bytes) noexcept {
  if (comm == MPI_COMM_NULL)
    return invalid();
  comm_ = comm;
  if (MPI_Comm_rank(comm, &rank_) != MPI_SUCCESS)
    return {StatusCode::mpi_failure, 10263};
  Status local;
  const bool mapped = blocks && blocks->sites.cells().mapped();
  if (geometry_ || blocks_ || (!mapped && (!geometry || !geometry->fingerprint())) ||
      (mapped && (geometry || spec.breakup == SprayBreakupModel::stochastic_sgs)) ||
      spec.evaporation != film_.evaporation() || !film_.compatible() ||
      spec.liquid_fingerprint != asset_.content_fingerprint ||
      !spec.maximum_local_parcels ||
      !spec.maximum_local_segments || !std::isfinite(spec.maximum_substep_s) ||
      !std::isfinite(spec.minimum_substep_s) || spec.minimum_substep_s <= 0 ||
      spec.maximum_substep_s < spec.minimum_substep_s ||
      !std::isfinite(spec.relative_tolerance) || spec.relative_tolerance <= 0 ||
      spec.relative_tolerance >= 1 || (!mapped && (patch.cells.x <= 0 ||
      patch.cells.y <= 0 || patch.cells.z <= 0)))
    local = invalid();
  auto status = agree(local);
  if (!status)
    return status;
  std::uint64_t controls[6]{}, minima[6]{}, maxima[6]{};
  std::memcpy(controls, &spec.maximum_substep_s, 8);
  std::memcpy(controls + 1, &spec.minimum_substep_s, 8);
  std::memcpy(controls + 2, &spec.relative_tolerance, 8);
  controls[3] = case_id::encode(spec.breakup);
  controls[4] = case_id::encode(spec.evaporation);
  controls[5] = spec.seed;
  if (MPI_Allreduce(controls, minima, 6, MPI_UINT64_T, MPI_MIN, comm_) !=
          MPI_SUCCESS ||
      MPI_Allreduce(controls, maxima, 6, MPI_UINT64_T, MPI_MAX, comm_) !=
          MPI_SUCCESS)
    return {StatusCode::mpi_failure, 10263};
  if (!std::equal(minima, minima + 6, maxima) || controls[3] > 2)
    return invalid();
  const auto layout = mapped ? blocks->sites.cells()
                             : spray::detail::ParcelCells(geometry->global_cells(),patch);
  const std::uint64_t nc = layout.local_size();
  const std::uint64_t np = spec.maximum_local_parcels,
                      ns = spec.maximum_local_segments;
  const std::uint64_t species = asset_.gas_identity.species_names.size();
  if (!species || species > 255 ||
      nc > SIZE_MAX / sizeof(portable::ExchangeCell))
    local = invalid();
  // Includes this lane, batch buffers, and conservative migration buffers.
  // The gas/film adapters and injectors are borrowed and budgeted by their
  // owner.
  int ranks = 0;
  if (MPI_Comm_size(comm, &ranks) != MPI_SUCCESS)
    local = {StatusCode::mpi_failure, 10263};
  const std::uint64_t per_cell = sizeof(portable::ExchangeCell) +
                                 sizeof(portable::CellExchange) +
                                 species * sizeof(double);
  const std::uint64_t fixed =
      sizeof(*this) + sizeof(portable::ExchangeWorkspace) +
      np * (2 * sizeof(Parcel) + sizeof(Job)) +
      ns * (2 * sizeof(portable::ExchangeSegment) + sizeof(std::size_t)) +
      std::uint64_t(ranks) * 5 * sizeof(int) +
      np * (sizeof(int) + 2 * spray::detail::kParcelMigrationWireLanes * sizeof(std::uint64_t) + sizeof(Parcel)) +
      ns * (2 * sizeof(std::uint64_t) + sizeof(spray::ParcelId)) + 24;
  if (fixed > maximum_bytes || nc > (maximum_bytes - fixed) / per_cell)
    local = capacity();
  status = agree(local);
  if (!status)
    return status;
  const std::uint64_t own = fixed + nc * per_cell;
  status = route_.configure(comm, layout, ns, ns,
                            species, maximum_bytes - own);
  if (!status)
    return status;
  status = migration_.configure(comm, layout, np, ns);
  if (!status)
    return status;
  try {
    current_.reserve(np);
    next_.reserve(np);
    jobs_.reserve(np);
    segments_.reserve(ns);
    ids_.reserve(ns);
    cells_.resize(nc);
    batch_ = std::make_unique<portable::ExchangeWorkspace>(nc, ns, species);
  } catch (...) {
    local = capacity();
  }
  status = agree(local);
  if (!status)
    return status;
  geometry_ = geometry;
  blocks_ = blocks;
  patch_ = patch;
  parcel_capacity_ = np;
  segment_capacity_ = ns;
  maximum_step_ = spec.maximum_substep_s;
  minimum_step_ = spec.minimum_substep_s;
  relative_tolerance_ = spec.relative_tolerance;
  tab_enabled_ = spec.breakup == SprayBreakupModel::tab;
  sgs_enabled_ = spec.breakup == SprayBreakupModel::stochastic_sgs;
  seed_ = spec.seed;
  evaporation_ = spec.evaporation;
  if (mapped) {
    minimum_width_ = blocks_->sites.length();
    local_anchor_ = layout.first();
  } else {
    minimum_width_ = std::numeric_limits<double>::max();
    for (unsigned d = 0; d < 3; ++d) {
      const auto widths = geometry->axis(static_cast<CartesianAxis>(d)).widths();
      for (std::size_t i = 0; i < widths.size; ++i)
        minimum_width_ = std::min(minimum_width_, widths.data[i]);
    }
    local_anchor_ = cell_id(patch.begin, geometry->global_cells());
  }
  owned_bytes_ = own + route_.owned_bytes();
  return {};
}
Status
ProductParcelAdvance::append(const portable::ExchangeSegment &s) noexcept {
  if (segments_.size() == segment_capacity_)
    return capacity();
  segments_.push_back(s);
  return {};
}
Status ProductParcelAdvance::audit_id(spray::ParcelId id,
                                      portable::Revision revision) noexcept {
  if (ids_.size() == segment_capacity_)
    return capacity();
  portable::ExchangeSegment row;
  row.revision = revision;
  row.global_cell = local_anchor_;
  row.parcel_id = id;
  row.channel = portable::ExchangeChannel::external;
  row.segment_ordinal = UINT64_MAX;
  ids_.push_back(row);
  return {};
}
Status ProductParcelAdvance::ledger(const portable::ExchangeDelta &delta,
                                    const Parcel &parcel,
                                    portable::Revision revision,
                                    portable::ExchangeChannel channel,
                                    std::uint64_t ordinal) noexcept {
  portable::ExchangeSegment row;
  row.revision = revision;
  row.global_cell = local_anchor_;
  row.parcel_id = parcel.parcel.id;
  row.segment_ordinal = ordinal;
  row.channel = channel;
  row.delta = {delta.mass_kg,
               {delta.momentum_kg_m_per_s[0], delta.momentum_kg_m_per_s[1],
                delta.momentum_kg_m_per_s[2]},
               delta.thermochemical_enthalpy_j,
               delta.kinetic_energy_j,
               0};
  return append(row);
}
Status ProductParcelAdvance::inventory(const spray::SprayParcelState &p,
                                       portable::Revision revision) noexcept {
  const auto h =
      spray::detail::evaluate_liquid_enthalpy(asset_, p.temperature_k);
  if (!h.available)
    return invalid();
  if (work_.active) {
    TabEnergy fed;
    if (!storage(asset_, p, 0., 0., fed)) return invalid(10278);
    work_.injection.add(fed);
  }
  portable::ExchangeDelta delta;
  delta.mass_kg = p.droplet_mass_kg * p.multiplicity;
  delta.thermochemical_enthalpy_j = delta.mass_kg * h.liquid_enthalpy_j_per_kg;
  for (unsigned d = 0; d < 3; ++d) {
    delta.momentum_kg_m_per_s[d] = delta.mass_kg * p.velocity_m_per_s[d];
    delta.kinetic_energy_j +=
        .5 * delta.mass_kg * p.velocity_m_per_s[d] * p.velocity_m_per_s[d];
  }
  return ledger(delta, {p, 0, 0, 0}, revision,
                portable::ExchangeChannel::external, UINT64_MAX - 1);
}
Status ProductParcelAdvance::move(const spray::detail::ParcelLocationProvider &location) noexcept {
  Status status;
  for (auto &value : next_) {
    spray::detail::ParcelLocation located;
    status = location.locate(value.parcel.position_m, revision_, located);
    if (!status)
      break;
    value.parcel.owner_global_cell = located.global_cell;
  }
  status = agree(status);
  if (!status)
    return status;
  spray::detail::ParcelMigrationReport report;
  status = migration_.prepare_checked({next_.data(), next_.size()}, location,
                                      revision_, report);
  if (!status)
    return status;
  const auto candidates = migration_.candidates();
  current_.clear();
  if (candidates.size)
    current_.assign(candidates.data, candidates.data + candidates.size);
  return {};
}
Status ProductParcelAdvance::distribute() noexcept {
  spray::detail::ParcelMigrationReport report;
  auto status=migration_.prepare({next_.data(),next_.size()},report);
  if (!status) return status;
  const auto received=migration_.candidates();
  next_.clear();
  for (std::size_t i=0;i<received.size;++i) {
    const auto& value=received.data[i];
    const auto& p=value.parcel;
    if (!blocks_->sites.contains(p.owner_global_cell,p.position_m)) {
      status=invalid(10409);
      break;
    }
    next_.push_back(value);
  }
  return agree(status);
}

Status ProductParcelAdvance::wave(portable::Revision revision, double start,
                                  double duration, std::uint32_t index) noexcept {
  jobs_.clear();
  next_.clear();
  for (const auto &p : current_) jobs_.push_back({p,start,duration});
  const std::uint64_t wave_id = std::uint64_t(index) << 32;
  std::size_t processed=0;
  if (!blocks_) return agree(process(revision,wave_id,processed));

  // Retain current_ until *all* ranks have advanced to the end of this wave.
  // On rejection the caller rolls back its segment, id and breakup ledgers.
  for (std::uint32_t pass=0;pass<=spray::detail::kParcelEventCapacity;++pass) {
    const auto prefix=wave_id | (std::uint64_t(pass)<<16);
    auto status=agree(process(revision,prefix,processed));
    if (!status) return status;
    int transit=0;
    for (const auto& p:next_) {
      if (blocks_->sites.cells().owner(p.parcel.owner_global_cell)!=rank_) {
        transit=1;
        break;
      }
    }
    if (MPI_Allreduce(MPI_IN_PLACE,&transit,1,MPI_INT,MPI_MAX,comm_)!=MPI_SUCCESS)
      return {StatusCode::mpi_failure,10263};
    if (!transit) return {};
    status=distribute();
    if (!status) return status;
    std::size_t finished=0;
    for (auto& value:next_) {
      const double remaining=value.remaining_s;
      if (remaining==0.) {
        next_[finished++]=value;
      } else {
        jobs_.push_back({value,std::max(start,start+duration-remaining),remaining});
      }
    }
    next_.resize(finished);
  }
  return unavailable();
}

Status ProductParcelAdvance::process(portable::Revision revision, std::uint64_t prefix,
                                     std::size_t& processed) noexcept {
  using namespace spray::detail;
  while (!jobs_.empty()) {
    const auto job = jobs_.back();
    jobs_.pop_back();
    if (++processed > segment_capacity_)
      return capacity();
    ParcelEventsInput in;
    in.accepted_parcel = job.value.parcel;
    in.revision = revision;
    in.accepted_auxiliary = {job.value.tab_deformation,
                             job.value.tab_deformation_rate_per_s,
                             job.value.breakup_ordinal, job.value.sgs};
    in.interval = evaporation_ == spray::EvaporationModel::thick_exchange
        ? static_cast<const spray::detail::ParcelIntervalProvider *>(&thick_interval_)
        : &interval_;
    in.geometry = blocks_ ? static_cast<const ParcelEventGeometryProvider*>(blocks_) : &events_;
    in.tab_evolution = tab_enabled_ ? &tab_ : nullptr;
    in.breakup = tab_enabled_ ? &breakup_ : nullptr;
    in.elapsed_offset_s = job.start;
    in.duration_s = job.duration;
    in.initial_substep_s = maximum_step_;
    in.resume_step_s = job.value.next_step_s;
    in.minimum_substep_s = minimum_step_;
    in.relative_tolerance = relative_tolerance_;
    const auto result = integrate_parcel_events(in);
    if (!result.available && result.status == ParcelEventsStatus::minimum_step)
      return {StatusCode::rejected_step,10275};
    if (!result.available)
      return result.status == ParcelEventsStatus::provider_failure ||
                     result.status == ParcelEventsStatus::capacity_exceeded
                 ? unavailable()
                 : invalid(10270 + unsigned(result.status));
    TabEnergy last;
    if (work_.active && !storage(asset_, job.value.parcel, job.value.tab_deformation,
                                 job.value.tab_deformation_rate_per_s, last))
      return invalid(10278);
    for (std::size_t i = 0; i < result.segment_count; ++i) {
      const auto &segment = result.segments[i];

      portable::ExchangeSegment row;
      row.revision = revision;
      row.parcel_id = job.value.parcel.id;
      row.segment_ordinal = prefix | segment.ordinal;
      row.vapor_species_index = asset_.vapor_species_index;
      const auto &e = segment.exchange;
      row.delta = {
          e.parcel_liquid_mass_delta_kg, e.parcel_momentum_delta_kg_m_per_s,
          e.parcel_thermochemical_enthalpy_delta_j,
          e.parcel_kinetic_energy_delta_j, e.thermal_exchange_to_gas_j};
      if (blocks_) {
        if (tab_enabled_) {
          // Telescope surface and deformation work only within the
          // current cell. A face crossing changes the source recipient.
          if (i+1 == result.segment_count ||
              result.segments[i+1].global_cell != segment.global_cell) {
            TabEnergy end;
            if (!storage(asset_, segment.end, segment.tab_deformation,
                         segment.tab_rate_per_s, end)) return invalid(10278);
            const double change = (end.surface_j-last.surface_j) +
                                  (end.deformation_j-last.deformation_j);
            row.delta.mechanical_energy_delta_j += change;
            work_.flight_j += change;
            last = end;
          }
          // Preserve the original per-segment thermal audit before the
          // summed row goes through the ordinary owner and cell audits.
          const auto& d=row.delta;
          const long double h=d.thermochemical_enthalpy_delta_j;
          const long double q=d.thermal_exchange_to_gas_j;
          if (!(std::abs(h+q)<=in.energy_absolute_tolerance_j+
                              relative_tolerance_*(std::abs(h)+std::abs(q))))
            return invalid(10277);
          // A mapped segment deposits entirely in its owning cell.
          // Adjacent flight substeps of one job share a single row.
          if (i && result.segments[i-1].global_cell==segment.global_cell) {
            auto& v=segments_.back().delta;
            v.mass_delta_kg+=d.mass_delta_kg;
            for (int j=0;j<3;++j) v.momentum_delta_kg_m_per_s[j]+=d.momentum_delta_kg_m_per_s[j];
            v.thermochemical_enthalpy_delta_j+=d.thermochemical_enthalpy_delta_j;
            v.mechanical_energy_delta_j+=d.mechanical_energy_delta_j;
            v.thermal_exchange_to_gas_j+=d.thermal_exchange_to_gas_j;
            continue;
          }
        }
        row.global_cell = segment.global_cell;
        row.deposition_weight = 1.;
        const auto status = append(row);
        if (!status) return status;
        continue;
      }
      spray::Vector3 midpoint{};
      for (unsigned d = 0; d < 3; ++d)
        midpoint[d] =
            segment.begin.position_m[d] +
            .5 * (segment.end.position_m[d] - segment.begin.position_m[d]);
      const auto stencil = gas_.stencil(midpoint);
      if (!stencil.succeeded()) return invalid();
      for (std::size_t j = 0; j < stencil.entry_count; ++j) {
        if (!stencil.entries[j].weight)
          continue;
        row.global_cell = stencil.entries[j].global_cell;
        row.deposition_weight = stencil.entries[j].weight;
        const auto status = append(row);
        if (!status)
          return status;
      }
    }
    if (result.physical_outlet) {
      if (work_.active) work_.outlet.add(last);
      const auto status = ledger(result.outlet_inventory, job.value, revision,
                                 portable::ExchangeChannel::outlet,
                                 prefix | (blocks_ ? 0xfffdU : UINT32_C(0xfffffffd)));
      if (!status)
        return status;
    }
    if ((result.wall_exchange.momentum_kg_m_per_s[0] != 0 ||
         result.wall_exchange.momentum_kg_m_per_s[1] != 0 ||
         result.wall_exchange.momentum_kg_m_per_s[2] != 0) ||
        result.wall_exchange.kinetic_energy_j != 0) {
      const auto status = ledger(result.wall_exchange, job.value, revision,
                                 portable::ExchangeChannel::wall,
                                 prefix | (blocks_ ? 0xfffeU : UINT32_C(0xfffffffe)));
      if (!status)
        return status;
    }
    if (result.breakup_requested) {
      const auto &b = result.breakup_budget;
      const double residual = b.surface_energy_increase_j +
                              b.bulk_kinetic_energy_residual_j -
                              b.supplied_deformation_energy_j;
      if (!std::isfinite(residual) ||
          std::abs(residual) >
              in.energy_absolute_tolerance_j +
                  relative_tolerance_ *
                      (std::abs(b.surface_energy_increase_j) +
                       std::abs(b.bulk_kinetic_energy_residual_j) +
                       std::abs(b.supplied_deformation_energy_j)))
        return invalid();
      work_.conversion.deformation_consumed_j += b.supplied_deformation_energy_j;
      work_.conversion.surface_increase_j += b.surface_energy_increase_j;
      work_.conversion.bulk_kinetic_increase_j +=
          b.bulk_kinetic_energy_residual_j;
      work_.conversion.residual_j += residual;
      ++work_.conversion.event_count;
      if (!std::isfinite(work_.conversion.deformation_consumed_j) ||
          !std::isfinite(work_.conversion.surface_increase_j) ||
          !std::isfinite(work_.conversion.bulk_kinetic_increase_j) ||
          !std::isfinite(work_.conversion.residual_j))
        return invalid();
      if (!result.children.available ||
          result.children.child_count >
              parcel_capacity_ - jobs_.size() - next_.size())
        return capacity();
      for (std::size_t child = 0; child < result.children.child_count;
           ++child) {
        Parcel value{result.children.children[child], 0, 0, 0};
        auto status = audit_id(value.parcel.id, revision);
        if (!status)
          return status;
        if (result.children_remaining_duration_s > 0)
          jobs_.push_back({value, job.start + result.advanced_duration_s,
                           result.children_remaining_duration_s});
        else
          next_.push_back(value);
      }
    } else if (!result.parent_removed) {
      if (next_.size() + jobs_.size() >= parcel_capacity_)
        return capacity();
      next_.push_back({result.parcel, result.auxiliary.tab_deformation,
                       result.auxiliary.tab_deformation_rate_per_s,
                       result.auxiliary.breakup_ordinal, result.auxiliary.sgs,
                       result.handoff_remaining_s, result.handoff_step_s});
    }
  }
  return {};
}
Status ProductParcelAdvance::sgs_step(portable::Revision revision,
                                     double duration) noexcept {
  using namespace spray::detail;
  next_.clear();
  for (const auto &retained : current_) {
    // Imported parcels supply a versioned physical history; only injectors
    // initialize births. A missing imported history remains an input error.
    if (retained.sgs.version != 1) return invalid(10264);
    const auto sampled = film_.query(retained.parcel, duration,
                                     ParcelPass::corrector, revision);
    if (sampled.status != portable::Status::success ||
        !sampled.environment.available || !sampled.environment.liquid)
      return unavailable();
    const auto &film = sampled.environment;
    const auto liquid = film.liquid->evaluate(
        {retained.parcel.liquid_material_fingerprint, retained.parcel.temperature_k});
    if (!liquid.succeeded()) return invalid();
    SgsParcelStepInput input;
    input.retained = retained;
    input.revision = revision;
    input.seed = seed_;
    input.duration_s = duration;
    auto &env = input.environment;
    auto status = gas_.sample_sgs(retained.parcel.position_m, revision,
        env.dissipation_m2_per_s3, env.gas_dynamic_viscosity_pa_s);
    if (!status) return status;
    env.gas_velocity_m_per_s = film.gas.gas_velocity_m_per_s;
    env.gas_density_kg_per_m3 = film.far_gas_density_kg_per_m3;
    env.liquid_density_kg_per_m3 = liquid.properties.density_kg_per_m3;
    env.surface_tension_n_per_m = liquid.properties.surface_tension_n_per_m;
    env.liquid_absolute_enthalpy_j_per_kg = film.liquid_absolute_enthalpy_j_per_kg;
    const auto result = advance_sgs_parcel_step(input);
    if (!result.available) return invalid(10265);
    if (result.candidate_count > parcel_capacity_ - next_.size()) return capacity();
    if (result.parent_removed) {
      // The REFERENCE binary law conserves bulk mass/momentum/enthalpy. Surface
      // creation is a separate model diagnostic, as in the audited kernel.
      const auto &b = result.breakup_budget;
      work_.conversion.surface_increase_j += b.surface_energy_increase_j;
      work_.conversion.bulk_kinetic_increase_j += b.bulk_kinetic_energy_residual_j;
      work_.conversion.residual_j += b.surface_energy_increase_j +
                                   b.bulk_kinetic_energy_residual_j;
      ++work_.conversion.event_count;
      if (!std::isfinite(work_.conversion.surface_increase_j) ||
          !std::isfinite(work_.conversion.bulk_kinetic_increase_j) ||
          !std::isfinite(work_.conversion.residual_j)) return invalid();
    }
    for (unsigned i = 0; i < result.candidate_count; ++i) {
      if (result.parent_removed) {
        status = audit_id(result.candidates[i].parcel.id, revision);
        if (!status) return status;
      }
      next_.push_back(result.candidates[i]);
    }
  }
  return {};
}
Status ProductParcelAdvance::prepare(Span<const Parcel> accepted,
                                     Span<Injector *const> injectors,
                                     portable::Revision revision,
                                     double duration, ConstFieldView rho,
                                     ConstFieldView velocity) noexcept {
  discard();
  segments_.clear();
  ids_.clear();
  current_.clear();
  next_.clear();
  waves_ = 0;
  if (comm_ == MPI_COMM_NULL)
    return invalid();
  std::size_t started_injectors = 0;
  work_ = {};
  work_.active = blocks_ && tab_enabled_;
  auto fail = [&](Status s) noexcept {
    discard();
    if (injectors.data)
      for (std::size_t i = 0; i < started_injectors; ++i)
        if (injectors.data[i] && injectors.data[i]->trial_active())
          (void)injectors.data[i]->rollback_trial();
    return s;
  };
  Status local;
  if ((!geometry_ && !blocks_) || accepted.size > parcel_capacity_ ||
      (accepted.size && !accepted.data) ||
      (injectors.size && !injectors.data) || !std::isfinite(duration) ||
      duration <= 0 || revision.algorithm_version != 1 ||
      !revision.input_revision ||
      (!blocks_ && (!gas_.bound_to(revision,duration) ||
                    !valid_cell_view(rho,patch_.cells,0,1,0) ||
                    !valid_cell_view(velocity,patch_.cells,0,3,0))))
    local = invalid();
  auto status = agree(local);
  if (!status)
    return fail(status);
  std::uint64_t clock[]{revision.accepted_step, revision.input_revision, 0},
      low[3]{}, high[3]{};
  std::memcpy(clock + 2, &duration, 8);
  if (MPI_Allreduce(clock, low, 3, MPI_UINT64_T, MPI_MIN, comm_) !=
          MPI_SUCCESS ||
      MPI_Allreduce(clock, high, 3, MPI_UINT64_T, MPI_MAX, comm_) !=
          MPI_SUCCESS)
    return fail({StatusCode::mpi_failure, 10263});
  if (!std::equal(low, low + 3, high))
    return fail(invalid());
  revision_ = revision;
  if (blocks_) blocks_->begin(revision);
  else local = events_.bind_revision(revision);
  if (film_.bind_revision(revision) != portable::Status::success)
    local = invalid();
  double speed=0.;
  if (blocks_) {
    if (local) local = blocks_->inventory({cells_.data(),cells_.size()},speed);
  } else {
    const auto n = geometry_->global_cells();
    std::size_t cell = 0;
    for (int z = 0; z < patch_.cells.z; ++z)
      for (int y = 0; y < patch_.cells.y; ++y)
        for (int x = 0; x < patch_.cells.x; ++x, ++cell) {
          const Int3 p{x, y, z},
              g{x + patch_.begin.x, y + patch_.begin.y, z + patch_.begin.z};
          auto &c = cells_[cell];
          c.global_cell = cell_id(g, n);
          c.volume_m3 = geometry_->x().widths().data[g.x] *
                        geometry_->y().widths().data[g.y] *
                        geometry_->z().widths().data[g.z];
          c.active = gas_.marker().active(p);
          if (!c.active) {
            c.gas_mass_kg = 0;
            c.gas_momentum_kg_m_per_s = {};
            continue;
          }
          c.gas_mass_kg = rho.unchecked(p, 0) * c.volume_m3;
          if (!std::isfinite(c.gas_mass_kg) || c.gas_mass_kg <= 0)
            local = invalid();
          for (unsigned d = 0; d < 3; ++d) {
            const double u = velocity.unchecked(p, d);
            c.gas_momentum_kg_m_per_s[d] = c.gas_mass_kg * u;
            if (!std::isfinite(u))
              local = invalid();
            speed = std::max(speed, std::abs(u));
          }
        }
  }
  for (std::size_t i = 0; i < accepted.size && local; ++i) {
    if (accepted.data[i].parcel.liquid_material_fingerprint !=
        asset_.pack.material_fingerprint) {
      local = invalid();
      break;
    }
    if (work_.active) {
      const auto& v = accepted.data[i];
      TabEnergy initial;
      if (!storage(asset_, v.parcel, v.tab_deformation,
                   v.tab_deformation_rate_per_s, initial)) {
        local = invalid(10278);
        break;
      }
      work_.initial.add(initial);
    }
    next_.push_back(accepted.data[i]);
    local = audit_id(accepted.data[i].parcel.id, revision);
  }
  for (std::size_t i = 0; i < injectors.size && local; ++i) {
    auto *injector = injectors.data[i];
    if (!injector || !injector->configured() || injector->trial_active() ||
        injector->configured_spec().liquid_material_fingerprint !=
            asset_.pack.material_fingerprint) {
      local = invalid();
      break;
    }
    started_injectors = i + 1;
    const auto report = injector->begin_trial(revision.accepted_step, duration);
    if (!report.succeeded() ||
        report.parcel_count > parcel_capacity_ - next_.size()) {
      local = capacity();
      break;
    }
    for (std::size_t j = 0; j < report.parcel_count && local; ++j) {
      Parcel value;
      if (!injector->candidate_at(j, value.parcel)) {
        local = invalid();
        break;
      }
      if (sgs_enabled_)
        value.sgs = spray::detail::initialize_sgs_lineage(
            value.parcel.id, seed_, revision.accepted_step);
      next_.push_back(value);
      local = audit_id(value.parcel.id, revision);
      if (local)
        local = inventory(value.parcel, revision);
    }
  }
  status = agree(local);
  if (!status)
    return fail(status);
  // An injector may own points beyond its gas halo. Use the sealed
  // destinations in both the first lookup and its checked migration.
  if (blocks_) {
    status = distribute();
    if (status) current_.swap(next_);
  } else {
    status = move(injection_);
  }
  if (!status)
    return fail(status);
  for (const auto &p : current_)
    for (double u : p.parcel.velocity_m_per_s)
      speed = std::max(speed, std::abs(u));
  double global_speed = 0;
  if (MPI_Allreduce(&speed, &global_speed, 1, MPI_DOUBLE, MPI_MAX, comm_) !=
      MPI_SUCCESS)
    return fail({StatusCode::mpi_failure, 10263});
  const double initial_wave =
      global_speed > 0
          ? std::min(maximum_step_, .25 * minimum_width_ / global_speed)
          : maximum_step_;
  double ceiling = initial_wave;
  double elapsed = 0;
  while (elapsed < duration) {
    if (waves_ == 2048)
      return fail(capacity());
    double dt = std::min(ceiling, duration - elapsed);
    const auto nsegments = segments_.size(), nids = ids_.size();
    const auto old_work = work_;
    for (;;) {
      if (elapsed + dt <= elapsed)
        return fail(unavailable());
      segments_.resize(nsegments);
      ids_.resize(nids);
      work_ = old_work;
      status = wave(revision, elapsed, dt, waves_);
      if (status)
        break;
      if (status.detail != 10262 || dt / 2 < minimum_step_)
        return fail(status);
      dt /= 2;
    }
    if (blocks_) {
      current_.swap(next_);
    } else {
      status = move(gas_);
      if (!status) return fail(status);
    }
    // Avoid trying the entire remaining interval again after a stiff
    // daughter has forced a collective reduction of the wave duration.
    if (blocks_ && tab_enabled_) ceiling=std::min(initial_wave,2.*dt);
    elapsed += dt;
    ++waves_;
  }
  if (sgs_enabled_) {
    status = agree(sgs_step(revision, duration));
    if (status) status = move(gas_);
    if (!status) return fail(status);
  }
  if (work_.active) {
    for (const auto& v : current_) {
      TabEnergy end;
      if (!storage(asset_, v.parcel, v.tab_deformation, v.tab_deformation_rate_per_s, end)) {
        local = invalid(10278);
        break;
      }
      work_.final.add(end);
    }
    status = agree(local);
    if (!status) return fail(status);
  }
  auto routed = route_.prepare(revision, ids_.data(), ids_.size());
  if (routed != portable::Status::success)
    return fail(invalid(10300 + unsigned(routed)));
  routed = route_.prepare(revision, segments_.data(), segments_.size());
  if (routed != portable::Status::success)
    return fail(invalid(10300 + unsigned(routed)));
  exchange_ =
      batch_->evaluate_routed(revision, cells_.data(), cells_.size(),
                              route_.candidates(), 1e-16, relative_tolerance_);
  status =
      agree(exchange_.available ? Status{}
                                : invalid(10320 + unsigned(exchange_.status)));
  if (!status)
    return fail(status);
  available_ = true;
  return {};
}
} // namespace hundun::detail
