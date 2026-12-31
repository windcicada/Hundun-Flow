// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "chem_material_detail.hpp"
#include "spray_advance_detail.hpp"
#include "spray_history_detail.hpp"
#include "spray_ring_dispatch_detail.hpp"

namespace hundun::detail {
// Both finite-volume drivers supply the same parcel domain. The borrowed
// x-fast region contains owned cells only (1 fluid, 0 solid). Geometry and
// phase remain alive through the last trial. A zero fixed pressure selects
// the local absolute gas pressure for film queries.
struct SprayDomain {
  metric::BlockCloud* blocks{};
  int ranks{}; // communicator size for the original block layout
  PlanFingerprint identity{};
  std::uint64_t maximum_bytes{};
  double fixed_pressure_pa{};
  std::array<bool, 3> periodic{};
  ParcelApertures apertures;
  std::array<bool, 6> walls{};
  Span<const std::uint8_t> region{};
  const ImmersedSurfacePlan *surface{};
  ImmersedFluidSide fluid_side{ImmersedFluidSide::outside};
  bool physical_start{};
};

// Product-owned cold services, ordinary candidate lane and native restart
// participant. Neither this owner nor the portable models commit gas fields.
class ProductSpray {
public:
  Status bind_asset(const SpraySpec&, const std::filesystem::path&,
                    GasPhaseView);
  std::size_t vapor_index() const noexcept {
    return asset_.vapor_species_name.empty() ? SIZE_MAX : asset_.vapor_species_index;
  }
  Status configure_local(const ValidatedModel &,
                         GasPhaseView,
                         const CartesianGeometryPlan &, MeshPatch, int rank,
                         RestartCellRecordsView tcr,
                         const ImmersedSurfacePlan *surface = nullptr,
                         const EBTopology *topology = nullptr,
                         const TransportPlan *transport = nullptr);
  Status configure_domain(const SprayDomain &, const SpraySpec &,
                          GasPhaseView, const CartesianGeometryPlan &,
                          MeshPatch, int rank, RestartCellRecordsView,
                          const TransportPlan *transport = nullptr);
  Status configure_collective(MPI_Comm, Span<const RemoteDonorFieldSpec>);
  Status configure_source_transport(Span<const RemoteDonorFieldSpec>);
  Status exchange_source_transport(Span<FieldView>, RevisionToken boundary,
                                   Span<ThermophysicalGhostAuthority>) noexcept;
  Status prepare(portable::Revision, double duration, double pressure_reference,
                 ConstFieldView density, FieldView pressure, FieldView enthalpy,
                 FieldView velocity,
                 Span<const FieldView> independent,
                 const TurbulencePlan *turbulence = nullptr,
                 ConstFieldView molecular_viscosity = {},
                 ConstFieldView velocity_gradient = {}) noexcept;
  Status prepare_blocks(portable::Revision, double duration,
                        const metric::VaporInventory* inventory = nullptr) noexcept;
  Status stage(RestartCellRecordsView tcr) noexcept;
  Status stage_restore(const RestartImage &) noexcept;
  Status stage_records(std::uint64_t step, RestartCellRecordsView) noexcept;
  Status validate_restored_positions() noexcept;
  Status preflight_commit() const noexcept {
    return history.preflight_commit();
  }
  void commit() noexcept {
    if (enabled()) {
      const auto result = exchange();
      has_exchange_ = result.available;
      accepted_work_ = has_exchange_ ? advance_->tab_work() : TabWork{};
      if (has_exchange_)
        accepted_exchange_ = {result.external, result.gas, result.wall, result.outlet};
      history.commit();
    }
  }
  void discard() noexcept {
    history.discard();
    if (advance_)
      advance_->discard();
  }
  bool enabled() const noexcept { return identity_ != 0; }
  bool sgs_enabled() const noexcept {
    return enabled() && spec_.breakup == SprayBreakupModel::stochastic_sgs;
  }
  PlanFingerprint fingerprint() const noexcept { return identity_; }
  std::uint64_t owned_bytes() const noexcept { return owned_bytes_; }
  RemoteDonorExchangeStats halo_stats() const noexcept {
    auto result = halo_.stats();
    const auto source = source_halo_.stats();
    const auto sgs = sgs_halo_.stats();
    result.received_cells += source.received_cells;
    result.supplied_cells += source.supplied_cells;
    result.bytes_per_exchange += source.bytes_per_exchange;
    result.peer_messages += source.peer_messages;
    result.received_cells += sgs.received_cells;
    result.supplied_cells += sgs.supplied_cells;
    result.bytes_per_exchange += sgs.bytes_per_exchange;
    result.peer_messages += sgs.peer_messages;
    return result;
  }
  portable::ExchangeBatchReport exchange() const noexcept {
    return advance_ ? advance_->exchange() : portable::ExchangeBatchReport{};
  }
  const TabWork& tab_work() const noexcept { return accepted_work_; }
  Status observe(spray::Observer&) const;
  ProductSprayHistory history;

private:
  bool has_exchange_{};
  spray::ExchangeSample accepted_exchange_{};
  TabWork accepted_work_{};
  Status agree(Status) const noexcept;
  Status bind_restore(Status, std::uint64_t) noexcept;
  static Status invalid() noexcept { return {StatusCode::invalid_plan, 10340}; }
  MPI_Comm comm_{MPI_COMM_NULL};
  int rank_{};
  PlanFingerprint identity_{};
  std::uint64_t owned_bytes_{}, maximum_bytes_{}, local_bytes_{};
  const CartesianGeometryPlan *geometry_{};
  metric::BlockCloud* blocks_{};
  MeshPatch patch_{};
  const ImmersedSurfacePlan *surface_{};
  std::vector<double> fluid_mask_storage_;
  FieldView fluid_mask_{};
  SpraySpec spec_;
  double fixed_pressure_{};
  spray::detail::LiquidAsset asset_;
  ProductParcelGas gas_;
  std::unique_ptr<spray::detail::RingDispatch> ring_;
  ProductParcelGeometry events_;
  std::unique_ptr<ProductSprayTransport> transport_;
  std::unique_ptr<spray::detail::FilmEnvironmentBridge> film_;
  std::vector<std::unique_ptr<ProductSprayHistory::Injector>> injectors_;
  std::vector<ProductSprayHistory::Injector *> injector_views_;
  std::unique_ptr<ProductParcelAdvance> advance_;
  std::array<bool, 3> periodic_{};
  std::vector<GlobalCellId> halo_cells_;
  std::vector<Int3> halo_indices_;
  std::vector<FieldView> halo_views_;
  std::vector<ConstFieldView> species_views_;
  RemoteDonorExchangePlan halo_;
  RemoteDonorExchangePlan source_halo_;
  RemoteDonorExchangePlan sgs_halo_;
  std::vector<double> sgs_storage_;
  FieldView sgs_view_{};
  bool source_halo_bound_{};
  spray::detail::ParcelMigrationPlan restore_migration_;
  portable::Revision revision_{};
};
} // namespace hundun::detail
