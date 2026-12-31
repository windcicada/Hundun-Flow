// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "spray_step_events_detail.hpp"
#include "spray_gas_detail.hpp"
#include "spray_exchange_owner_detail.hpp"
#include "spray_parcel_detail.hpp"
#include "spray_sgs_step_detail.hpp"
#include "spray_work_detail.hpp"
#include <memory>

namespace hundun::detail {
namespace metric { class BlockCloud; struct VaporInventory; }
// One native gas attempt owns the publication decision. This lane only builds
// ordinary parcel/source candidates and stages the borrowed injectors. Its gas
// sampler must already be bound to accepted MeanState with complete Halo.
class ProductParcelAdvance {
public:
  using Parcel = spray::detail::ParcelMigrationValue;
  using Injector = spray::detail::DeterministicInjector;
  ProductParcelAdvance(ProductParcelGas &gas, ProductParcelGeometry &geometry,
                       const spray::detail::LiquidAsset &asset,
                       spray::detail::FilmEnvironmentBridge &film,
                       const spray::detail::ParcelLocationProvider *injection = nullptr)
      : gas_(gas), injection_(injection ? *injection : gas), events_(geometry), asset_(asset), film_(film),
        interval_(film), thick_interval_(film), tab_(film), breakup_(film, 2) {}
  Status configure(MPI_Comm, const CartesianGeometryPlan &, MeshPatch,
                   const SpraySpec &, std::uint64_t maximum_bytes) noexcept;
  Status configure(MPI_Comm comm, metric::BlockCloud& cloud, const SpraySpec& spec,
                   std::uint64_t budget) noexcept {
    return setup(comm,nullptr,&cloud,{},spec,budget);
  }
  Status prepare(Span<const Parcel>, Span<Injector *const>, portable::Revision,
                 double duration_s, ConstFieldView density,
                 ConstFieldView velocity,
                 const metric::VaporInventory* vapor = nullptr) noexcept;
  Span<const Parcel> parcels() const noexcept {
    return available_ ? Span<const Parcel>{current_.data(), current_.size()}
                      : Span<const Parcel>{};
  }
  portable::ExchangeBatchReport exchange() const noexcept {
    return available_ ? exchange_ : portable::ExchangeBatchReport{};
  }
  portable::BreakupEnergyLedger breakup_energy() const noexcept {
    return available_ ? work_.conversion : portable::BreakupEnergyLedger{};
  }
  TabWork tab_work() const noexcept { return available_ ? work_ : TabWork{}; }
  void discard() noexcept {
    available_ = false;
    route_.discard();
    migration_.discard();
  }
  std::uint64_t owned_bytes() const noexcept { return owned_bytes_; }
  std::uint32_t waves() const noexcept { return waves_; }

private:
  struct Job {
    Parcel value;
    double start{}, duration{};
  };
  Status setup(MPI_Comm, const CartesianGeometryPlan*, metric::BlockCloud*, MeshPatch,
               const SpraySpec&, std::uint64_t) noexcept;
  Status process(portable::Revision, std::uint64_t prefix, std::size_t& processed) noexcept;
  Status distribute() noexcept;
  metric::BlockCloud* blocks_{};
  Status agree(Status) noexcept;
  Status move(const spray::detail::ParcelLocationProvider &) noexcept;
  Status wave(portable::Revision, double start, double duration,
              std::uint32_t index) noexcept;
  Status sgs_step(portable::Revision, double duration) noexcept;
  Status append(const portable::ExchangeSegment &) noexcept;
  Status audit_id(spray::ParcelId, portable::Revision) noexcept;
  Status inventory(const spray::SprayParcelState &,
                   portable::Revision) noexcept;
  Status ledger(const portable::ExchangeDelta &, const Parcel &,
                portable::Revision, portable::ExchangeChannel,
                std::uint64_t ordinal) noexcept;
  ProductParcelGas &gas_;
  const spray::detail::ParcelLocationProvider &injection_;
  ProductParcelGeometry &events_;
  const spray::detail::LiquidAsset &asset_;
  spray::detail::FilmEnvironmentBridge &film_;
  spray::detail::FixedAsParcelIntervalProvider interval_;
  spray::detail::FixedThickParcelIntervalProvider thick_interval_;
  spray::EvaporationModel evaporation_{spray::EvaporationModel::abramzon_sirignano};
  spray::detail::FixedTabEvolutionProvider tab_;
  spray::detail::FixedTabEventBreakupProvider breakup_;
  MPI_Comm comm_{MPI_COMM_NULL};
  int rank_{};
  const CartesianGeometryPlan *geometry_{};
  MeshPatch patch_{};
  std::size_t parcel_capacity_{}, segment_capacity_{};
  double maximum_step_{}, minimum_step_{}, relative_tolerance_{},
      minimum_width_{};
  bool tab_enabled_{}, sgs_enabled_{}, available_{};
  std::uint64_t seed_{};
  std::uint64_t owned_bytes_{}, local_anchor_{};
  std::uint32_t waves_{};
  portable::Revision revision_{};
  std::vector<Parcel> current_, next_;
  std::vector<Job> jobs_;
  std::vector<portable::ExchangeSegment> segments_, ids_;
  std::vector<portable::ExchangeCell> cells_;
  spray::detail::ParcelMigrationPlan migration_;
  portable::OwnerExchangeRoutingPlan route_;
  std::unique_ptr<portable::ExchangeWorkspace> batch_;
  portable::ExchangeBatchReport exchange_{};
  TabWork work_{};
};
} // namespace hundun::detail
