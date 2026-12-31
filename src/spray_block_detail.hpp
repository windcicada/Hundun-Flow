// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "chem_material_detail.hpp"
#include "spray_exchange_batch_detail.hpp"
#include "spray_film_bridge_detail.hpp"
#include "spray_sites_detail.hpp"
#include "spray_vapor_detail.hpp"
#include "supersonic_flux.hpp"

namespace hundun::detail::metric {
struct Selection;

// Both finite-volume algorithms supply the same cell state at the exchange
// stage. Sampling and deposition use the cell that owns each time segment.
class BlockCloud final : public spray::detail::ParcelGasStateProvider,
                         public spray::detail::ParcelEventGeometryProvider {
public:
  BlockSites sites;
  Status attach(const Selection&,const std::vector<GasFace>&,GasPhaseView,
                bool reversible=false) noexcept;
  bool reversible() const noexcept { return reversible_; }
  void begin(portable::Revision r) noexcept { revision_=r; }
  Status inventory(Span<portable::ExchangeCell>,double& max_speed,
                   std::size_t vapor,const VaporInventory*) const noexcept;
  spray::detail::ParcelEventQueryReport query(
      const spray::SprayParcelState&,const spray::SprayParcelState&,double,double,
      spray::detail::ParcelPass,portable::Revision) const noexcept override;
  spray::detail::ParcelGasSample sample(
      const spray::SprayParcelState&,double,spray::detail::ParcelPass,
      portable::Revision,double*,std::size_t) const noexcept override;
private:
  const Selection* ports_{};
  const std::vector<GasFace>* face_{};
  GasPhaseView phase_{};
  bool reversible_{};
  portable::Revision revision_{};
};
}  // namespace hundun::detail::metric
