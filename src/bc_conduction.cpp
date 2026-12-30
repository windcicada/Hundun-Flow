// SPDX-License-Identifier: Apache-2.0
#include "bc_conduction_detail.hpp"
#include "mesh.hpp"

#include <cmath>

namespace hundun::detail {

Status SolidHeat::bind(const CartesianGeometryPlan& geometry, const MeshPatch& patch,
                       std::size_t species) {
  if (!species) return {StatusCode::invalid_case, 10531U};
  mass_.resize(species-1);
  const auto b=patch.begin, n=patch.cells;
  const auto xy=std::size_t(n.x)*n.y;
  const Span<const double> w[]{geometry.x().widths(),geometry.y().widths(),geometry.z().widths()};
  contacts_.resize(walls.faces.size());
  for (std::size_t i=0; i<contacts_.size(); ++i) {
    const auto key=walls.faces[i].key;
    const auto j=key/6, d=key%6/2;
    const Int3 c{int(j%n.x),int(j/n.x%n.y),int(j/xy)};
    const double h[]{w[0].data[c.x+b.x],w[1].data[c.y+b.y],w[2].data[c.z+b.z]};
    const double area=h[(d+1)%3]*h[(d+2)%3];
    contacts_[i]={c,area,.5*h[d],area*h[d]};
  }
  return {};
}

Status SolidHeat::evaluate(const TransportPlan& transport, ConstFieldView temperature,
                           Span<const PrimitiveHistory> mass) noexcept {
  if (!temperature.base || mass_.size()!=mass.size) return {StatusCode::invalid_plan,10532U};
  for (auto& z:walls.zones) z.heat_w=0.;
  for (std::size_t i=0; i<contacts_.size(); ++i) {
    auto& link=contacts_[i];
    auto& zone=walls.zones[walls.faces[i].region];
    for (std::size_t k=0; k<mass.size; ++k)
      mass_[k]=mass.data[k].trial.unchecked(link.cell,0);
    MolecularTransportState state;
    auto status=transport.evaluate(zone.temperature_k,{mass_.data(),mass_.size()},state);
    if (!status) return status;
    const auto q=wall_conduction(state.conductivity,link.distance,
        temperature.unchecked(link.cell,0),zone.temperature_k);
    link.watts=link.area*q.inward_w_m2;
    link.slope=link.area*q.conductance;
    if (!std::isfinite(link.watts) || !std::isfinite(link.slope) || !(link.slope>0.))
      return {StatusCode::numerical_failure,10533U};
    zone.heat_w+=link.watts;
  }
  return {};
}

void SolidHeat::assemble(FieldView residual, FieldView diagonal, ConstFieldView cp,
                         double response) const noexcept {
  // The cross-solid Cartesian face is removed by the IBM operation.
  // Only the imposed heat remains, with dT/dh = 1/cp at fixed composition.
  for (const auto& f:contacts_) {
    residual.unchecked(f.cell,0)-=f.watts;
    diagonal.unchecked(f.cell,0)+=response*f.slope/cp.unchecked(f.cell,0);
  }
}

void SolidHeat::add_rate(FieldView rate) const noexcept {
  for (const auto& f:contacts_) rate.unchecked(f.cell,0)+=f.watts/f.volume;
}

double SolidHeat::power() const noexcept {
  double value{};
  for (const auto& z:walls.zones) value+=z.heat_w;
  return value;
}

std::size_t SolidHeat::bytes() const noexcept {
  return contacts_.capacity()*sizeof(Contact) + mass_.capacity()*sizeof(double) +
         walls.faces.capacity()*sizeof(WallFace) + walls.zones.capacity()*sizeof(WallHeat);
}

}  // namespace hundun::detail
