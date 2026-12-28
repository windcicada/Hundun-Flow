// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "data_driver_detail.hpp"

namespace hundun::plan_detail {

// Only the independent species are passed to the EOS. The corresponding
// transported scalar array may also contain passive scalars on uniform starts.
struct InitialGas {
  double temperature{}, enthalpy{}, heat_capacity{};
  ThermoState thermo;
  MolecularTransportState transport;
  Span<const double> scalars{};
  double diffusivity() const noexcept { return transport.conductivity / heat_capacity; }
};

template<class Product>
Status initial_gas(Product& p, const DriverInitialState& start, double temperature,
                   Span<const double> species, Span<const double> scalars,
                   InitialGas& g) noexcept {
  g.temperature = temperature;
  g.scalars = scalars;
  double gas_constant{};
  Status status = p.thermodynamics.mixture_enthalpy(
      temperature, species, g.enthalpy, g.heat_capacity, gas_constant);
  if (status)
    status = p.thermodynamics.evaluate(start.pressure_reference, g.enthalpy,
                                       species, start.velocity, g.thermo, temperature);
  if (status) status = p.transport.evaluate(temperature, species, g.transport);
  if (!status) return status;
  const auto positive = [](double x) { return std::isfinite(x) && x > 0.; };
  if (!positive(g.thermo.rho) || !positive(g.thermo.drho_dp_hY) ||
      !positive(-g.thermo.drho_dh_pY) || !positive(g.transport.viscosity) ||
      !positive(g.transport.conductivity) || !positive(g.heat_capacity))
    return {StatusCode::numerical_failure, kProductInput};
  return {};
}

template<class Product>
Status initial_regions(const Product& p, const DriverInitialState& start,
                       std::uint64_t& signature) noexcept {
  const auto regions = start.regions;
  if (regions.size == 0) return {};
  constexpr Status invalid{StatusCode::invalid_case, kProductInput};
  if (!regions.data || regions.size > 256 || p.esf.enabled() ||
      (!p.material && !p.reaction.interval_enabled())) return invalid;
  for (const auto role : p.fields.scalar_roles)
    if (role != TransportedScalarRole::species) return invalid;
  signature = detail::product_mix(signature, regions.size);
  for (std::size_t i = 0; i < regions.size; ++i) {
    const auto& r = regions.data[i];
    const auto l = r.lower, h = r.upper;
    if (l.x < 0 || l.y < 0 || l.z < 0 || l.x >= h.x || l.y >= h.y || l.z >= h.z ||
        std::size_t(h.x) > p.geometry.x().widths().size ||
        std::size_t(h.y) > p.geometry.y().widths().size ||
        std::size_t(h.z) > p.geometry.z().widths().size ||
        !std::isfinite(r.temperature) || r.temperature <= 0. ||
        r.transported_scalars.size() != start.transported_scalars.size) return invalid;
    for (std::size_t j = 0; j < i; ++j) {
      const auto a = regions.data[j].lower, b = regions.data[j].upper;
      if (l.x < b.x && h.x > a.x && l.y < b.y && h.y > a.y &&
          l.z < b.z && h.z > a.z) return invalid;
    }
    for (auto q : {l.x,l.y,l.z,h.x,h.y,h.z}) signature = detail::product_mix(signature, q);
    signature = detail::product_mix(signature, product_double_bits(r.temperature));
    for (const auto y : r.transported_scalars) {
      if (!std::isfinite(y) || y < 0. || y > 1.) return invalid;
      signature = detail::product_mix(signature, product_double_bits(y));
    }
  }
  return {};
}

// Populate clipped portions of each box, including MPI ghosts. Extension at
// physical edges seeds only the owner's exterior before boundary resolution.
struct InitialBoxes {
  std::array<InitialGas, 256> gas{};
  Span<const DriverInitialRegion> regions{};
  Int3 begin{};
  std::array<std::int64_t,3> cells{};
  std::array<bool,3> periodic{};

  template<class Product>
  Status prepare(Product& p, const DriverInitialState& start) noexcept {
    regions = start.regions;
    if (regions.size == 0) return {};
    begin = p.patch.begin;
    cells = {std::int64_t(p.geometry.x().widths().size),
             std::int64_t(p.geometry.y().widths().size),
             std::int64_t(p.geometry.z().widths().size)};
    for (int d = 0; d < 3; ++d) {
      const BoundaryFacePlan* face = nullptr;
      if (!p.boundary.face(static_cast<CartesianFace>(2*d), face) || !face)
        return {StatusCode::invalid_plan, kProductBinding};
      periodic[d] = face->periodic;
    }
    for (std::size_t i = 0; i < regions.size; ++i) {
      const auto& r = regions.data[i];
      const Span<const double> species{r.transported_scalars.data(),r.transported_scalars.size()};
      const auto status = initial_gas(p, start, r.temperature, species, species, gas[i]);
      if (!status) return status;
    }
    return {};
  }

  template<class Property>
  void overlay(FieldView field, Property value) const noexcept {
    for (std::size_t i = 0; i < regions.size; ++i)
      fill(field, regions.data[i], value(gas[i]));
  }

  void fill(FieldView field, const DriverInitialRegion& r, double q) const noexcept {
    using I = std::int64_t;
    const I offset[]{begin.x,begin.y,begin.z};
    const I halo[]{field.ghosts.x,field.ghosts.y,field.ghosts.z};
    const I size[]{field.interior.x,field.interior.y,field.interior.z};
    const I lower[]{r.lower.x,r.lower.y,r.lower.z}, upper[]{r.upper.x,r.upper.y,r.upper.z};
    const auto visit = [&](int d, auto action) {
      const auto n = cells[d];
      const I extent = periodic[d] ? (halo[d]+n-1)/n : 0;
      for (I image = -extent; image <= extent; ++image) {
        const I l = lower[d] - (!periodic[d] && lower[d]==0 ? halo[d] : 0);
        const I h = upper[d] + (!periodic[d] && upper[d]==n ? halo[d] : 0);
        const I first = std::max(-halo[d], l + image*n - offset[d]);
        const I last = std::min(size[d]+halo[d], h + image*n - offset[d]);
        if (first < last) action(int(first), int(last));
      }
    };
    visit(2,[&](int z0,int z1) {
      visit(1,[&](int y0,int y1) {
        visit(0,[&](int x0,int x1) {
          for (int z=z0; z<z1; ++z) for (int y=y0; y<y1; ++y)
            for (int x=x0; x<x1; ++x) field.unchecked({x,y,z},0) = q;
        });
      });
    });
  }
};
}  // namespace hundun::plan_detail
