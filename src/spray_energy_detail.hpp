// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "spray.hpp"
#include "spray_parcel_detail.hpp"
#include "spray_exchange_batch_detail.hpp"
#include "evap_heat_detail.hpp"
#include <filesystem>
#include <memory>
#include <optional>
#include "supersonic.hpp"

#include <vector>

struct yyjson_val;
namespace hundun { struct SpraySpec; }
namespace hundun::spray::detail { struct LiquidAsset; class ParcelEventGeometryProvider; }

namespace hundun::detail {
struct GasCase;
class FilmCell;

struct GasDrop {
  spray::SprayParcelState state;
  double deformation{},rate{};
  std::uint64_t generation{};
};
using DropBalance=std::array<double,5>; // kg, kg m/s (3), J

struct GasSpray {
  int vapor{-1};
  double density{},heat_capacity{},tension{},viscosity{};
  double temperature{},latent{},saturation{},enthalpy{},cfl{};
  double max_exchange_step_s{};
  std::uint64_t seed{};
  bool tab{};
  std::vector<GasDrop> initial;
  // A bound liquid uses the same mass schedule and caloric datum as
  // the pressure solver. The legacy disk injector remains independent.
  std::vector<spray::detail::InjectorSpec> injectors;
  std::size_t capacity{};
  std::optional<spray::detail::PhaseHeat> heat;
  std::shared_ptr<FilmCell> film;
  double minimum_k{}, maximum_k{};
  struct Nozzle {
    spray::Vector3 centre{},velocity{};
    double radius{},diameter{},temperature{};
    int count{};
  } jet;
  double liquid_h(double t) const {
    return heat ? heat->liquid_enthalpy(t) : enthalpy+heat_capacity*(t-temperature);
  }
  std::uint64_t material() const {
    return injectors.empty() ? std::uint64_t(vapor+1) : injectors.front().liquid_material_fingerprint;
  }
  double mass(double diameter) const;
  DropBalance totals(const GasDrop&) const;
  GasDrop inject(std::uint64_t step,int ordinal,double dt) const;
};
struct DropResult {
  // Capacity is retained across all origins of a trial.
  std::vector<GasDrop> active;
  const spray::detail::ParcelEventGeometryProvider* geometry{};
  DropBalance gas{},escaped{},wall{}; // wall impulse is into the liquid
  std::size_t departed{};
  double reach[3]{};
  // These accumulate over one trial, and are discarded on retry.
  std::size_t segments{}, evaporated{};
  portable::BreakupEnergyLedger conversion{};
};
void bind_cell_film(GasCase&, const SpraySpec&, const spray::detail::LiquidAsset&);
bool advance_cell_film(FilmCell&,const GasCase&,const GasDrop&,const GasRecovery&,
                       double dt,std::uint64_t step,DropResult&);
bool read_spray(yyjson_val*,GasCase&,const std::filesystem::path&);
bool advance_drop(GasCase&,const GasDrop&,const GasConserved&,const GasRecovery&,
                  double dt,std::uint64_t step,std::vector<double>& pure,DropResult&);
}  // namespace hundun::detail
