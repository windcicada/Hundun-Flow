// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "spray.hpp"
#include "supersonic.hpp"

#include <vector>

struct yyjson_val;
namespace hundun::detail {
struct GasCase;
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
  std::uint64_t seed{};
  bool tab{};
  std::vector<GasDrop> initial;
  struct Nozzle {
    spray::Vector3 centre{},velocity{};
    double radius{},diameter{},temperature{};
    int count{};
  } jet;
  double liquid_h(double t) const {return enthalpy+heat_capacity*(t-temperature);}
  double mass(double diameter) const;
  DropBalance totals(const GasDrop&) const;
  GasDrop inject(std::uint64_t step,int ordinal,double dt) const;
};
struct DropResult {
  GasDrop active[2];
  int count{};
  DropBalance gas{};
  double reach[3]{};
};
bool read_spray(yyjson_val*,GasCase&);
bool advance_drop(GasCase&,const GasDrop&,const GasConserved&,const GasRecovery&,
                  double dt,std::uint64_t step,std::vector<double>& pure,DropResult&);
}  // namespace hundun::detail
