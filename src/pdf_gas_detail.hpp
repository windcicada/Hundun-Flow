// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "chem_phase_detail.hpp"
#include "chem_fuel_detail.hpp"

namespace hundun::detail {
struct CoastBlock;
struct ReactingFields;
struct CoastActivation;
struct ReactingWork;

// One rank-local material workspace. The block owns all flow and PDF
// state. Only the mixture in the current cell is converted to mass units.
class LinkGas;
class PdfGas {
 public:
  GasPhase phase;
  bool molar_limiter{};
  void bind(CoastBlock& a,bool from_profile=false);
  bool viscosity(CoastBlock& a);
  bool react(int p,bool allowed,ReactingFields& fields,float dt,ReactingWork& work,
             const CoastActivation& activation);
  bool refresh(int p,ReactingFields& fields,float* mean,float* variance,
               float& t,float& rho,float& derivative);
  float fraction(const float* q) const;
  const std::vector<double>& source() const noexcept { return delta_; }
  void diagnostics(CoastBlock& a,int step);
 private:
  LinkGas* link_{};
  int species_{}, fields_{}, stride_{}, rank_{};
  std::size_t closure_{};
  FuelMap fuel_;
  std::vector<double> y_, after_, weights_, beta_, delta_;
  std::vector<float> before_;
  double intercept_{}, max_negative_{}, max_aux_{}, max_closed_{}, max_heat_{};
  long long projected_{}, closures_{};
  bool unpack(const float* q,int pitch,bool close);
  bool error(const char* where,int cell,int field,double p,double h) const;
};
} // namespace hundun::detail
