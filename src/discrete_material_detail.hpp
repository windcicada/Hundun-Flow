// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <vector>

namespace hundun::detail {

// Intensive coordinates which are linear in feed mass fractions during
// translation at a common velocity and pressure. The energy coordinate
// excludes linear species references but includes unresolved energy.
struct MaterialPoint {
  double gas, thermal, sensible; // R (J/kg/K), p/rho and e-e_ref(Y) (J/kg)
};

struct MaterialCell {
  double rho;
  MaterialPoint point;
};

struct MaterialSlope {
  double density, fraction; // contact wave kg/m^3, multiplier for rho_f dY
  double lower, upper;     // remaining energy increment (J/m^3)
};

// Two independent weights on the contact parts of the adjacent jumps.
// The same weights multiply every species, density and internal energy.
struct ContactJump {
  double density,gas,energy;
};
struct ContactPair {
  double back,ahead;
};

// The supports are fixed at setup. Their admissible ranges grow locally
// with the stencil after physical compression, diffusion or reaction.
class MaterialBounds {
 public:
  void prepare(const std::vector<MaterialPoint>&);
  bool empty() const noexcept {return planes.empty();}
  bool limit(const MaterialCell& back,const MaterialCell& center,const MaterialCell& ahead,
             double wave,double density,double extent,double composition,MaterialSlope&);
  // Coupled direction for compositions which cannot be recovered from R.
  void start_pair(ContactPair density,double wave,double rho,double extent);
  void species(ContactPair partial,double low,double high);
  ContactPair finish_pair(const MaterialCell& back,const MaterialCell& center,
                          const MaterialCell& ahead,ContactJump left,ContactJump right);
 private:
  struct Plane {double mass, gas, thermal, energy;};
  struct Line {double base, slope;};
  struct Slab {double density, fraction, radius;};
  std::vector<ContactPair> polygon,vertices;
  ContactPair slopes{};
  double plus{},minus{};
  void bound(double,double,double);
  static double allowance(Plane,const MaterialCell&,const MaterialCell&,const MaterialCell&);
  std::vector<Plane> planes;
  std::vector<Line> low,high;
  std::vector<Slab> heat;
};
}  // namespace hundun::detail
