// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include <algorithm>
#include <array>
#include <cmath>

namespace hundun::v04::detail {

// The paired CPU code evaluates Arrhenius exponentials in pairs, then
// calls scalar exp for the unpaired reaction and its equilibrium constant.
#if defined(__GLIBC__) && defined(__x86_64__) && defined(__SSE2__)
using JlPack = double __attribute__((vector_size(16)));
extern "C" JlPack jl_exp(JlPack) asm("_ZGVbN2v_exp");
inline constexpr bool jl_vector_math = true;
#else
inline constexpr bool jl_vector_math = false;
#endif

// JL4 with separate forward and reverse hydrogen oxidation channels.
// Order: CH4, O2, CO2, CO, H2O, H2, N2. Transport and kinetic molecular
// weights [kg/kmol] come from distinct tables in the paired mechanism.
struct JlMechanism {
  struct Species {
    double weight, split;
    std::array<double,7> low, high;  // NASA7, low branch includes split
  };
  struct Reaction {
    double a, b, ta;  // mol, cm, s; activation temperature [K]
  };

  std::array<double,7> weight;
  std::array<Species,7> species;
  std::array<Reaction,5> reaction;
};

// Temperature [K] and density [kg/m^3] are held for one reaction interval.
// The mechanism must outlive the interval. Evaluate the rate constants once.
struct JlRates {
  const JlMechanism& mechanism;
  double density;  // g/cm^3
  std::array<double,5> forward;
  double reverse;  // reverse water-gas shift

  JlRates(const JlMechanism& m, double t, double rho) noexcept
      : mechanism(m), density(rho*1.e-3) {
    const double log_t = std::log(t);
    const auto exponent = [&](unsigned j) {
      const auto& r = m.reaction[j];
      return r.b*log_t-r.ta/t;
    };
    unsigned r = 0;
#if defined(__GLIBC__) && defined(__x86_64__) && defined(__SSE2__)
    for (; r+1<forward.size(); r+=2) {
      const JlPack e = jl_exp(JlPack{exponent(r),exponent(r+1)});
      forward[r] = m.reaction[r].a*e[0];
      forward[r+1] = m.reaction[r+1].a*e[1];
    }
#endif
    for (; r<forward.size(); ++r)
      forward[r] = m.reaction[r].a*std::exp(exponent(r));
    const double t2 = t*t;
    const std::array<double,5> basis{log_t-1., t/2., t2/6., t2*t/12., t2*t2/20.};
    auto potential = [&](unsigned j) {
      const auto& species = m.species[j];
      const auto& a = t > species.split ? species.high : species.low;
      double sum = 0.;
      for (unsigned i=0; i<basis.size(); ++i) sum += basis[i]*a[i];
      return sum+a[6]-a[5]/t;  // -G/(RT)
    };
    // CO + H2O <=> CO2 + H2 has zero change in total mole number.
    const double log_k = -potential(3)-potential(4)+potential(2)+potential(5);
    const double k = std::exp(std::min(log_k,std::log(1.e300)));
    reverse = forward[4]/std::max(1.e-300,k);
  }

  // Signed continuation through zero for sublinear powers in Newton trials.
  static double power(double c, double order) noexcept {
    constexpr double eps = 1.e-14;  // mol/cm^3
    if (c >= eps) return std::pow(c,order);
    return c*std::pow(eps,order-1.)*(2.-order+(order-1.)*std::max(c,0.)/eps);
  }

  // y [kmol/kg] is the evolving trial vector. rhs is in kmol/(kg s).
  void operator()(const double* y, double* rhs) const noexcept {
    enum : unsigned { ch4, o2, co2, co, h2o, h2, n2 };
    std::array<double,6> c;
    for (unsigned j=0; j<c.size(); ++j) {
      const double mass = y[j]*mechanism.weight[j];
      const double fraction = j==ch4 || j==h2 ? mass : std::max(mass,0.);
      c[j] = density*fraction/mechanism.species[j].weight;
    }

    const double oxidation = forward[0]*power(c[ch4],.5)*std::pow(c[o2],1.25);
    const double reforming = forward[1]*c[ch4]*c[h2o];
    const double water = forward[2]*power(c[h2],.25)*std::pow(c[o2],1.5);
    const double split = forward[3]*c[h2o]*c[o2]*std::pow(std::max(c[h2],1.e-12),-.75);
    const double shift = forward[4]*c[co]*c[h2o]-reverse*c[co2]*c[h2];

    // Retain separate reactant/product additions for hydrogen dissociation:
    // H2O + O2 + H2 -> 2 H2 + 1.5 O2. Simplification changes roundoff.
    // Accumulation starts from positive zero even for signed trial inputs.
    rhs[ch4] = (0.-reforming-oxidation)/density;
    rhs[o2] = (0.-.5*oxidation-.5*water-split+1.5*split)/density;
    rhs[co2] = (0.+shift)/density;
    rhs[co] = (0.-shift+reforming+oxidation)/density;
    rhs[h2o] = (0.-reforming-shift+water-split)/density;
    rhs[h2] = (0.+3.*reforming+shift+2.*oxidation-water-split+2.*split)/density;
    rhs[n2] = 0.;
  }
};

}  // namespace hundun::v04::detail
