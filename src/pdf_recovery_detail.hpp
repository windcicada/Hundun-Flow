// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace hundun::detail {

// Reference PDF states use specific moles [kmol/kg], followed by signed
// enthalpy [J/kg]. They must not be aliased to a mass-fraction checkpoint.
struct PdfSpecies {
  double split;
  std::array<double, 6> low, high;  // NASA7 enthalpy terms
};

template<std::size_t Species, std::size_t Fields>
struct PdfRecovery {
  static_assert(Species > 0 && Fields > 0);
  using Scalar = std::array<float, Species + 1>;
  using Ensemble = std::array<Scalar, Fields>;

  struct Carrier {
    float density, temperature;
    Scalar mean;
  };

  std::array<PdfSpecies, Species> table;
  double gas_constant;  // J/(kmol K), from the reference mechanism
  double minimum_temperature;
  double maximum_temperature{6000.};
  bool table_only{}; // Reject an infeasible enthalpy instead of replacing it.

  // Save at the moment evaluation, before applying the next inlet update.
  static Scalar moment(const Ensemble& fields) noexcept {
    Scalar mean{};
    for (const auto& field : fields)
      for (std::size_t j=0; j<=Species; ++j) mean[j]+=field[j];
    for (std::size_t j=0; j<Species; ++j)
      mean[j]=std::max(mean[j]/float(Fields), 0.f);
    mean[Species]/=float(Fields);
    return mean;
  }

  // Only after the residual scales have used the incoming field zero.
  static void reset_auxiliary(const Scalar& saved, Scalar& current,
                              Scalar& history) noexcept {
    current=saved;
    history=saved;
  }

  // Regular fluid cells. Return false for the unpaired fallback branches.
  // The thermodynamic inversion is double precision. Field storage, the
  // reciprocals and the ordered ensemble reductions use single precision.
  bool recover(const Ensemble& fields, double pressure, Carrier& out) const noexcept {
    if (!(pressure>0 && gas_constant>0 && minimum_temperature>0)) return false;
    float volume=0, weighted=0;
    for (const auto& field : fields) {
      float rho{}, temperature{};
      if (!invert(field, pressure, rho, temperature)) return false;
      volume+=1.f/rho;
      weighted+=temperature/rho;
    }
    const float rho=float(Fields)/volume;
    const float temperature=rho*weighted/float(Fields);
    if (!(rho>1.e-6f && temperature>0 && std::isfinite(rho) &&
          std::isfinite(temperature))) return false;
    out={rho,temperature,moment(fields)};
    return true;
  }

  // Shared by the per-field refresh and the ensemble recovery.
  template<class State,class Real>
  bool invert(const State& field, double pressure, Real& density,
              Real& temperature) const noexcept {
    std::array<double,Species> q{};
    double total=0;
    for (std::size_t j=0; j<Species; ++j) {
      q[j]=std::max(double(field[j]),0.);
      total+=q[j];
    }
    if (!(total>1.e-30)) return false;
    double lo=minimum_temperature,hi=maximum_temperature;
    double t=table_only ? std::max(300.,lo) : 300.;
    for (unsigned iteration=0; iteration<200; ++iteration) {
      if (!(t>=minimum_temperature && t<=maximum_temperature)) return false;
      std::array<double,6> a{};
      for (std::size_t j=0; j<Species; ++j) {
        const auto& row=table[j];
        const auto& coeff=t>row.split ? row.high : row.low;
        for (std::size_t k=0; k<a.size(); ++k) a[k]+=coeff[k]*q[j];
      }
      double h=t*a[4]/5, cp=a[4];
      for (int k=4; k>0; --k) {
        h=(a[k-1]/k+h)*t;
        cp=a[k-1]+cp*t;
      }
      if (!(std::abs(cp)>1.e-60)) return false;
      const double delta=(field[Species]/gas_constant-(h+a[5]))/cp;
      if (table_only) {
        if (!std::isfinite(delta) || cp<=total) return false;
        if (delta<0.) hi=t;
        else lo=t;
        const double trial=t+delta;
        if (trial<lo || trial>hi) {
          const double next=.5*(lo+hi);
          if (next==t) return false;
          t=next;
          continue;
        }
      }
      t+=delta;
      if (std::abs(delta)<=.01) {
        temperature=Real(t);
        density=Real(pressure/(gas_constant*t*total));
        return density>0 && std::isfinite(density) && temperature>0 &&
               std::isfinite(temperature);
      }
    }
    return false;
  }
};

}  // namespace hundun::detail
