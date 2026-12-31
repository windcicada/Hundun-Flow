// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "chem_activation.hpp"
#include "pdf_recovery_detail.hpp"
#include "pdf_schedule_detail.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace hundun::detail {

// One owned cell in compressible, noise-reduced PDF transport. The auxiliary
// field is transported independently and never enters the chemical ensemble.
template<std::size_t Species, std::size_t Fields>
struct PdfState {
  using Recovery = PdfRecovery<Species, Fields>;
  using Scalar = typename Recovery::Scalar;
  using Ensemble = typename Recovery::Ensemble;
  using Moles = std::array<double, Species>;

  struct Reactor {
    Moles moles;  // kmol/kg
    double temperature, density, pressure;
    bool active;
  };

  struct Thermal {
    // Slot zero is the auxiliary field. The carrier uses slots 1..Fields.
    std::array<float, Fields+1> temperature, density;
    typename Recovery::Carrier carrier;
    float drhodp;
    unsigned limited;
  };

  struct History {
    float rho, rhobar, drhodt;
  };

  // The reactor requires all six neighbors, including block halos. The
  // thermodynamic refresh only requires the center on owned cells.
  static bool allowed(const int* flag, int p, int sy, int sz) noexcept {
    return flag[p]==1 && flag[p-1]==1 && flag[p+1]==1 &&
           flag[p-sy]==1 && flag[p+sy]==1 && flag[p-sz]==1 && flag[p+sz]==1;
  }

  // Use stored field properties with the newly transported and closed moles.
  // The activation floor is promoted from the single-precision input value.
  static Reactor input(const Scalar& field, float temperature, float density,
                       float pressure, bool eligible, std::size_t fuel,
                       ReactionRange range={}) noexcept {
    Reactor r{{}, temperature, density, pressure, false};
    for (std::size_t j=0; j<Species; ++j)
      r.moles[j] = std::max(double(field[j]),0.);
    r.active = eligible && range.enabled(temperature) &&
               fuel<Species && r.moles[fuel]>double(1.e-16f);
    return r;
  }

  // Apply the integrated species change before closing the physical fields
  // again. The original ordered reductions use the rounded field storage.
  static Moles increment(Scalar& auxiliary, const Ensemble& before,
                         const Ensemble& integrated) noexcept {
    Moles delta{};
    for (std::size_t j=0; j<Species; ++j) {
      for (const auto& field : before) delta[j] -= double(field[j]);
      for (const auto& field : integrated) delta[j] += double(field[j]);
      delta[j] /= double(Fields);
      auxiliary[j] += float(delta[j]);
    }
    return delta;
  }

  static float close(Ensemble& fields, const Moles& weights,
                     std::size_t nitrogen) noexcept {
    float peak = 0;
    for (auto& field : fields)
      peak = std::max(peak,close_pdf(field,weights,nitrogen));
    return peak;
  }

  // During transport the moment precedes inversion. A physical checkpoint
  // has no auxiliary field and takes its moment after any enthalpy repair.
  // Supply trial storage, discard on failure.
  static bool refresh(const Recovery& model, Scalar& auxiliary, Ensemble& fields,
                      double pressure, double reference_pressure, bool fluid,
                      Thermal& out, bool include_auxiliary=true) noexcept {
    if (pressure<=0.) pressure = reference_pressure;
    if (!(model.gas_constant>0 && model.minimum_temperature>0 &&
          reference_pressure>0 && std::isfinite(reference_pressure) &&
          std::isfinite(pressure))) return false;
    out.limited = 0;
    if (include_auxiliary) out.carrier.mean = Recovery::moment(fields);
    float volume = 0, weighted = 0;
    for (std::size_t i=include_auxiliary ? 0 : 1; i<=Fields; ++i) {
      auto& field = i ? fields[i-1] : auxiliary;
      auto& t = out.temperature[i];
      auto& rho = out.density[i];
      if (!fluid) {
        constexpr double air = .233/31.9988+.767/28.0134;
        t = 300.f;
        rho = float(reference_pressure/(model.gas_constant*300.*air));
      } else if (!model.invert(field,pressure,rho,t)) {
        if (model.table_only || !limit(model,field,pressure,rho,t)) return false;
        ++out.limited;
      }
      if (i) {
        volume += 1.f/rho;
        weighted += t/rho;
      }
    }
    const float rho = float(Fields)/volume;
    const float t = rho*weighted/float(Fields);
    if (!(rho>1.e-6f && t>0 && std::isfinite(rho) && std::isfinite(t)))
      return false;
    if (!include_auxiliary) out.carrier.mean = Recovery::moment(fields);
    out.carrier.density = rho;
    out.carrier.temperature = t;
    out.drhodp = fluid ? float(double(rho)/pressure) : 0.f;
    return true;
  }

  // Use the exchanged moment density for centering. The time derivative
  // then uses field zero when noise reduction is active. The pressure
  // derivative remains that of the moment at the thermal refresh.
  static History history(const Thermal& out, float previous, float dt) noexcept {
    const float centered = .5f*(out.carrier.density+previous);
    const float rho = Fields>1 ? out.density[0] : out.carrier.density;
    return {rho,centered,(rho-previous)/dt};
  }

 private:
  // Reconstruct the energy at the temperature floor with NASA7 coefficients.
  static bool limit(const Recovery& model, Scalar& field, double pressure,
                    float& density, float& temperature) noexcept {
    if (!std::isfinite(field[Species])) return false;
    const double t = model.minimum_temperature;
    std::array<double,6> a{};
    double total = 0;
    for (std::size_t j=0; j<Species; ++j) {
      if (!std::isfinite(field[j])) return false;
      const double q = std::max(double(field[j]),0.);
      const auto& row = model.table[j];
      const auto& coeff = t>row.split ? row.high : row.low;
      total += q;
      for (std::size_t k=0; k<a.size(); ++k) a[k] += coeff[k]*q;
    }
    if (!(total>1.e-30)) return false;
    double h = t*a[4]/5.;
    for (int k=4; k>0; --k) h = (a[k-1]/k+h)*t;
    const float energy = float(model.gas_constant*(h+a[5]));
    temperature = float(t);
    density = float(pressure/(model.gas_constant*t*total));
    if (!(density>0 && std::isfinite(density) && std::isfinite(energy)))
      return false;
    field[Species] = energy;
    return true;
  }
};

}  // namespace hundun::detail
