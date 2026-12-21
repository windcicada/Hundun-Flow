// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

namespace hundun::detail {

// Reference transport includes the dependent species. Form each scale on
// owned cells with the incoming auxiliary field, then reduce across ranks.
struct PdfScale {
  float square;
  void add(float density, float scalar) noexcept {
    const float value=density*scalar;
    square=std::max(square,value*value);
  }
  float finish(float reference_time) const noexcept {
    return std::sqrt(square)/reference_time;
  }
};

struct PdfEquation {
  std::size_t field, sweep, component;
  bool heat;
};

// A solve-order entry points at the corresponding component in the stored
// field. The same permutation (including enthalpy) applies to every field.
inline bool pdf_order(const int* order, int size, int components) {
  if (!order) return !size || size==components;
  if (size!=components) return false;
  std::vector<bool> seen(components);
  for (int j=0; j<components; ++j) {
    const int k=order[j];
    if (k<0 || k>=components || seen[k]) return false;
    seen[k]=true;
  }
  return true;
}

template<class Solve>
bool advance_pdf(std::size_t physical_fields, std::size_t species, Solve solve) {
  for (std::size_t f=0; f<=physical_fields; ++f)
    for (std::size_t pass=0; pass<2; ++pass)
      for (std::size_t j=0; j<=species; ++j)
        if (!solve(PdfEquation{f, pass, j, j==species})) return false;
  return true;
}

// Physical fields only, after both sweeps. Report the incoming mass defect.
// The nitrogen remainder is signed. Never apply this rule to strict states.
template<std::size_t Species>
float close_pdf(std::array<float,Species+1>& values,
                const std::array<double,Species>& weights,
                std::size_t nitrogen) noexcept {
  double sum=0;
  for (std::size_t j=0; j<Species; ++j) {
    values[j]=std::max(values[j],0.f);
    sum+=double(values[j])*weights[j];
  }
  const double rest=sum-double(values[nitrogen])*weights[nitrogen];
  values[nitrogen]=float((1.-rest)/weights[nitrogen]);
  return std::abs(1.f-float(sum));
}

// Screen the incoming field temperature in kelvin, without clipping it.
inline constexpr bool pdf_reaction_temperature(double t) noexcept {
  return t >= 600. && t < 3200.;
}

}  // namespace hundun::detail
