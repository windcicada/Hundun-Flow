// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "pdf_mix_registry_detail.hpp"

namespace hundun::esf::detail {
portable::Status iem_source(double volume, double molecular, double turbulent,
    double cd, double control, double mean, IemSource& out) noexcept {
  if (!std::isfinite(volume) || volume <= 0 || !std::isfinite(molecular) ||
      molecular < 0 || !std::isfinite(turbulent) || turbulent < 0 ||
      !std::isfinite(cd) || cd < 0 || !std::isfinite(control) || control < 0 ||
      !std::isfinite(mean))
    return portable::Status::invalid_input;
  const double beta = cd == 0 || control == 0 ? 0 :
      .5 * cd * std::cbrt(control) * (molecular + turbulent) /
          std::pow(volume, 2. / 3.);
  const double source = beta * mean;
  if (!std::isfinite(beta) || !std::isfinite(source))
    return portable::Status::invalid_input;
  out = {source, beta};
  return portable::Status::success;
}
} // namespace hundun::esf::detail

namespace hundun::comb {
bool PdfIem::supported() const noexcept {
  return cd > 0 && std::isfinite(cd) && (math == PdfMath::scalar || pdf_vector_math);
}

// Both species and enthalpy relax to the transported auxiliary value.
// Molecular and turbulent viscosities enter without a Schmidt factor.
void PdfIem::rates(int n, const float* volume, const float* molecular,
           const float* turbulent, float* beta) const noexcept {
  constexpr float e = 2.f/3.f;
  const auto set = [&](int i,float area) {
    beta[i] = .5f*((turbulent[i]+molecular[i])/area)*cd;
  };
  int i = 0;
#if defined(__GLIBC__) && defined(__x86_64__) && defined(__SSE2__)
  if (math == PdfMath::vector) {
    for (; i+4<=n; i+=4) {
      const PdfPack v{std::abs(volume[i]),std::abs(volume[i+1]),
                      std::abs(volume[i+2]),std::abs(volume[i+3])};
      const PdfPack area = pdf_pow(v,PdfPack{e,e,e,e});
      for (int lane=0; lane<4; ++lane) set(i+lane,area[lane]);
    }
  }
#endif
  for (; i<n; ++i) set(i,std::pow(std::abs(volume[i]),e));
}

std::optional<Iem> Iem::build(double c_z) noexcept {
  if (!std::isfinite(c_z) || c_z <= 0) return {};
  const double cd = 2 / c_z;
  if (!std::isfinite(cd)) return {};
  return Iem{cd};
}

PdfIem Iem::transport(PdfMath math) const noexcept {
  return {static_cast<float>(cd),math};
}

portable::Status Iem::source(double volume, double molecular, double turbulent,
                        double mean, esf::detail::IemSource& out) const noexcept {
  return esf::detail::iem_source(volume, molecular, turbulent, cd, 1., mean, out);
}
} // namespace hundun::comb
