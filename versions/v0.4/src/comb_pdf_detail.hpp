// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include <cmath>

namespace hundun::v04::comb {

// The paired CPU build uses four-wide libmvec powf along each x line,
// followed by scalar powf for its tail. The two can differ by an ulp.
enum class PdfMath { scalar, vector };

#if defined(__GLIBC__) && defined(__x86_64__) && defined(__SSE2__)
using PdfPack = float __attribute__((vector_size(16)));
extern "C" PdfPack pdf_pow(PdfPack, PdfPack) asm("_ZGVbN4vv_powf");
inline constexpr bool pdf_vector_math = true;
#else
inline constexpr bool pdf_vector_math = false;
#endif

struct PdfIem {
  float cd;
  PdfMath math = PdfMath::scalar;

  bool supported() const noexcept {
    return cd > 0 && std::isfinite(cd) && (math == PdfMath::scalar || pdf_vector_math);
  }

  // Both species and enthalpy relax to the transported auxiliary value.
  // Molecular and turbulent viscosities enter without a Schmidt factor.
  void rates(int n, const float* volume, const float* molecular,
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
};

}  // namespace hundun::v04::comb
