// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include <cmath>

namespace hundun::comb {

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

  bool supported() const noexcept;
  void rates(int n, const float* volume, const float* molecular,
             const float* turbulent, float* beta) const noexcept;
};

}  // namespace hundun::comb
