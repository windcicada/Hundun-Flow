// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include "linsys_bicgstab_detail.hpp"

namespace hundun::detail {

struct CoastBlock;

// Conductances in mass units. The last entry is the sum on prescribed
// zero-increment faces. There is no exterior column on these faces.
struct PressureFaces {
  float link[6]{}, fixed{};
};

// Own the first IJ system until this pressure correction loop ends.
// fine borrows the ParCSR object from matrix. No state crosses a sweep.
struct IjHierarchy {
  void *matrix{}, *rhs{}, *x{}, *amg{}, *fine{};
  long long first{}, last{};
  IjHierarchy()=default;
  ~IjHierarchy();
  IjHierarchy(const IjHierarchy&)=delete;
  IjHierarchy& operator=(const IjHierarchy&)=delete;
};

// Low-Mach pressure correction, one halo. IJ owns every interior row,
// including the identity rows left by immersed-boundary elimination.
PdfResult solve_ij(CoastBlock& block, const PdfRow* rows, float* x,
                   const float* volume, const int* fluid, float tol, int cap,
                   const PressureFaces* faces=nullptr, float* tail=nullptr,
                   IjHierarchy* hierarchy=nullptr, int correction=0);

}  // namespace hundun::detail
