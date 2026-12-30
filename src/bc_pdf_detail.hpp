// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12
#pragma once

#include "linsys_bicgstab_detail.hpp"

#include <array>
#include <cmath>

namespace hundun::detail {

struct PdfBoundary {
  int marker = -100; // Interior or partition face.
  float value = 0.f; // Prescribed inlet value for this field and scalar.
  bool fluid = true; // Adjacent cell, including a partition halo.

  // The scalar row and the explicit non-orthogonal source must agree
  // on which faces are insulating. Momentum supplies its own wall stress.
  bool immersed_wall() const noexcept { return marker==-100 && !fluid; }
  bool no_diffusion() const noexcept {
    // Zero-gradient outlet, slip boundary, or adiabatic wall.
    return immersed_wall() || marker==-2 || marker==-3 || marker==-5;
  }
};

// Close one owned scalar row after spatial sources and before time and IEM.
// The caller supplies faces in xm,xp,ym,yp,zm,zp order. Zero the exterior
// ghost diffusivity before spatial assembly, after constructing TVD faces.
template<class Inlet>
[[nodiscard]] inline bool pdf_boundary(PdfRow& row, bool fluid,
                                      const std::array<PdfBoundary,6>& faces,
                                      Inlet inlet) noexcept {
  PdfRow a = row;
  float* const link[] = {&a.xm, &a.xp, &a.ym, &a.yp, &a.zm, &a.zp};

  // Physical faces precede immersed walls. Their order affects FP32 corners.
  for (int d : {0, 2, 4, 1, 3, 5}) {
    const auto& face = faces[d];
    switch (face.marker) {
      case -100:
      case -60: case -6: // Pressure outlet with retained scalar ghost.
        continue;
      case -1:
        if (!std::isfinite(face.value)) return false;
        if (!inlet(d,*link[d])) return false;
        a.rhs += *link[d]*face.value;
        break;
      default:
        if (!face.no_diffusion()) return false;
        a.center -= *link[d];
        break;
    }
    *link[d] = 0.f;
  }

  if (!fluid) {
    row = {};
    row.center = 1.f;
    return true;
  }
  for (int d=0; d<6; ++d) {
    if (faces[d].immersed_wall()) {
      a.center -= *link[d];
      *link[d] = 0.f;
    }
  }
  row = a;
  return true;
}

[[nodiscard]] inline bool pdf_boundary(PdfRow& row, bool fluid,
                                       const std::array<PdfBoundary,6>& faces) noexcept {
  return pdf_boundary(row,fluid,faces,[](int,float){ return true; });
}

} // namespace hundun::detail
