// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "device_pressure_detail.hpp"

namespace hundun::detail::device {

// Explicit small-block alternative for the acoustic pressure operator.
// GMRES(50), diagonal right preconditioning, no external library calls.
struct PressureResult {
  double relative;         // Euclidean true residual / ||b||
  float initial;           // max |b_i| / (V_i + small)
  float rounded, error;    // scaled pressure defect before and after low parts
  unsigned iterations;
  bool valid;
};
struct PressureWork {
  double* vectors;
  std::size_t size;        // doubles, excludes caller's solution
  PressureResult* result;  // device scalar
};
std::size_t pressure_workspace(int cells) noexcept;
bool solve_pressure(Resident& run,const PressureRow* rows,Control control,float small,
                    PressureWork work,double* solution);
}  // namespace hundun::detail::device
