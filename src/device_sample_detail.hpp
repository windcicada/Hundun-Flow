// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12


#pragma once

#include "data_sample_detail.hpp"
#include "device_resident_detail.hpp"

namespace hundun::detail::device {

// Sparse probe indices belong to this rank. The online moments are
// unnormalised native sample_cells with a row per owned interior cell.
struct Sampling {
  double* moments{};
  const int* cells{};
  ProbeReading* points{};
  int count{};
  int* error{};
  double fuel_weight{};
  const float* absolute{};
};
bool sample(Resident&,const Sampling&,double dt,double elapsed,bool statistics,ProbeReading* probes);

}  // namespace hundun::detail::device
