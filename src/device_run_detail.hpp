// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include "device_detail.hpp"
#include "linsys_bicgstab_detail.hpp"
#include <utility>
#include <vector>

namespace hundun::detail {

// Non-owning pointers to this run never enter the checkpoint. Reconstruct
// the device topology after a native restart, before the first trial step.
struct DeviceRun {
  device::Block* block{};
  std::vector<device::Balance> cells;
  std::vector<std::pair<int,float>> admittance;
  struct Counts {
    unsigned calls{}, equations{}, iterations{};
    device::Cost cost{};
    double elapsed{};
    void add(unsigned n,unsigned it,const device::Cost& delta,double seconds);
    void report(int step,const char* op) const;
  };
  Counts pdf,flow,pressure;
  bool new_step{true};

  DeviceRun()=default;
  DeviceRun(const DeviceRun&)=delete;
  DeviceRun& operator=(const DeviceRun&)=delete;
  ~DeviceRun();
  bool initialize(device::Shape shape,const int* flag,const float* volume);
  bool transport(const device::Batch& batch,const PdfRow* rows,const float* const* other,
                 float* x,PdfResult* results);
  bool project(float dt,const double* mass,const double* trial,const double* slope,
               float* const* flux);
  void report(int step);
};
}  // namespace hundun::detail
