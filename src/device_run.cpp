// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "device_run_detail.hpp"

#include <chrono>
#include <cstdio>

namespace hundun::detail {
namespace {
using Clock=std::chrono::steady_clock;
[[maybe_unused]] double elapsed(Clock::time_point start) {
  return std::chrono::duration<double>(Clock::now()-start).count();
}
} // namespace

void DeviceRun::Counts::add(unsigned n,unsigned it,const device::Cost& delta,double seconds) {
  ++calls;
  equations+=n;
  iterations+=it;
  cost.upload+=delta.upload;
  cost.download+=delta.download;
  cost.upload_ms+=delta.upload_ms;
  cost.kernel_ms+=delta.kernel_ms;
  cost.download_ms+=delta.download_ms;
  elapsed+=seconds;
}

void DeviceRun::Counts::report(int step,const char* op) const {
  std::printf("CUDA_STEP step=%d op=%s calls=%u equations=%u iterations=%u "
              "h2d_bytes=%llu d2h_bytes=%llu h2d_ms=%.9g kernel_ms=%.9g d2h_ms=%.9g wall_s=%.9g\n",
              step,op,calls,equations,iterations,static_cast<unsigned long long>(cost.upload),
              static_cast<unsigned long long>(cost.download),cost.upload_ms,cost.kernel_ms,
              cost.download_ms,elapsed);
}

void DeviceRun::report(int step) {
  pdf.report(step,"pdf");
  flow.report(step,"flow");
  pressure.report(step,"storage");
  pdf={}; flow={}; pressure={};
  new_step=true;
}

#ifdef HUNDUN_CUDA
DeviceRun::~DeviceRun() { device::close(block); }

bool DeviceRun::initialize(device::Shape shape,const int* flag,const float* volume) {
  const auto start=Clock::now();
  device::Info info{};
  device::Cost cost{};
  block=device::open(shape,flag,volume,info,cost);
  if(!block)return false;
  cells.resize(shape.inside());
  std::printf("CUDA_DEVICE index=%d name=\"%s\" cc=%d.%d runtime=%d driver=%d "
              "workspace_bytes=%llu inside=%d fluid=%d upload_bytes=%llu setup_s=%.9g\n",
              info.index,info.name,info.major,info.minor,info.runtime,info.driver,
              static_cast<unsigned long long>(info.bytes),shape.inside(),info.fluid,
              static_cast<unsigned long long>(cost.upload),elapsed(start));
  std::printf("CUDA_PLAN transport=bicgstab_dilu storage=continuity_and_diagonal "
              "ij=host chemistry=host tcr=host mpi=host\n");
  return true;
}

bool DeviceRun::transport(const device::Batch& batch,const PdfRow* rows,const float* const* other,
                          float* x,PdfResult* results) {
  const auto start=Clock::now();
  device::Answer answer[device::width]{};
  device::Cost cost{};
  if(!device::solve(*block,batch,rows,other,x,answer,cost))return false;
  unsigned it=0;
  for(int j=0;j<batch.count;++j) {
    const auto& a=answer[j];
    if(a.valid!=1 || !std::isfinite(a.initial) || !std::isfinite(a.error) ||
       a.iterations>batch.control[j].limit)return false;
    results[j]={a.iterations,a.initial,a.error,true};
    it+=a.iterations;
  }
  (batch.count==1 ? flow : pdf).add(batch.count,it,cost,elapsed(start));
  return true;
}

bool DeviceRun::project(float dt,const double* mass,const double* trial,const double* slope,
                        float* const* flux) {
  const auto start=Clock::now();
  device::Cost cost{};
  if(!device::storage(*block,dt,new_step ? mass : nullptr,trial,slope,flux,cells.data(),cost))return false;
  new_step=false;
  pressure.add(1,0,cost,elapsed(start));
  return true;
}
#else
DeviceRun::~DeviceRun()=default;
bool DeviceRun::initialize(device::Shape,const int*,const float*) {
  std::fprintf(stderr,"--device cuda requires a build with HUNDUN_ENABLE_CUDA=ON\n");
  return false;
}
bool DeviceRun::transport(const device::Batch&,const PdfRow*,const float* const*,float*,PdfResult*) {
  return false;
}
bool DeviceRun::project(float,const double*,const double*,const double*,float* const*) {
  return false;
}
#endif
}  // namespace hundun::detail
