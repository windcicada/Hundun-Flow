// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include <cstdint>

namespace hundun::detail {
struct PdfRow;

namespace device {

// One nonperiodic Cartesian block. Values are x-fast. A full state has
// two halo layers, the seven-point transport matrix has one.
struct Shape {
  int x, y, z;

  int inside() const { return x*y*z; }
  int compact() const { return (x+2)*(y+2)*(z+2); }
  int full() const { return (x+4)*(y+4)*(z+4); }
  int levels() const { return x+y+z-2; }
};

struct Info {
  char name[128];
  int index, major, minor, driver, runtime;
  int fluid;
  std::uint64_t bytes;
};

struct Cost {
  std::uint64_t upload, download;
  float upload_ms, kernel_ms, download_ms;
};

inline constexpr int width=8;
struct Control {
  float scale, tolerance;
  unsigned limit;
};
struct Batch {
  int count, allow_best;
  float small;
  Control control[width];
};
struct Answer {
  float initial, error;
  unsigned iterations, valid;
};
struct Balance {
  double error, rate;  // integrated continuity error and mass storage [kg/s]
  float rhs, fixed;    // kg/(m^3 s), kg/(s Pa) before outlet admittance
};

struct Block;
Block* open(Shape grid, const int* fluid, const float* volume, Info& info, Cost& cost);
void close(Block* block) noexcept;

// Transport has one matrix per call. The first RHS is embedded in rows.
// Other RHS arrays and each consecutive slice of values use compact indexing.
bool solve(Block& block, const Batch& batch, const PdfRow* rows,
           const float* const* other, float* values, Answer* answer, Cost& cost);

// Full arrays. Supply the accepted harmonic inventory once per step, then
// keep it resident until the next step. Output in unpadded k,j,i order.
bool storage(Block& block, float dt, const double* accepted, const double* trial,
             const double* slope, float* const* flux, Balance* out, Cost& cost);

}  // namespace device
}  // namespace hundun::detail
