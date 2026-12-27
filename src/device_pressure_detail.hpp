// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include "device_resident_detail.hpp"

namespace hundun::detail::device {

// Single nonperiodic Cartesian block with an acoustic mean outlet.
// A face belongs to the cell on its negative side except on low patches.
// All spans are device memory and remain owned by the caller.
struct FlowPatch {
  int mark;
  float density, value[5];
};
struct FlowGeometry {
  const float* weight[3];       // left interpolation fraction
  const float* metric[3];       // b11, b22, b33
  const float* cell[3];         // m
  const float* vertex[3];       // m
  const int* inlet;
  const float* supply;          // immersed y-inlet, kg/s
  const FlowPatch* patch;       // [interior cell, 6] low/high by axis; -100 inside
  bool prescribe_air;
};

// IJ order: one row per unpadded interior cell, including identity
// constraints in solids. Off diagonals are -link, ordered -x,+x,... .
struct PressureRow {
  double center, rhs;           // kg/(s Pa), kg/s
  float link[6], fixed;         // same face mobility in matrix and projection
};
struct Projection {
  const float* mid;             // full midpoint momentum density, kg/m^3
  const float* gradient[3];     // full pressure gradient, Pa/m
  const float* sound;           // full sound speed, m/s
  double* pressure;             // full gauge pressure, Pa; retained across sweeps
  float* remainder;             // full low part of dp, Pa
  PressureRow* rows;            // interior
  int* fault;                   // device integer, zero before first use
};

// Run in stream order. Publish only after checking fault and the usual
// resident completion event. An EOS update supplies trial.mass, slope and
// sound before each assembly. The linear solver supplies interior dp in Pa.
bool predict_flux(Resident&, const FlowGeometry&, const Projection&, float dt);
bool assemble_pressure(Resident&, const FlowGeometry&, const Projection&, float dt);
bool correct_pressure(Resident&, const FlowGeometry&, const Projection&, float dt,
                      const double* solution);
bool finish_velocity(Resident&, const FlowGeometry&, const Projection&);
}  // namespace hundun::detail::device
