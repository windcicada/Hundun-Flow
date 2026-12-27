// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "device_resident_detail.hpp"

namespace hundun::detail::device {

// Borrowed device planes, x-fast with two ghost layers. All component
// indices are phase slots, independent of the host's solve permutation.
// IEM acts in the physical equations. Scheme D follows transport.
struct PdfDirection {
  const float *weight,*coordinate;  // low-side interpolation, m
  const float *metric[3];
};

struct PdfTransport {
  PdfDirection axis[3];
  const float *molecular,*turbulent; // Pa s
  const float *fluid;                // physical stencil open at >= 0.5
  const unsigned char* inlet;        // optional immersed inlet ownership
  // Compact patches xm,xp,ym,yp,zm,zp. Fast and slow axes are cyclic,
  // e.g. (j,k) for x. Inlet values are [patch cell, field, component].
  const int* marker;
  const float* prescribed;
  // Fixed for both passes, including the auxiliary mean in history.
  float *history,*source;            // [field,component,p], first slot = 0
  float dt,small,epsilon;            // s, solver floor, TVD roundoff
  float cd{};                        // IEM only, zero for Scheme D
};

struct PdfScratch {
  float *gamma;                     // full, physical ghosts masked
  float *face;                      // [axis,p], low side, Pa s
  float *beta{};                    // IEM only, kg/(m^3 s)
};

// After boundary updates, reset field zero on one halo, retain the full
// two-halo past, and form bounded stochastic sources from trial.noise.
// No generator calls. Use resolution=0 for a shared field limiter.
bool seed_pdf(Resident& run,const PdfTransport& input,PdfScratch scratch,
              bool baseline,float resolution);

// Call once per trial after the step-start boundary update. Each assembly
// reads the latest trial and writes the resident linear workspace. Call
// transport and collect before assembling the next pass or field.
bool prepare_pdf(Resident& run,const PdfTransport& input,PdfScratch scratch);
bool assemble_pdf(Resident& run,const PdfTransport& input,PdfScratch scratch,int field);

}  // namespace hundun::detail::device
