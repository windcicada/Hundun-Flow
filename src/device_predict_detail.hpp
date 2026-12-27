// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "device_pdf_detail.hpp"

namespace hundun::detail::device {

// Seven-species methane deck, field-independent Wilke coefficients.
// The input order is CH4, O2, CO2, CO, H2O, H2, N2.
struct FlowSetup {
  const float* cs;                 // full LES coefficient
  const float* wall_velocity;      // compact PDF patch order [at,axis], m/s
  float scale[7],factor[7][7],ratio[7][7];
  float rate,temperature,pressure;  // inlet kg/s, K, Pa
  float mixture[9];                // kmol/kg, h in J/kg, rho in kg/m^3
  float reference_time;            // s
  float cfl_min,cfl_max,cfl_target,cap,growth;
  int istep;
  bool blend,compressible,smagorinsky;
};

// Static initialization. If no blend is prescribed, fuel holds the six
// NASA coefficients for methane on the interval containing inlet T.
bool setup_flow(FlowSetup& setup,const double* weights,double gas_constant,const double* fuel);

struct FlowStart {
  float *past,*midpoint;            // [46,p], PDF past overlaps PdfTransport::history
  float *old_density,*mid_density,*old_pressure; // kg/m^3, kg/m^3, Pa
  float *supply;                   // start_gj, kg/s
  float *molecular,*turbulent,*gamma; // Pa s, first two also in PdfTransport
};

struct FlowControl {
  float dt,cour[3],diff[3],pec[3],scale[46];
  float speed;                     // imposed speed, m/s
  unsigned fault;                  // check before using the outputs
};

// Single-block JL4: call after taking the step-start pressure gradient.
// PdfTransport::dt is the accepted duration on entry. Before seed_pdf,
// use the returned duration and set all lane scales from FlowControl.
// The start routine writes the first six past slots. seed_pdf supplies
// the remaining forty and resets field zero after computing the scales.
bool prepare_flow(Resident&,const PdfTransport&,const FlowSetup&,FlowStart,FlowControl*);

// Also available after pressure correction, with the new midpoint and
// current density. The caller retains the same device fault indicator.
bool refresh_vreman(Resident&,const PdfTransport&,const FlowSetup&,FlowStart,FlowControl*);

}  // namespace hundun::detail::device
