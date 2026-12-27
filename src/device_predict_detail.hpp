// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "device_pdf_detail.hpp"

#include <cmath>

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

#if defined(__CUDACC__)
__host__ __device__
#endif
inline float critical_temperature(int species) {
  const float tc[]={190.7f,154.4f,304.2f,133.f,647.15f,33.3f,126.2f};
  return tc[species];
}

// Static initialization. If no blend is prescribed, fuel holds the six
// NASA coefficients for methane on the interval containing inlet T.
inline bool setup_flow(FlowSetup& setup,const double* weights,double gas_constant,const double* fuel) {
  if(!weights || !(setup.temperature>0.f && setup.pressure>0.f && setup.rate>0.f &&
       gas_constant>0. && setup.reference_time>0.f))return false;
  for(int i=0;i<7;++i)if(!(weights[i]>0. && std::isfinite(weights[i])))return false;
  constexpr float pc[]={45.8f,49.7f,72.9f,34.5f,218.4f,12.8f,33.5f};
  const float c=1.f/std::sqrt(8.f);
  for(int i=0;i<7;++i) {
    setup.scale[i]=std::pow(critical_temperature(i),1.f/6.f)/
                   (std::sqrt(float(weights[i]))*std::pow(pc[i],2.f/3.f));
    for(int j=0;j<7;++j) {
      setup.factor[i][j]=c*(1.f/std::sqrt(1.f+float(weights[i]/weights[j])));
      setup.ratio[i][j]=std::pow(float(weights[j]/weights[i]),.25f);
    }
  }
  if(!setup.blend) {
    if(!fuel)return false;
    const double mole=1./weights[0],t=setup.temperature;
    double h=t*(fuel[4]*mole)/5.;
    for(int j=4;j>0;--j)h=(fuel[j-1]*mole/double(j)+h)*t;
    setup.mixture[0]=float(mole);
    for(int i=1;i<7;++i)setup.mixture[i]=0.f;
    setup.mixture[7]=float(gas_constant*(h+fuel[5]*mole));
    setup.mixture[8]=float(double(setup.pressure)/(gas_constant*t*mole));
  }
  for(float value:setup.mixture)if(!std::isfinite(value))return false;
  return setup.mixture[8]>0.f;
}

struct FlowStart {
  float *past,*midpoint;            // [46,p], PDF past overlaps PdfTransport::history
  float *old_density,*mid_density,*old_pressure; // kg/m^3, kg/m^3, Pa
  float *supply;                   // start_gj, kg/s
  float *molecular,*turbulent,*gamma; // Pa s, first two also in PdfTransport
};

struct FlowControl {
  float dt,cour[3],diff[3],pec[3],scale[46];
  float speed;                     // imposed speed, m/s
  float immersed;                  // mass flow after imposition, kg/s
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
