// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include "device_pressure_detail.hpp"

namespace hundun::detail::device {

// Material fields and geometry for Cartesian velocity and mixture transport.
// The layout matches FlowGeometry. Transverse metrics use the low-side cell.
struct FlowMaterial {
  const float* metric[3][3];
  const float *molecular,*turbulent,*fluid; // Pa s, Pa s, immersed stencil mask
  const float *wall_velocity,*normal[3],*distance; // [axis,p] m/s, unit normal, m
  float *midpoint,*mid; // [axis,p] m/s, kg/m^3
  float small,epsilon;
  float target_cfl,max_multiplier;
  bool logarithmic;
};

// Call once per outer sweep, then assemble / transport / collect / finish
// each slot in order 0,1,2,4. The stress derivatives always refer to the
// same predictor midpoint; immersed wall projections see the latest slot.
bool prepare_flow(Resident&,const FlowGeometry&,const FlowMaterial&);
bool assemble_flow(Resident&,const FlowGeometry&,const FlowMaterial&,const Projection&,
                   float dt,int slot,bool limited);
bool finish_flow_slot(Resident&,const FlowGeometry&,int slot);
}  // namespace hundun::detail::device
