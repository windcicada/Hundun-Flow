// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "device_state.cuh"
#include "device_gmres_detail.hpp"
#include "device_link_detail.hpp"

namespace hundun::detail::device {

// One active trial per logical rank. The borrowed Step and the device
// descriptor table must be rebound after every commit or discard.
struct PressureTile {
  Step step;
  FlowGeometry geometry;
  Projection projection;
  double* increment;             // local interior, Pa
  int origin[3];                 // owned origin in a Cartesian cover
};
struct PressureCell {
  int rank,local,number;         // spatial -> owner, local cell, IJ row
  unsigned received;             // one bit per directed incoming face
};
struct PressureGrid {
  cudaStream_t stream;           // common stream, all pointers on this card
  Shape extent;                  // no holes, periodicity or rotated axes
  PressureTile* tiles;           // device table, in logical rank order
  int count;
  const CompactLink* links;      // transport's paired owner -> ghost map
  int directed;
  PressureCell* cell;            // interior, global x-fast spatial order
  int* flag;                     // global full, only owner entries are used
  float* volume;                 // same layout as flag
  PressureRow* rows;             // global interior, same order as cell
  PressureTotals* totals;        // pressure_blocks(global cells) entries
  int *fault,*active;            // invalid route/row, active directed links
};

// These launches never wait on the host. The caller orders local streams
// before/after the common stream and checks fault and all tile faults before
// accepting the trial. host is an array of count active tile descriptors.
bool connect_pressure(PressureGrid grid,const PressureTile* host);
bool exchange_pressure(PressureGrid grid,bool increments=false);
bool collect_pressure(PressureGrid grid);
bool pressure_action(PressureGrid grid,const double* x,double* product);
bool solve_pressure(PressureGrid grid,Control c,float small,PressureWork work,double* x);
bool correct_pressure(PressureGrid grid,const PressureTile* host,float dt,const double* x);

// One stream, x slabs. Link validity must be checked before assembly.
struct Domain;
bool assemble_flow(const Domain&,PressureGrid,float dt,int slot);
bool finish_flow_slot(const Domain&,int slot);
bool predict_flux(const Domain&,PressureGrid,float dt);
bool finish_velocity(const Domain&);
bool finish_pressure(const Domain&,PressureGrid,float dt);
}  // namespace hundun::detail::device
