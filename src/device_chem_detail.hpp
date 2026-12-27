// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include "device_resident_detail.hpp"

namespace hundun::detail::device::material {

// These data types implement the seven-component JL4 model only. They are
// independent of the runtime input and checkpoint representations.
struct Table {
  double split, low[6], high[6];
};
struct Kinetic {
  double weight, split, low[7], high[7];
};
struct Arrhenius {
  double a, exponent, activation;
};
struct Model {
  double reference, rtol, atol[7];
  int max_steps, fuel[2];
  double gas_constant, minimum, maximum;
  bool table_only;
  double edge;
  int cold_component;
  double shift[6];
  double cd, threshold, tolerance, progress[7];
  double formation[7], weight[7]; // J/kmol, transport kg/kmol
  Kinetic kinetic[7];
  Arrhenius reaction[5];
  Table thermal[7];
  double carbon, hydrogen, oxygen;
};

// One isolated, constant-temperature and constant-density interval.
// The independent state uses kmol/kg. The owned full cell p and physical
// lane 1..4 identify the scatter destination regardless of batching.
struct Interval {
  int p, lane;
  double t, rho, y[7];
};
struct Work {
  int status, steps, evaluations, jacobians;
};
struct Product {
  double y[7];
  Work work;
};

// Workspace for one active reactor. No allocation during integration.
struct Memory {
  double z[6][7], jacobian[7][7], factor[7][7];
  int pivot[7];
};

// One Cartesian block. p is the two-ghost-layer cell index throughout.
// The device model and all planes belong to the caller. The supported
// equation of state takes absolute pressure in Pa, never gauge pressure.
struct Input {
  const Model* model;
  const float *absolute,*previous;  // [p] Pa, kg/m^3
  const float *position[3];         // [axis][p] m
  const float *viscosity,*sgs;      // [p] kg/(m s)
  const double* weight;             // [p,6] TCR weights
  const int* color;                 // [p] red/black
  float dt;
};

struct Choice {
  double frequency; // base frequency in 1/s
  float eta,ratio,small,large,seed,pick;
  int code;
  bool free;
};

// CH4 mass-fraction variance, without the volume used by the screen reduction.
struct MixSample {
  double before,after,predicted;
  int gradient,risk;
  float defect;
};

enum Failure { success, invalid_model, infeasible, bad_frequency, no_selection,
               bad_root, inversion, integration, arithmetic, invalid_carrier };
struct Report {
  int error,cell;
  int known,free,sweeps,flips,history,changed;
  int repaired,limited,active;
  unsigned long long steps,evaluations,jacobians;
  double initial,final;
  float delta_t,relative_rho; // eligible TCR lanes 1..4 before reaction, K and |drho|/rho_new
};

// id=(physical lane-1)*inside+cell. Products are compacted in id order,
// one entry per active reactor. A worker never keeps history between ids.
struct Scratch {
  int full,inside,workers;
  Choice* choice;         // full, TCR only
  int *list,*index;       // 4*inside each
  int* offsets;           // groups(inside)
  Product* product;       // 4*inside
  Memory* memory;         // workers
  Report* report;         // one
  float *centered;        // full, kg/m^3
  float *variance,*heat;  // optional full*8, full
  MixSample* sample=nullptr; // optional [inside], valid after TCR mixing
};
inline constexpr int groups(int inside) { return (4*inside+255)/256; }

// Ordered on the resident stream. The caller checks report->error at
// completion before accepting the trial. No intermediate host transfers.
// mix resets the report. IEM mixing is implicit in the PDF transport.
bool mix(Resident& run,Input in,Scratch s);
bool prepare(Resident& run,Input in,Scratch s);
bool react(Resident& run,Input in,Scratch s);
// Each face stores side, owner, ghost and marker. Inlet records include
// the six flow values preceding the 40 PDF entries. Physical faces only.
struct Patch {
  int count,fields;
  const int* face;
  const float* values;
  unsigned cuts=0; // face bits 0/1 (x) and 4/5 (z) denote internal planes
  bool valid(int nx,int ny,int nz) const {
    const int x=int(cuts&1u)+int((cuts>>1)&1u);
    const int z=int((cuts>>4)&1u)+int((cuts>>5)&1u);
    return !(cuts&~0x33u) && count==(2-x)*ny*nz+2*nx*nz+(2-z)*nx*ny &&
           fields>=46 && face && values;
  }
};
bool boundary(Resident& run,Input in,Scratch s,Patch patch);
// Supply the physical PDF ghosts, including edges, before this call.
bool refresh(Resident& run,Input in,Scratch s);

// Pressure work on the same 4+1 material state. pressure, old and the
// advection impulse are gauge quantities in Pa. back_pressure is absolute.
// No trial aliases an accepted array. Actual H is stored in trial.mass and
// dH/dp in work.slope. A commit here is internal to the trial, before the
// solver accepts the full step or discards it.
struct Budget {
  double work,energy_error,mass_error; // J/kg, J/kg, dimensionless
};
struct Storage {
  double back_pressure;
  const float* old;
  double *pressure,*adv_pressure;
  float *sound,*absolute;
  Budget* budget=nullptr; // optional [inside], fluid owners on commit
};

bool prepare_storage(Resident& run,Input in,Scratch s,Patch patch,Storage storage,
                     const float* velocity,const float* gx,const float* gy,const float* gz);
bool refresh_storage(Resident& run,Input in,Scratch s,Patch patch,Storage storage,bool commit);

}  // namespace hundun::detail::device::material
