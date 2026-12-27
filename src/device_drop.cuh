// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include "device_spray.cuh"

namespace hundun::detail::device::liquid {

// Native parent before slip. Position in m, velocity in m/s, diameter
// in micrometres. Cell is one-based with one halo per side.
struct Parcel {
  int cell;
  float position[3],part[22];
};

// Prescribed film at the initial droplet temperature and sampled carrier.
// A trial daughter draw is consumed only if the outcome is a breakup.
struct Environment {
  double velocity[3],density,dissipation; // m/s, kg/m^3, m^2/s^3
  double heat_capacity,latent_heat,surface_tension; // liquid, J/(kg K), J/kg, N/m
  double temperature,gas_cp,film_viscosity,prandtl; // K, J/(kg K), Pa s, dimensionless
  double boiling,vapor_enthalpy,uniform; // K, J/kg, trial quantile in [0,1]
  double gas_viscosity;                 // sampled carrier, Pa s, for SGS length
  float slip_velocity[3];               // updated parcel velocity in m/s
};

struct Outcome {
  enum Fate { retained, evaporated, broken };
  Parcel parent;
  float daughter[2][10]; // valid rows in the original order, count below
  int count;
  Fate fate;
  bool limited,complete; // thermal ceiling and complete thermal evaporation
};

// For mobile parcels in the same order used by deposit(). Changes include
// removal of unresolved fragments. Neither input nor the RNG is committed.
// The caller owns a separate fault word from the deposition stage.
bool evolve(cudaStream_t stream,double dt,double stochastic,const Parcel* parents,
            const Environment* environment,int count,Outcome* trial,Change* changes,unsigned* fault);

} // namespace hundun::detail::device::liquid
