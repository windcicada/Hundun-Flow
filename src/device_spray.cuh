// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include "device_state.cuh"

namespace hundun::detail::device::liquid {

// One parcel after slip, thermal exchange and breakup. Single-drop masses
// exclude multiplicity. The two signed thermal changes already include it.
// Removed liquid includes any unresolved daughters, counted only once.
struct Change {
  double mass_before,mass_after,weight;  // kg/drop, kg/drop, drops
  double delta_mass,delta_enthalpy;      // kg, J before final removal
  double removed;                       // kg of remaining parcel
  double vapor_enthalpy,latent_heat;     // J/kg at the initial temperature
  double heat_capacity,temperature_before,temperature_after; // J/(kg K), K, K
  float before[3],after[3];              // parcel velocities, m/s
};

// Ordered nonempty cell ranges within one original partition. Parked
// parcels have no entries here. No reordering inside a range is allowed.
struct Range {
  int cell,begin,end; // zero-based one-halo cell and [begin,end)
};

struct Transfer {
  // Positive into the gas. Mass kg/s, thermochemical enthalpy W, force N.
  double gas[5],loss[5]; // rate from exchange, independent inventory rate
  double kinetic;        // W, separate from the thermochemical source
};

struct Source {
  // Native sign, negative of the gas rates. The derivative and power
  // have two halos, all other fields one. No historical source is read.
  float *mass,*heat,*force[3]; // kg/s, W, N
  float *derivative;          // kg/s, zero for a fully applied drag impulse
  double *kinetic;            // W, gas gain
};

// All buffers are device pointers owned by the caller. The trial replaces
// the previous interval even on a partition with zero occupied cells.
// Check *fault after the stream completes and before accepting any trial.
bool deposit(cudaStream_t stream,Mesh grid,double dt,const Change* changes,int parcels,
             const Range* ranges,int cells,Source source,Transfer* ledger,unsigned* fault);

} // namespace hundun::detail::device::liquid
