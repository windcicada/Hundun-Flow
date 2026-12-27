// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12


#pragma once

namespace hundun::detail::device {

// Ordering shared with the COAST screen reductions. Only a single finished
// observation crosses the bus. Each partial aggregate remains on device.
struct BudgetOrder {
  enum Quantity { mass, outlet, owner_mass, net, fluid, signed_rate, absolute_rate,
                  fuel_loss, face_inlet, face_fuel, vapor, nq };
  enum Flux { inlet, fuel_in, fuel_out, immersed, power, nf };
};
struct Observation : BudgetOrder {
  enum Mixing { volume, kappa, before, after, predicted, nm };
  static constexpr int fields=10;
  double sums[nq],mix[nm];
  double work,energy_error,mass_error;
  double change,owner_change; // sum of V*(H_new-H_old), kg
  float defect; // maximum mass defect immediately before nitrogen closure
  float flows[nf];
  float sample[8*fields+2]; // (max,x,y,z,min,x,y,z) per field, cells, fluid
  int location[2*fields];  // native linear order breaks extrema ties
  int owners,gradient,risk,bad;
};

// The same 13 outlet diagnostics as report_exit. Mass in kg/s, area
// in square metres, temperature flux in K kg/s and enthalpy flux in W.
struct ExitSample {
  enum Entry { faces,net,inward,mass,area,temperature,outward,enthalpy,oxygen,
               fuel,opposing,mean_gap,variance_gap,count };
  double value[count];
};
struct Domain;
struct Resident;
struct GasStep;
struct StepLog;
bool trace_exit(Resident& run,const GasStep& state,StepLog& log,const Domain* group,bool final);
int monitor_blocks(int cells,int faces) noexcept;
bool observe(Resident& run,const GasStep& state,StepLog& log);

}  // namespace hundun::detail::device
