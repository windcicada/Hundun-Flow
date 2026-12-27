// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12


#pragma once

namespace hundun::detail {

// One unpadded row per owned cell. Keep unnormalised central sums,
// never recover the variance from E[x*x] - E[x]^2.
struct SampleRow {
  enum Channel { u,v,w,temperature,pressure,fuel,power,width };
  enum Offset { density_time=0, mean=1, moment=mean+width,
                favre=moment+width, mass_moment=favre+width, stride=mass_moment+width };

  // Right endpoint rule with the accepted duration, independent of
  // rounding in the absolute clock. Ordinary and mass means are distinct.
#if defined(__CUDACC__)
  __host__ __device__
#endif
  static void update(double value,double weight,double total,double& average,double& sum) {
    const double delta=value-average;
    average+=delta*(weight/total);
    sum+=weight*delta*(value-average);
  }
};

struct ProbeReading {
  double value[SampleRow::width]; // m/s, K, Pa, kg/kg, W/m^3
  double density;                 // kg/m^3, acoustic inventory when enabled
};

}  // namespace hundun::detail
