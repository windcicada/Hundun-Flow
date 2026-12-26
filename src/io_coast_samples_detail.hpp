// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include <filesystem>
#include <vector>

namespace hundun::detail {
struct CaseConfig;
struct CoastCase;
struct CoastBlock;

struct CoastSamples {
  enum Channel { u,v,w,temperature,pressure,fuel,power,width };
  // One owned-cell row. Store unnormalised central sums, not E[x*x]-E[x]^2.
  enum Offset { density_time=0, mean=1, moment=mean+width,
                favre=moment+width, mass_moment=favre+width, stride=mass_moment+width };
  enum Clock { step,time,count,duration,next_plot,next_probe,probes,first,
               start,plot_interval,probe_interval,points,header };
  struct Location { int owner,cell; double distance; };
  std::vector<Location> locations;
  bool initial{true};

  static void read_prior(CoastBlock&,const CoastCase&,int);
  static void bind(CoastBlock&,const CoastCase&);
  bool open(CoastBlock&,const CoastCase&,const CaseConfig&,bool resumed);
  bool sample(CoastBlock&,const CoastCase&,const CaseConfig&,const std::filesystem::path&);
};
}  // namespace hundun::detail
