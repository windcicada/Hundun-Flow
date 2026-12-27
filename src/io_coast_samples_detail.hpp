// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "data_sample_detail.hpp"
#include <filesystem>
#include <vector>

namespace hundun::detail {
struct CaseConfig;
struct CoastCase;
struct CoastBlock;

struct CoastSamples : SampleRow {
  enum Clock { step,time,count,duration,next_plot,next_probe,probes,first,
               start,plot_interval,probe_interval,points,header };
  struct Location { int owner,cell; double distance; };
  std::vector<Location> locations;
  bool initial{true};

  static void read_prior(CoastBlock&,const CoastCase&,int);
  static void bind(CoastBlock&,const CoastCase&);
  bool open(CoastBlock&,const CoastCase&,const CaseConfig&,bool resumed);
  bool sample(CoastBlock&,const CoastCase&,const CaseConfig&,const std::filesystem::path&,
              const std::vector<ProbeReading>* readings=nullptr);
};
}  // namespace hundun::detail
