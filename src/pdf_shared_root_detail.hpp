// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include <array>

namespace hundun::detail::shared {

// The two records have different branch histories. Flags keep the native
// on-disk numbering, including the distinction between a held and a
// resolved root. A missing observation cannot supply a new branch.
enum Status { weak=1, small_denominator, unique, dual, pending, held, invalid,
              fold, high, collecting, endpoint, unresolved };
struct Root {
  double k{1.},s{},r{};
  Status flag{invalid};
  int branch{};
  bool valid{};
};
struct Observation {
  double eta{},mean_rate{},resolved_rate{},error{},spread{};
  std::array<double,4> field{};
  bool quality{};
};
struct Prediction {
  double s{};
  int branch{};
  bool usable{},was_held{};
};

Root jet_root(const Observation&,const Prediction&);
Root bluff_root(const Observation&,const Prediction&);
bool rate_quality(Observation&,float* pairs,float& count,int head,bool distinct);

}  // namespace hundun::detail::shared
