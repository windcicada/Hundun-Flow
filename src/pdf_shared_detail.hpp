// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include "chem_link_detail.hpp"
#include "io_coast_case_detail.hpp"

namespace hundun { struct ApplicationRunOptions; }
namespace hundun::detail {
struct CoastBlock;
struct CoastArchive;
struct CaseConfig;
struct ReactingModel;
class PdfGas;
// Root history is in solver time (last processed interval), one behind
// the completed step. Coordinates q are kmol/kg; h includes formation.
struct SharedMix {
  static constexpr int window=128;
  SharedInput control;
  LinkGas phase;
  int fuel{-1},oxygen{-1};
  double basis{},offset{};
  std::vector<double> z,weights,reaction,lean,rich;
  // Z used by the test filter and Z reported against pure fuel/air
  // are distinct, in particular for a hot, partially burnt coflow.
  std::vector<double> bilger;
  double air{},consumed{};
  std::vector<float> workspace;
  bool dynamic_stress{},reverse_flow{};
  float pressure{},sigma{},length{};
  bool bluff() const {return control.kind==SharedInput::bluff;}
  bool paired() const {return control.kind==SharedInput::paired;}
  void bind(CoastBlock& a);
  bool noise(CoastBlock& a) const;
  bool apply(CoastBlock& a);
};

void import_shared(CoastBlock&,const CoastArchive&,const CaseConfig&);
void start_shared_history(CoastBlock&);
void start_shared_fields(CoastBlock&,const CoastCase&);
void check_shared(CoastBlock&,int step);
void shared_boundary(CoastBlock&,CoastArchive&);
bool shared_outlet(CoastBlock&);
void open_shared(CoastBlock&,const ApplicationRunOptions&,CaseConfig&,ReactingModel&,
                 CoastArchive&,SharedMix&,PdfGas&);
}  // namespace hundun::detail
