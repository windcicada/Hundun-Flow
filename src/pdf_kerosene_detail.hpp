// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "chem_coast_kerosene_detail.hpp"
#include "io_coast_spray_detail.hpp"
#include "io_coast_screen_detail.hpp"

namespace hundun::detail {
struct ReactingWork;
struct ReactingStreams;

// Kinetic slots are mapped once into the deck's transport order.
struct KeroseneOrder {
  int h2,h2o,co,co2,o2,n2,fuel;
  explicit KeroseneOrder(const PdfPlan& plan) {
    const auto& i=plan.inverse;
    h2=i[0]; h2o=i[1]; co=i[2]; co2=i[3]; o2=i[4]; n2=i[5]; fuel=i[6];
  }
  float fraction(const float* x,const ReactingStreams& stream) const;
};

// Physical PDF import. The archive stores the four physical realizations,
// not the transported mean field or a previous dynamic mixing coefficient.
bool recover_kerosene(CoastBlock&,const CoastKerosene&,double pressure_pa);
bool viscosity_kerosene(CoastBlock&,const CoastKerosene&);
// Called after the first momentum/pressure update, with the accepted
// velocity, density, dissipation, molecular and eddy viscosities.
bool update_kerosene_mixing(CoastBlock&,const CoastKerosene&);
bool advance_kerosene(CoastBlock&,const CoastKerosene&,const CoastSprayState&,
                      ReactingWork&,std::vector<PdfResult>* results=nullptr,
                      CoastCpu* cpu=nullptr,bool audit=false);

}  // namespace hundun::detail
