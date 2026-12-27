// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12


#pragma once

#include "device_step_detail.hpp"

namespace hundun::detail::device {

// Setup order is native rank order (contiguous x slabs). The domain
// borrows runs and gas bindings for its entire lifetime.
struct Slab {
  Resident* run;
  GasStep* gas;
};
struct Domain;
Domain* connect(const Slab* slabs,int count);
void disconnect(Domain* group) noexcept;
bool advance_gas(Domain& group,StepLog& log,Observation* per_rank,bool (*stop)()=nullptr);

}  // namespace hundun::detail::device
