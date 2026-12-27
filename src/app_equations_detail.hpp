// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include <cstdio>

namespace hundun::detail {

// One order for an attempted physical step. A stage may defer a local
// failure to its collective gate. Only an explicit false gate may skip
// the following equations. The caller owns any retry and history rotation.
template<class Trial>
auto advance_equations(Trial& trial,bool trace=false) {
  if (!trial.begin_fields()) return trial.status;
  if (trace) std::puts("STAGE fields");
  if (!trial.prepare_sources()) return trial.status;
  if (trace) std::puts("STAGE sources");
  if (!trial.solve_material()) return trial.status;
  if (trace) std::puts("STAGE material");
  const auto status=trial.solve_flow();
  if (trace && status) std::puts("STAGE flow");
  return status;
}

}  // namespace hundun::detail
