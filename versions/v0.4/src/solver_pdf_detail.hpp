// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "hundun/v04_app.hpp"

namespace hundun::v04::detail {

// Prepare once per attempt. Implicit sweeps read the same accepted material
// state and flux certificate until the transport ledger is closed. A bound
// retry is internal to solve and may never resample the stochastic source.
// Chemistry consumes the returned trial fields only after the last consensus.
template<class Reductions, class Prepare, class Pressure, class Solve,
         class Finish, class Capture>
Status advance_pdf(Status ready, bool implicit, Reductions& reductions,
                   Prepare prepare, Pressure pressure, Solve solve,
                   Finish finish, Capture capture) {
  auto status = reductions.consensus(ready);
  if (status) status = prepare();
  status = reductions.consensus(status);
  if (status && implicit) {
    status = pressure();
    if (status) status = solve();
    if (status) status = finish();
  } else if (status) {
    status = capture();
  }
  return reductions.consensus(status);
}

}  // namespace hundun::v04::detail
