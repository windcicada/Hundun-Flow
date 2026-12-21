// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

namespace hundun::detail {

struct CoastBlock;
struct CoastBoundary;

// Seed carrier and per-field properties from the initial inlet state.
// The fuel mask is a.i("inlet"). This routine does not alter f or p.
void seed_coast_thermal(CoastBlock& a, const CoastBoundary& bc);

// Physical Fortran restart only. All ranks must have loaded f, p and
// the six boundary tables before entering this collective operation.
bool prepare_coast_scalars(CoastBlock& a);

}  // namespace hundun::detail
