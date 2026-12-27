// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

namespace hundun::detail::device {

// One directed owner-to-ghost copy. Block indices retain the original rank
// order. from/to use each block's compact x-fast layout with one halo.
// Each (target,to) has exactly one writer. Pair with the reverse direction
// using the opposite owner and ghost, never by swapping from and to.
struct CompactLink {
  int source,target,from,to;
};

}  // namespace hundun::detail::device