// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include <cstdint>
#include <initializer_list>

namespace hundun::detail {
// Takes a private copy of the eight-word post-initialization state.
// Signs are field-major within each direction as in the reference deck.
bool coast_signs(int* state,int fields,float* signs);

// A single two-point Wiener sign for the first field of an antithetic pair.
// Both pair and direction use the archive's one-based indexing.
inline float counter_sign(std::int64_t seed,int step,int pair,int direction) {
  constexpr std::int64_t modulus=2147483629;
  std::int64_t state=(seed%modulus+1000003LL*step+97409LL*pair+65537LL*direction)%modulus;
  if (state<0) state+=modulus;
  for (int offset:{48271,12820163,1048583}) state=(state*state+offset)%modulus;
  return state<modulus/2 ? -1.f : 1.f;
}
}  // namespace hundun::detail
