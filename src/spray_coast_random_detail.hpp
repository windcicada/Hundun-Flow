// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <utility>

namespace hundun::detail::coast_drops {

// The original restart initializes the parcel stream from the partition
// number. The PDF Wiener increments have their own independent seed.
// Use unsigned arithmetic for the native 32-bit wrap and logical shifts.
class ParcelStream {
  using Word=std::uint32_t;
  std::array<Word,5> state;
  bool cached{};
  float spare{};

  static Word magnitude(Word x) {return x>>31 ? ~x : x;}

 public:
  explicit ParcelStream(int rank) : state{Word(rank),1,1,1,1} {
    for (int i=0;i<4;++i) {
      Word& a=state[i];
      Word& b=state[i+1];
      for (int j=0;j<4;++j) {
        Word t=(b^(b<<5))+1422217823u;
        t=(t^(t>>16))+1842055030u;
        t=(t^(t<<9))+80567781u;
        std::swap(a,b);
        b^=t;
      }
    }
    for (int i=0;i<3;++i) state[i]=magnitude(state[i]);
    for (int i:{3,4}) if (!state[i]) state[i]=1;
  }

  // The restart stores bit patterns, including a pending Box-Muller draw.
  static constexpr int words=7;
  void save(int* data) const noexcept {
    static_assert(sizeof(int)==sizeof(Word) && sizeof(float)==sizeof(Word));
    std::memcpy(data,state.data(),state.size()*sizeof(Word));
    data[5]=cached;
    std::memcpy(data+6,&spare,sizeof(spare));
  }
  bool restore(const int* data) noexcept {
    std::memcpy(state.data(),data,state.size()*sizeof(Word));
    std::memcpy(&spare,data+6,sizeof(spare));
    cached=data[5]!=0;
    return (data[5]==0 || data[5]==1) && std::isfinite(spare) && state[3] && state[4];
  }

  float uniform() {
    auto& [a,b,c,m,n]=state;
    Word diff=a-c;
    if (diff>>31) diff+=2147483579u;
    a=b;
    b=c;
    c=diff;
    n^=n<<13;
    n^=n>>17;
    n^=n<<5;
    if (n==1) n=270369u;
    m^=m<<5;
    m^=m>>13;
    m^=m<<6;
    // Round to single precision before the scale multiplication.
    const Word r=(n^c)+m;
    return float(magnitude(r)+1u)*0x1.fffffep-32f;
  }

  float lifetime() {
    int k=0;
    float product=uniform();
    while (product>std::exp(-1.f)) { product*=uniform(); ++k; }
    return float(std::min(7,k));
  }

  float normal() {
    if (cached) { cached=false; return spare; }
    float x,y,r;
    do {
      x=2.f*uniform()-1.f;
      y=2.f*uniform()-1.f;
      r=x*x+y*y;
    } while (r==0.f || r>=1.f);
    const float scale=std::sqrt(-2.f*std::log(r)/r);
    cached=true;
    spare=scale*y;
    return scale*x;
  }
};

}  // namespace hundun::detail::coast_drops
