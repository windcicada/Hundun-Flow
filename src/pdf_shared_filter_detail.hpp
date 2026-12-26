// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include "io_coast_detail.hpp"
#include "pdf_shared_detail.hpp"
#include "flow_grid_detail.hpp"

namespace hundun::detail::shared {

struct Filter {
  CoastBlock& a;
  CorrectionGrid grid;
  int n,rounds;
  float *cd,*complete;
  explicit Filter(CoastBlock& block,SharedMix& mix)
      : a(block),grid(flow_grid(block)),n(a.n),rounds(mix.control.rounds) {
    mix.workspace.resize(21*n);
    cd=mix.workspace.data();
    complete=cd+n;
  }

  // Only the second layer of a corner depends on multiple exchanges.
  // Pass complete planes to the same oriented neighbor map as transport.
  void halo(float* start,int count) const {
    std::array<float*,21> x;
    for (int j=0;j<count;++j) x[j]=start+j*n;
    for (int pass=0;pass<rounds;++pass) a.linear().exchange(x.data(),count,2,2,true);
  }

  CorrectionGrid::Vector gradient(int p,const float* scalar) const {
    const auto& g=grid;
    const auto i=g.tangent(p,g.stride[0]),j=g.tangent(p,g.stride[1]),k=g.tangent(p,g.stride[2]);
    const auto x=g.cross(j,k),y=g.cross(k,i),z=g.cross(i,j);
    const float det=i[0]*x[0]+j[0]*y[0]+k[0]*z[0];
    const auto diff=[&](int h){return .5f*(scalar[p+h]-scalar[p-h]);};
    float u=diff(g.stride[0]),v=diff(g.stride[1]),w=diff(g.stride[2]);
    CorrectionGrid::Vector out;
    for (int d=0;d<3;++d) out[d]=u*(x[d]/det)+v*(y[d]/det)+w*(z[d]/det);
    return out;
  }

  double convection(int p,const float* u,const float* scalar) const {
    auto g=gradient(p,scalar);
    return double(u[p])*g[0]+double(u[p+n])*g[1]+double(u[p+2*n])*g[2];
  }

  int compute(const SharedMix& mix);
};
}  // namespace hundun::detail::shared
