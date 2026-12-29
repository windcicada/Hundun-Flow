// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "discrete_reconstruct_detail.hpp"

namespace hundun::detail::metric {

// Only the two sides of the current owner face need species scratch.
// The halo stores gradients in physical axes, even across a permuted join.
struct Convection {
  std::size_t width{};
  std::vector<Real3> slopes;
  std::vector<FaceRange> ranges;
  bool per_face{};
  std::vector<unsigned char> usable;
  std::vector<double> left,right;
  const int* slot{};
  std::array<unsigned long long,6> counts{};

  void allocate(const int* index,std::size_t total,std::size_t ns,bool bound_faces=false) {
    per_face=bound_faces;
    if(per_face) ranges.resize(total);
    slot=index;
    width=5+ns;
    slopes.resize(total*width);
    usable.resize(total);
    left.resize(ns);
    right.resize(ns);
  }

  void prepare(MPI_Comm comm,const Block& b,const Interface& join,
               const std::vector<int>& wet,const GasFace* cells,Workspace& work) {
    if(!width) return;
    for(std::size_t i=0;i<wet.size();++i)
      usable[i]=gas_slopes(b,wet[i],cells,{slopes.data()+i*width,width},
                           per_face?&ranges[i]:nullptr);
    halos(comm,b,join,1+int(3*width)+(per_face?10:0),work,[&](int p,double* out) {
      const auto i=slot[p];
      *out++=usable[i];
      if(!usable[i]) return;
      if(per_face) for(const auto& x:ranges[i]) {
        *out++=x.lower;
        *out++=x.upper;
      }
      const auto* g=slopes.data()+i*width;
      for(std::size_t k=0;k<width;++k) {
        *out++=g[k].x; *out++=g[k].y; *out++=g[k].z;
      }
    },[&](int q,const double* in) {
      const auto i=slot[q];
      usable[i]=*in++!=0.;
      if(!usable[i]) return;
      if(per_face) for(auto& x:ranges[i]) {
        x.lower=*in++;
        x.upper=*in++;
      }
      auto* g=slopes.data()+i*width;
      for(std::size_t k=0;k<width;++k,in+=3) g[k]={in[0],in[1],in[2]};
    });
  }

  GasTraces pair(const ThermodynamicsPlan& plan,const Block& b,const Panel& f,
                 const GasFace* cells) noexcept {
    auto gradient=[&](int p) {
      const auto i=slot[p];
      return usable[i]?Span<const Real3>{slopes.data()+width*i,width}:Span<const Real3>{};
    };
    const auto l=gradient(f.p),r=gradient(f.q);
    if(!l.data || !r.data) return {cells[f.p],cells[f.q],0,true};
    return face_pair(plan,b,f,cells,l,r,{left.data(),left.size()},{right.data(),right.size()},
                     per_face?&ranges[slot[f.p]]:nullptr,per_face?&ranges[slot[f.q]]:nullptr);
  }

  // Count owner faces once per accepted RK stage or final pressure sweep.
  void record(bool shared,const GasTraces& pair,bool star=false) noexcept {
    const bool low=pair.first_order || star;
    ++counts[0];
    counts[1]+=low;
    counts[2]+=!pair.first_order && pair.cuts!=0;
    counts[3]+=shared;
    counts[4]+=shared && low;
    counts[5]+=star;
  }
};

}  // namespace hundun::detail::metric
