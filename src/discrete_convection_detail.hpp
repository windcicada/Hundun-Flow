// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "discrete_reconstruct_detail.hpp"

namespace hundun::detail::metric {

// Only the two sides of the current owner face need species scratch.
// The halo stores gradients in physical axes, even across a permuted join.
struct Convection {
  std::size_t width{};
  std::vector<Real3> slopes;
  std::vector<TraceRange> ranges;
  std::size_t bounds{};
  std::vector<unsigned char> usable;
  std::vector<double> left,right;
  const int* slot{};
  std::array<unsigned long long,6> counts{};
  TraceHeat heat;

  void allocate(const int* index,std::size_t total,std::size_t ns,bool bound_faces=false) {
    slot=index;
    width=5+ns;
    bounds=bound_faces?width+1:0; // include the dependent species
    ranges.resize(total*bounds);
    slopes.resize(total*width);
    usable.resize(total);
    left.resize(ns);
    right.resize(ns);
  }

  TraceRange* range(std::size_t i) noexcept {
    return bounds?ranges.data()+i*bounds:nullptr;
  }

  void prepare(MPI_Comm comm,const Block& b,const Interface& join,
               const std::vector<int>& wet,const GasFace* cells,Workspace& work) {
    if(!width) return;
    heat.prepare();
    for(std::size_t i=0;i<wet.size();++i)
      usable[i]=gas_slopes(b,wet[i],cells,{slopes.data()+i*width,width},
                           range(i));
    halos(comm,b,join,1+int(3*width+2*bounds+(bounds?bounds-5:0)),work,[&](int p,double* out) {
      const auto i=slot[p];
      *out++=usable[i];
      if(!usable[i]) return;
      for(std::size_t k=0;k<bounds;++k) {
        const auto& x=ranges[i*bounds+k];
        *out++=x.lower;
        *out++=x.upper;
        if(k>=5) *out++=x.vertex;
      }
      const auto* g=slopes.data()+i*width;
      for(std::size_t k=0;k<width;++k) {
        *out++=g[k].x; *out++=g[k].y; *out++=g[k].z;
      }
    },[&](int q,const double* in) {
      const auto i=slot[q];
      usable[i]=*in++!=0.;
      if(!usable[i]) return;
      for(std::size_t k=0;k<bounds;++k) {
        auto& x=ranges[i*bounds+k];
        x.lower=*in++;
        x.upper=*in++;
        if(k>=5) x.vertex=*in++;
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
                     range(slot[f.p]),range(slot[f.q]),&heat);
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
