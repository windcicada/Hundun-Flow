// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12


#pragma once

#include "io_coast_detail.hpp"
#include "turb_vreman_detail.hpp"

#include <algorithm>
#include <vector>

namespace hundun::detail {
// All physical fields start from one thermodynamic state. The same
// per-cell mean and interface exchanges are used on a mechanism change.
struct GasInitial {
  static constexpr int flow=PdfPlan::flow;
  CoastBlock& a;
  int n=a.n,ns=a.pdf.species,nc=a.pdf.components,ng=a.pdf.groups;
  float *f=a.f("f"),*pressure=a.f("p"),*rho=a.f("rho"),*t=a.f("temp");
  float *tf=a.f("field_temperature"),*rf=a.f("field_density");
  float *mean=a.f("fsc"),*variance=a.f("fsc2"),*derivative=a.f("drhodp");

  void impose(int p,const float* q,float pres,float temp,float den) const {
    pressure[p]=pres;
    t[p]=temp;
    rho[p]=den;
    f[5*n+p]=q[ns];
    std::copy_n(q,nc,mean+nc*p);
    std::fill_n(variance+nc*p,nc,0.f);
    for (int g=0;g<ng;++g) {
      tf[ng*p+g]=temp;
      rf[ng*p+g]=den;
      for (int j=0;j<nc;++j) f[(flow+g*nc+j)*n+p]=q[j];
    }
  }

  void halos() const {
    // Use valid local values even for the unused second physical edge
    // layer. The exchanges below overwrite both processor overlap layers.
    for (int k=0;k<a.nz+4;++k)
      for (int j=0;j<a.ny+4;++j)
        for (int i=0;i<a.nx+4;++i) {
          const int p=i+j*a.sy+k*a.sz;
          const int q=std::clamp(i,2,a.nx+1)+std::clamp(j,2,a.ny+1)*a.sy+
                      std::clamp(k,2,a.nz+1)*a.sz;
          if (p==q) continue;
          // The pressure outlet has a prescribed absolute pressure. Keep
          // the incoming physical ghost pressure when it exists. At fixed
          // T,Y the ideal-gas density is linear in pressure.
          if (!(pressure[p]>0.f && std::isfinite(pressure[p]))) pressure[p]=pressure[q];
          const float ratio=pressure[p]/pressure[q];
          rho[p]=rho[q]*ratio;
          t[p]=t[q];
          derivative[p]=derivative[q];
          for (auto* v:{mean,variance}) std::copy_n(v+q*nc,nc,v+p*nc);
          std::copy_n(tf+q*ng,ng,tf+p*ng);
          for (int g=0;g<ng;++g) rf[p*ng+g]=rf[q*ng+g]*ratio;
          for (int jv=5;jv<flow+a.pdf.scalars;++jv) f[jv*n+p]=f[jv*n+q];
        }
    const auto bc=predictor_boundary(a);
    bc.faces([&](int side,int i,int p,int q,int marker) {
      if (marker!=-1) return;
      const auto* row=bc.data[side]+bc.fields*i;
      const auto* end=row+bc.fields;
      for (int cell:{q,q+(q-p)}) {
        impose(cell,row+flow,end[-2],end[-3],end[-1]);
        for (int d=0;d<3;++d) f[d*n+cell]=row[d];
        derivative[cell]=rho[cell]/pressure[cell];
      }
    });
    std::vector<float*> channels={pressure,rho,t,derivative,f+5*n};
    channels.reserve(2*nc);
    a.linear().exchange(channels.data(),int(channels.size()),2,2,true);
    // Bound persistent MPI buffers to a tuple pair, independent of how
    // many stochastic fields are present.
    for (int g=0;g<ng;++g) {
      channels.clear();
      for (int j=0;j<nc;++j) channels.push_back(f+(flow+g*nc+j)*n);
      a.linear().exchange(channels.data(),nc,2,2,true);
    }
    const auto pair=[&](float* first,float* second,int stride) {
      channels.clear();
      for (auto* v:{first,second})
        for (int j=0;j<stride;++j) channels.push_back(v+j);
      a.linear().exchange(channels.data(),int(channels.size()),2,2,true,stride);
    };
    pair(mean,variance,nc);
    pair(tf,rf,ng);
  }
};

} // namespace hundun::detail
