// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat:
// windcicada | Year.M: 2026.09
#include "flow_scalar_detail.hpp"
#include "pdf_mix_registry_detail.hpp"
#include <cstdio>
#include <vector>

namespace {
// Four nonuniform rows in x. Single-cell periodic y and z exercise all
// seven stencil entries, with zero Dirichlet corrections at either x face.
constexpr int count = 4, pitch = count+2, plane = 3*pitch;
constexpr int first = plane+pitch+1;
struct LocalPdf {
  unsigned sums{}, maxima{}, halos{};
  float sum(float value) { ++sums; return value; }
  float maximum(float value) { ++maxima; return value; }
  void exchange(float* v) {
    ++halos;
    for (int i=first; i<first+count; ++i) {
      v[i-pitch] = v[i+pitch] = v[i];
      v[i-plane] = v[i+plane] = v[i];
    }
  }
};
} // namespace

// A tangential gradient contributes through one skew face. Its two owners
// must see opposite fluxes. No cross flux may remain if the face closes.
bool skew_face_test() {
  using namespace hundun::detail;
  constexpr int n=3, cells=(n+4)*(n+4)*(n+4);
  const PdfLayout box{n,n,n};
  float one[cells], zero[cells]{}, half[cells], y[cells], fluid[cells], mu[cells];
  float gamma[cells]{}, cross[cells]{};
  box.each(2,[&](const int* pos,int p,int) {
    one[p]=fluid[p]=1.f; half[p]=.5f; mu[p]=.7f; y[p]=float(pos[1]);
  });
  PdfGrid g{{n,n,n},{},one,one,mu,zero,fluid,nullptr,nullptr,nullptr,{},{}};
  for(int d=0;d<3;++d) {
    g.axis[d]={half,zero,y,{zero,zero,zero}};
    g.axis[d].metric[d]=one;
  }
  g.axis[0].metric[1]=cross;
  const int left=box.cell(1,1,1),right=left+1;
  auto sample=[&](int mark,float lo,float hi) {
    auto boundary=[mark](int face,int,int,int){return PdfBoundary{face==1?mark:-5,0.f,true};};
    float a=0.f,b=0.f;
    auto emit=[&](int p,int,const PdfRow&,const PdfRow& row,const PdfRow&) {
      if(p==left)a=row.rhs;
      if(p==right)b=row.rhs;
    };
    return assemble_scalar(SolverMode::coast,g,1.f,gamma,y,y,false,1.e-30f,1.e-7f,
                           boundary,[](float*){},emit) && a==lo && b==hi;
  };
  cross[left]=2.f;
  if(!sample(-5,2.f,-2.f))return false;
  fluid[right]=0.f;
  if(!sample(-5,0.f,0.f))return false;
  fluid[right]=1.f; cross[left]=0.f; cross[right]=2.f;
  return sample(-5,0.f,0.f) && sample(-3,0.f,0.f) &&
         sample(-2,0.f,0.f) && sample(-1,0.f,1.f);
}

bool pdf_group_test() {
  using namespace hundun::detail;
  // A converged first component cannot seed DILU. A later converged
  // component must leave an already built factor available to its peers.
  PdfWorkspace work;
  LocalPdf comm;
  std::array<PdfRow,3*plane> rows{};
  std::array<float,3*plane> x{};
  auto diagonal = [&](float pivot,float rhs,float answer,unsigned checks) {
    for (int q=first; q<first+count; ++q) {
      rows[q].center=pivot;
      rows[q].rhs=rhs;
    }
    const unsigned before=comm.maxima;
    const auto r=kBicgstab.solve(rows.data(),x.data(),count,1,1,1.f,1.e-6f,4,
                                 1.e-30f,comm,false,&work);
    if (!r.valid || comm.maxima-before!=checks+r.iterations) return false;
    for (int q=first; q<first+count; ++q)
      if (x[q]!=answer) return false;
    return true;
  };
  if (!diagonal(2,0,0,1) || work.factored() ||
      !diagonal(2,4,2,2) || !work.factored() ||
      !diagonal(2,4,2,1) || !work.factored() ||
      !diagonal(2,-6,-3,1)) return false;
  work.reset();
  if (work.factored() || !diagonal(4,4,1,2) || !work.factored()) return false;
  return true;
}

bool pdf_layout_test(int fields,int species,bool reorder) {
  using namespace hundun::detail;
  // Compare the same two sweeps with a general patch callback and with
  // the fixed IEM patch table. Keep both incoming halo layers in the check.
  constexpr int side=3, span=side+4, cells=span*span*span;
  const int components=species+1, slots=(fields+1)*components;
  const int sweeps=2*(fields+1);
  const PdfLayout box{side,side,side};
  float one[cells], zero[cells]{}, half[cells], metric[cells], cross[cells];
  float xyz[3][cells], fluid[cells];
  int marker[cells]{};
  unsigned char inlet[cells]{};
  box.each(2,[&](const int* pos,int p,int) {
    one[p]=fluid[p]=1.f;
    half[p]=.5f;
    metric[p]=.70f;
    cross[p]=.03125f;
    for (int d=0; d<3; ++d) xyz[d][p]=float(pos[d]);
  });
  fluid[box.cell(1,0,0)]=0.f;
  inlet[box.cell(1,1,1)]=1;
  PdfGrid g{{side,side,side},{},one,one,one,zero,fluid,marker,inlet,one,
            {one,one,one},{one,one,one}};
  for (int d=0; d<3; ++d) {
    g.axis[d]={half,zero,xyz[d],{zero,zero,zero}};
    g.axis[d].metric[d]=metric;
  }
  g.axis[0].metric[1]=cross;
  const PdfTime time{.125f,1.e-30f,std::numeric_limits<float>::epsilon(),{2.f}};
  PdfPatches patches{{span,span,span},{},{},6+slots};
  int marks[6][span*span];
  std::vector<float> prescribed(span*span*(6+slots));
  for (int d=0; d<6; ++d) {
    for (int& mark : marks[d]) mark=d==0 ? -1 : d==1 ? -6 : -5;
    patches.marker[d]=marks[d];
    patches.data[d]=prescribed.data();
  }
  using Values = std::vector<std::array<float,cells>>;
  Values plain(slots), history(slots), noise(slots);
  for (int j=0; j<slots; ++j) {
    for (int i=0; i<span*span; ++i) prescribed[i*(6+slots)+6+j]=.0625f*(j+1);
    for (int p=0; p<cells; ++p) {
      plain[j][p]=.03125f*(p%11+j);
      history[j][p]=.0625f*(1+j+p%7);
      noise[j][p]=.015625f*(j-20);
    }
  }
  auto grouped=plain;
  struct Local : LocalPdf {
    int batches{}, channels{};
    void exchange(float*) { ++halos; }
    void exchange(float* const*, int n, int halo, int depth) {
      ++batches;
      channels+=halo==2 && depth==1 ? n : -100;
    }
  } single, batch;
  auto run = [&](Values& value,auto patch,Local& link,long long& iterations,
                 const int* order,std::vector<PdfResult>& results) {
    std::vector<PdfScalar> scalars;
    for (int i=0; i<slots; ++i) {
      const int j=order ? i-i%components+order[i%components] : i;
      scalars.push_back({value[j].data(),history[j].data(),noise[j].data(),1.f,1.e-5f,20});
    }
    long long solves=0;
    return advance_pdf(SolverMode::coast,g,time,fields,species,scalars,patch,link,
                       PdfCounts{{},solves,iterations,&results,order,components}) &&
           solves==2*slots && results.size()==std::size_t(solves);
  };
  const auto separate=[&](int d,int u,int v,int j) { return patches(d,u,v,j); };
  long long a=0,b=0;
  std::vector<PdfResult> reference,actual;
  if (!run(plain,separate,single,a,nullptr,reference)) return false;
  // Rotate enthalpy to the first lane. An inverse mapping is distinguishable.
  // The inlet values and the result records must stay in storage order.
  std::vector<int> order(components);
  for (int j=0; j<components; ++j) order[j]=j ? j-1 : species;
  auto mapped=patches;
  if (reorder) {
    mapped.order=order.data();
    mapped.components=components;
  }
  if (!run(grouped,mapped,batch,b,mapped.order,actual)) return false;
  for (std::size_t i=0; i<reference.size(); ++i) {
    const auto& x=reference[i];
    const auto& y=actual[i];
    if (!x.valid || !y.valid || x.iterations!=y.iterations ||
        x.initial!=y.initial || x.error!=y.error) return false;
  }
  return a>0 && a==b && plain==grouped && single.halos==batch.halos+4u*sweeps &&
         batch.batches==1+sweeps && batch.channels==1+3*sweeps && batch.maxima<single.maxima;
}

int main() {
  for (const auto& e : hundun::comb::kTcr)
    if (hundun::comb::tcr_by_name(e.name)!=&e || hundun::comb::tcr_by_tag(e.tag)!=&e ||
        hundun::comb::tcr_entry(e.model)!=&e) return 2;
  if (!skew_face_test()) {
    std::fprintf(stderr,"scalar cross flux at a skew interface failed\n");
    return 42;
  }
  if (!pdf_group_test()) return 43;
  for (int species : {3,7,10,53})
    for (bool reorder : {false,true})
      if (!pdf_layout_test(species==3 ? 2 : 4,species,reorder)) {
        std::fprintf(stderr,"PDF mismatch species=%d reordered=%d\n",species,int(reorder));
        return 44;
      }
  std::puts("pass pdf_group_test");
  return 0;
}
