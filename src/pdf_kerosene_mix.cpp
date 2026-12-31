// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#ifdef HUNDUN_COAST_RUNTIME
#include "pdf_kerosene_detail.hpp"

#include "io_coast_detail.hpp"
#include "pdf_noise_detail.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <vector>

namespace hundun::detail {
namespace {
using Cells=std::array<int,8>;

Cells stencil(int p,int i,int j,int k) {
  return {p,p+i,p+j,p+k,p+j+k,p+i+k,p+i+j,p+i+j+k};
}

// Time-weight the resolved velocity and diagonal SGS stresses separately.
// The first sample follows the same arithmetic as the cold archive.
float flow_time(const CorrectionGrid& grid,int p,const float* u,float volume,
                float viscosity,float eddy,float eps,float rho,float dt,
                float elapsed,float* history) {
  const auto i=grid.tangent(p,1);
  const auto j=grid.tangent(p,grid.stride[1]);
  const auto k=grid.tangent(p,grid.stride[2]);
  const auto a=grid.cross(j,k), b=grid.cross(k,i), c=grid.cross(i,j);
  float stress=0.f,mean[3];
  for (int d=0;d<3;++d,u+=grid.cells) {
    auto diff=[&](int s) { return .5f*(u[p+s]-u[p-s]); };
    const float derivative=diff(1)*(a[d]/volume)+diff(grid.stride[1])*(b[d]/volume)
                            +diff(grid.stride[2])*(c[d]/volume);
    history[3+d]=(elapsed*history[3+d]+dt*eddy*2.f*derivative)/(elapsed+dt);
    stress+=history[3+d];
    mean[d]=history[d]=(elapsed*history[d]+u[p]*dt)/(elapsed+dt);
  }
  for (float v:mean) stress-=v*v;
  constexpr float floor=1.e-12f;
  const float turbulent=std::pow(std::abs(volume),1.f/3.f)/(std::sqrt(std::abs(stress))+floor);
  const float small=std::sqrt(std::max(0.f,viscosity)/std::max(rho*eps,floor));
  const float result=std::sqrt(std::max(turbulent*small,0.f));
  return std::isfinite(result) ? result : 0.f;
}

enum class Selection : unsigned char { inactive, similar, projected, lower, upper };

Selection select(float pdf,float psr,float flow,float chemistry,float& k) {
  constexpr float floor=1.e-12f;
  k=1.f;
  if (std::abs(pdf)<=floor && std::abs(psr)<=floor) return Selection::inactive;
  if (std::abs(psr)<=floor) return Selection::similar;
  // The original species-wise branch uses the initialized eta. The
  // independent progress-based shared-root transport is disabled.
  constexpr float eta=.3f;
  const float ratio=std::abs(pdf)/std::abs(psr);
  const float disc=1.f-4.f*eta*(1.f-eta)*ratio;
  if (disc<0.f) {
    const float e=std::clamp(.5f*(1.f-std::sqrt(std::max(0.f,1.f-1.f/ratio))),1.e-6f,1.f-1.e-6f);
    k=std::clamp(1.f/(2.f*(1.f-e)),1.e-4f,1.f);
    return Selection::projected;
  }
  const float root=std::sqrt(disc);
  const float large=(1.f+root)/(2.f*(1.f-eta));
  if (flow>0 && chemistry>0 && double(flow)>double(.1f)*chemistry && large<=1.f) {
    k=std::max(1.e-4f,large);
    return Selection::upper;
  }
  k=std::clamp((1.f-root)/(2.f*(1.f-eta)),1.e-4f,1.f);
  return Selection::lower;
}

bool resolved(Selection s) {
  return s==Selection::projected || s==Selection::lower || s==Selection::upper;
}

bool species_roots(CoastBlock& a,const CoastKerosene& gas,const CorrectionGrid& grid,
                   float* kappa) {
  const auto* velocity=a.f("f");
  const auto* volume=a.f("ajc");
  const auto* eddy=a.f("gam_sgs");
  const auto* visc=a.f("visc");
  const auto* eps=a.f("eps");
  const auto* rho=a.f("rho");
  const auto* mean=a.f("fsc");
  const auto* pdf=a.d("rdot");
  const auto* psr=a.f("prev_rdot");
  const auto* fluid=a.f("imbflag_real");
  const int product=gas.plan().inverse[3];
  auto* diagnostics=a.has("tcr_view") ? a.f("tcr_view") : nullptr;
  auto& elapsed=*a.f("age_tcr");
  auto* averages=a.f("mean_tcr");
  std::vector<float> flow(a.n),chemistry(a.n);
  std::vector<Selection> state(8*a.n,Selection::inactive);
  std::array<float,14> maxima{};
  maxima.fill(1.e-12f);
  a.each([&](int p,int,int,int) {
    flow[p]=flow_time(grid,p,velocity,volume[p],visc[p],eddy[p],eps[p],rho[p],a.dt,
                      elapsed,averages+6*p);
    for (int j=0;j<7;++j) {
      const int index=8*p+j;
      const auto x=mean[index], w=std::abs(psr[index]);
      maxima[j]=std::max(maxima[j],x);
      if (w>=a.small && x>=a.small) maxima[7+j]=std::max(maxima[7+j],x/w);
    }
  });
  if (MPI_Allreduce(MPI_IN_PLACE,maxima.data(),14,MPI_FLOAT,MPI_MAX,a.comm)!=MPI_SUCCESS) return false;
  elapsed+=a.dt;
  float accepted[2]{};
  int counts[6]{};
  // Partition the actual selections by which of the five reactors were
  // active. No rate, time scale or choice is recomputed for these counts.
  const int* activation=a.i("kerosene_activation");
  int by_species[7][4][3]{};
  for (int j=0;j<7;++j) {
    const float limit=std::min(1.f,maxima[7+j]);
    a.each([&](int p,int,int,int) {
      const int index=8*p+j;
      const auto x=mean[index], w=psr[index];
      chemistry[p]=std::abs(w)<a.small || x<a.small ? limit :
                   w>0 ? .5f*maxima[j]/w : x/std::abs(w);
      const auto choice=select(float(pdf[index]),w,flow[p],chemistry[p],kappa[index]);
      state[index]=choice;
      if (diagnostics && j==product) {
        // Report the actual next-step product-channel selection, including
        // the pre-projection input eta and the PSR denominator threshold.
        diagnostics[p]=choice==Selection::lower ? 1.f : choice==Selection::upper ? 2.f : 0.f;
        diagnostics[a.n+p]=.3f;
        diagnostics[2*a.n+p]=choice==Selection::inactive ? 0.f :
            std::abs(float(pdf[index]))/std::max(std::abs(w),1.e-12f);
        diagnostics[3*a.n+p]=flow[p];
        diagnostics[4*a.n+p]=chemistry[p];
      }
      if (fluid[p]>.5f) {
        const int kind=choice==Selection::lower ? 0 : choice==Selection::upper ? 1 : 2;
        ++counts[kind];
        ++by_species[j][activation[p]][kind];
        if (j==product) ++counts[3+kind];
      }
      if (resolved(choice)) {
        accepted[0]+=kappa[index];
        accepted[1]+=1.f;
      }
    });
  }
  if (MPI_Allreduce(MPI_IN_PLACE,by_species,7*4*3,MPI_INT,MPI_SUM,a.comm)!=MPI_SUCCESS ||
      MPI_Allreduce(MPI_IN_PLACE,counts,6,MPI_INT,MPI_SUM,a.comm)!=MPI_SUCCESS ||
      MPI_Allreduce(MPI_IN_PLACE,accepted,2,MPI_FLOAT,MPI_SUM,a.comm)!=MPI_SUCCESS) return false;
  if (!a.rank) std::printf("TCR DA ROOT Da_c=0.1 definition=tau_flow/tau_chem "
      "all_small all_large all_fallback CO2_small CO2_large CO2_fallback= %d %d %d %d %d %d\n",
      counts[0],counts[1],counts[2],counts[3],counts[4],counts[5]);
  if (!a.rank) for (int j=0;j<7;++j) {
    const auto& b=by_species[j];
    std::printf("TCR DA SPECIES %s small,large,fallback none=%d,%d,%d "
                "only_below_800=%d,%d,%d only_at_or_above_800=%d,%d,%d both=%d,%d,%d\n",
                gas.plan().names[j].c_str(),
                b[0][0],b[0][1],b[0][2],b[1][0],b[1][1],b[1][2],
                b[2][0],b[2][1],b[2][2],b[3][0],b[3][1],b[3][2]);
  }
  const auto global=accepted[1]>0 ? accepted[0]/accepted[1] : 1.f;
  auto* view=a.arrays["tcr_kappa"].allocate<float>(a.n);
  a.each([&](int p,int,int,int) {
    for (int j=0;j<7;++j) if (state[p*8+j]==Selection::similar) {
      float sum=0.f,count=0.f;
      for (int z=-1;z<=1;++z) for (int y=-1;y<=1;++y) for (int x=-1;x<=1;++x) {
        const auto r=8*(p+x+y*a.sy+z*a.sz)+j;
        if (resolved(state[r])) { sum+=kappa[r]; count+=1.f; }
      }
      kappa[8*p+j]=std::clamp(count>0 ? sum/count : global,1.e-4f,1.f);
    }
    view[p]=kappa[p*8+product];
    kappa[p*8+7]=view[p]; // enthalpy uses the product channel
  });
  a.exchange(view,1);
  return true;
}

// Test filtering on the backward 2 x 2 x 2 stencil uses the transported
// mean-field gradient but the four-field mean for the scalar moments.
void test_filter(CoastBlock& a,const CorrectionGrid& grid,int j,float weight,
                 float* lm,float* mm) {
  const float* scalar=a.f("f")+(a.pdf.flow+j)*a.n;
  const float* mean=a.f("fsc");
  const float* rho=a.f("rho");
  const float* volume=a.f("ajc");
  std::vector<float> grad(3*a.n);
  float* g[]={grad.data(),grad.data()+a.n,grad.data()+2*a.n};
  a.each([&](int p,int,int,int) {
    if (grid.flag[p]!=1) return;
    const auto v=noise_gradient(grid,p,scalar);
    for (int d=0;d<3;++d) g[d][p]=v[d];
  });
  a.linear().exchange(g,3,2,1);
  a.each([&](int p,int,int,int) {
    float mass=0,r=0,d2=0,rgg=0,rff=0,f=0,q[3]{};
    for (int u:stencil(p,-1,-a.sy,-a.sz)) {
      const auto v=std::abs(volume[u]), v5=std::pow(v,5.f/3.f);
      const auto x=mean[8*u+j],density=rho[u], square=density*density;
      mass+=density*v;
      r+=square*v;
      d2+=density*v5;
      float norm=0;
      for (int d=0;d<3;++d) {
        q[d]+=g[d][u]*density*v;
        norm+=g[d][u]*g[d][u];
      }
      rgg+=square*v5*norm;
      rff+=square*v*(x*x);
      f+=density*v*x;
    }
    lm[p]=mm[p]=0.f;
    if (!(mass>1.e-30f)) return;
    r=1.e6f*r/mass;
    d2/=mass;
    rgg=(weight*weight)*(1.e6f*rgg/mass);
    rff=1.e6f*(weight*weight)*rff/mass;
    f=weight*f/mass;
    float g2=0;
    for (float x:q) g2+=(x/mass)*(x/mass);
    const double l=std::abs(double(rff)-double(r)*f*f);
    const double m=std::abs(double(r)*d2*g2-rgg);
    if (!std::isfinite(l) || !std::isfinite(m)) return;
    const double scale=std::max({1.,l,m});
    lm[p]=float((l/scale)*(m/scale));
    mm[p]=float((m/scale)*(m/scale));
  });
}

}  // namespace

bool update_kerosene_mixing(CoastBlock& a,const CoastKerosene& gas) {
  if (a.minimum(a.has("prev_rdot") && a.pdf.fields==4 &&
                a.pdf.names==gas.plan().names ? 1.f : 0.f)<1.f) return false;
  const auto grid=flow_grid(a);
  const bool cold=!a.has("kappa");
  if (cold) {
    a.arrays["age_tcr"].allocate<float>(1);
    a.arrays["mean_tcr"].allocate<float>(6*a.n);
    a.arrays["last_channel"].allocate<float>(2*a.n);
  }
  auto* channel=a.f("last_channel");
  auto* kappa=a.arrays["kappa"].allocate<float>(8*a.n);
  std::fill_n(kappa,8*a.n,1.f);
  if (!species_roots(a,gas,grid,kappa)) return false;
  a.arrays.erase("kerosene_activation");
  const auto& map=gas.plan().inverse;
  auto* cd=a.arrays["tcr_cd"].allocate<float>(8*a.n);
  auto* beta=a.arrays["tcr_beta"].allocate<float>(8*a.n);
  const auto* fluid=a.f("imbflag_real");
  const auto* v=a.f("ajc");
  const auto* mu=a.f("visc");
  const auto* eddy=a.f("gam_sgs");
  std::vector<float> lm(a.n),mm(a.n);
  for (int group=0;group<3;++group) {
    if (group!=2) {
      const int j=group ? map[4] : map[1]; // O2 and H2O
      test_filter(a,grid,j,float(gas.weight()[j]),lm.data(),mm.data());
    } else {
      // No OH in this mechanism. Seed the two filter slots once, then
      // carry their previous coefficient and ratio into the next stencil.
      if (cold) {
        std::fill(lm.begin(),lm.end(),8.f);
        std::fill(mm.begin(),mm.end(),2.f);
      } else {
        std::copy_n(channel,a.n,lm.data());
        std::copy_n(channel+a.n,a.n,mm.data());
      }
    }
    a.each([&](int p,int i,int j,int k) {
      float l=0.f,m=0.f;
      for (int q:stencil(p,i ? -1 : 1,j ? -a.sy : a.sy,k ? -a.sz : a.sz)) {
        l+=lm[q];
        m+=mm[q];
      }
      const float ratio=l>0 && m>0 ? std::min(64.f,m/std::max(l,1.e-30f)) : -1.f;
      const float c=ratio<.1f ? 2.f : std::clamp(ratio,1.f,16.f);
      if (group<2) { cd[p*8+group]=c; return; }
      channel[p]=c;
      channel[p+a.n]=ratio;
      const float product=std::clamp(std::sqrt(cd[p*8]*c),1.f,10.f);
      const float reagent=std::clamp(std::sqrt(cd[p*8+1]*c),1.f,10.f);
      if (fluid[p]!=1.f) {
        std::fill_n(cd+8*p,8,0.f);
        return;
      }
      const float rate=.5f*((eddy[p]+mu[p])/(std::pow(std::abs(v[p]),2.f/3.f)+a.small));
      for (int s=0;s<8;++s) {
        const int entry=8*p+s;
        cd[entry]=(s==map[1] || s==map[3] || s==7) ? product :
                  (s==map[4] || s==gas.vapor()) ? reagent : std::clamp(c,1.f,10.f);
        beta[entry]=rate*cd[entry]*std::pow(kappa[entry],1.f/3.f);
      }
    });
  }
  float* output[16];
  for (int j=0;j<8;++j) { output[j]=cd+j; output[8+j]=beta+j; }
  a.linear().exchange(output,16,2,1,false,8);
  return true;
}

}  // namespace hundun::detail
#endif
