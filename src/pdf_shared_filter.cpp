// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "pdf_shared_filter_detail.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace hundun::detail::shared {
namespace {
using Tensor=std::array<double,6>;  // xx, yy, zz, xy, xz, yz

template<class Point>
void add(Tensor& h,double weight,const Point& v) {
  for (int i=0;i<3;++i) h[i]+=weight*v[i]*v[i];
  h[3]+=weight*v[0]*v[1];
  h[4]+=weight*v[0]*v[2];
  h[5]+=weight*v[1]*v[2];
}

double project(const Tensor& h,CorrectionGrid::Vector u) {
  const double x=u[0],y=u[1],z=u[2];
  return h[0]*x*x+h[1]*y*y+h[2]*z*z+2.*(h[3]*x*y+h[4]*x*z+h[5]*y*z);
}
}  // namespace

int Filter::compute(const SharedMix& mix) {
  // Erode only across physical boundaries. The three nested stencils
  // include a test filter, a derivative, and a local least squares fit.
  std::fill_n(cd,21*n,0.f);
  auto* scalar=complete+n;
  auto* xyz=scalar+n;
  auto* vol=xyz+3*n;
  auto* rho=vol+n;
  auto* h=rho+n;
  auto* filtered=h+6*n;
  auto* projection=filtered+n;
  auto* product=projection+n;
  auto* f=a.f("f");
  const int ns=a.pdf.species,nc=a.pdf.components;
  auto stencil=[&](int p,auto visit) {
    for (int k:{-a.sz,0,a.sz})
      for (int j:{-a.sy,0,a.sy})
        for (int i=-1;i<=1;++i) visit(p+k+j+i);
  };
  auto wt=[&](int i){return std::max(0.,double(rho[i]))*std::abs(vol[i]);};
  int channel=0;
  for (const char* name:{"x","y","z","ajc","rho"}) {
    std::copy_n(a.f(name),n,xyz+channel*n);
    ++channel;
  }
  a.each([&](int p,int,int,int) {
    complete[p]=1.f;
    Tensor metric{};
    for (int d:grid.stride) add(metric,1./12.,grid.tangent(p,d));
    for (int j=0;j<6;++j) h[j*n+p]=float(metric[j]);
  });
  for (int p=0;p<n;++p) {
    double z=mix.offset;
    for (int k=0;k<ns;++k) {
      if (mix.z[k]==0.) continue;
      const auto* v=f+(a.pdf.flow+k)*n+p;
      double m=0.;
      for (int j=1;j<=4;++j) m+=v[j*nc*n];
      z+=.25*m*mix.z[k];
    }
    scalar[p]=float(z);
  }
  halo(complete,13);
  for (int pass=0;pass<3;++pass) {
    if (pass>0) halo(complete,1);
    std::fill_n(cd,n,0.f);
    a.each([&](int p,int,int,int) {
      float ok=1.f;
      stencil(p,[&](int i){ok=std::min(ok,complete[i]);});
      cd[p]=ok;
    });
    std::copy_n(cd,n,complete);
  }
  a.each([&](int p,int,int,int) {
    Tensor metric;
    for (int j=0;j<6;++j) metric[j]=h[j*n+p];
    projection[p]=float(project(metric,gradient(p,scalar)));
    double mass=0.,sum=0.;
    stencil(p,[&](int i) {
      const double w=wt(i);
      mass+=w;
      sum+=w*scalar[i];
    });
    if (mass>0.) filtered[p]=float(sum/mass);
  });
  halo(filtered,2);
  a.each([&](int p,int,int,int) {
    double mass=0.,z=0.,zz=0.,q=0.;
    Tensor metric{};
    std::array<double,3> center{};
    stencil(p,[&](int i) {
      const double w=wt(i);
      mass+=w;
      z+=w*scalar[i];
      zz+=w*scalar[i]*scalar[i];
      q+=w*projection[i];
      for (int j=0;j<3;++j) center[j]+=w*xyz[j*n+i];
      for (int j=0;j<6;++j) metric[j]+=w*h[j*n+i];
    });
    if (!(mass>0.)) return;
    for (auto& x:center) x/=mass;
    for (auto& x:metric) x/=mass;
    stencil(p,[&](int i) {
      std::array<double,3> offset;
      for (int j=0;j<3;++j) offset[j]=xyz[j*n+i]-center[j];
      add(metric,wt(i)/mass,offset);
    });
    const float l=float(std::max(0.,zz/mass-(z/mass)*(z/mass)));
    const float m=float(24.*(project(metric,gradient(p,filtered))-q/mass));
    product[p]=l*m;
    product[n+p]=m*m;
    product[2*n+p]=l*l;
  });
  halo(product,3);
  int fitted=0;
  a.each([&](int p,int,int,int) {
    cd[p]=2.f;
    if (!complete[p]) return;
    double mass=0.,lm=0.,mm=0.,ll=0.;
    stencil(p,[&](int i) {
      const double w=wt(i);
      mass+=w;
      lm+=w*product[i];
      mm+=w*product[n+i];
      ll+=w*product[2*n+i];
    });
    if (!(mass>0. && lm>0.)) return;
    lm/=mass;
    mm/=mass;
    ll/=mass;
    if (!std::isfinite(lm) || !std::isfinite(mm) || !std::isfinite(ll)) return;
    if (mix.bluff()) {
      constexpr double eps=64.*std::numeric_limits<float>::epsilon();
      const double scale=eps*std::max(1.,std::abs(double(scalar[p])));
      const double floor=scale*scale;
      if (mm<=576.*floor*floor || ll<=floor*floor || lm<=std::sqrt(eps*mm*ll)) return;
    } else if (mm<=1.e-20 || ll<=1.e-20 || lm<.05*std::sqrt(mm*ll)) return;
    cd[p]=float(std::clamp(mm/lm,1.,48.));
    ++fitted;
  });
  return fitted;
}

}  // namespace hundun::detail::shared
