// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "io_coast_detail.hpp"
#include "turb_vreman_detail.hpp"

namespace hundun::detail {
namespace {
using Tensor=std::array<float,6>;  // xx,xy,xz,yy,yz,zz

float contract(const Tensor& a,const Tensor& b) {
  return a[0]*b[0]+a[3]*b[3]+a[5]*b[5]+2.f*(a[1]*b[1]+a[2]*b[2]+a[4]*b[4]);
}

void deviator(Tensor& m) {
  const float mean=(m[0]+m[3]+m[5])/3.f;
  for (int j:{0,3,5}) m[j]-=mean;
}
}  // namespace

// Dynamic stress in the hot-coflow deck. Use the density-weighted
// velocity covariance but a volume average of the resolved strain.
bool lilly_stress(CoastBlock& a) {
  const auto g=flow_grid(a);
  auto* u=a.f("fbar");
  auto* rho=a.f("rho");
  auto* vol=a.f("ajc");
  auto* mu=a.f("visc");
  auto* cs=a.f("cs");
  auto* eddy=a.f("gam_sgs");
  auto* q=a.f("q"),*eps=a.f("eps");
  if (!a.has("strain")) a.arrays["strain"].allocate<float>(7*a.n);
  auto* base=a.f("strain");
  float* planes[12];
  for (int j=0;j<7;++j) planes[j]=base+j*a.n;
  planes[7]=rho; planes[8]=vol;
  for (int j=0;j<3;++j) planes[9+j]=u+j*a.n;
  a.each([&](int p,int,int,int) {
    const auto v=VremanStress::sample(g,p,u);
    for (int i=0,j=0;i<3;++i)
      for (int k=i;k<3;++k) planes[j++][p]=.5f*(v.grad[i][k]+v.grad[k][i]);
    const float h=std::cbrt(std::abs(vol[p]));
    planes[6][p]=2.f*rho[p]*h*h*std::sqrt(2.f*v.strain());
  });
  // The multi-block topology can forward corner values via a face.
  // Physical exterior ghosts have zero volume and are excluded.
  for (int pass=0;pass<3;++pass) a.linear().exchange(planes,12,2,1,true);
  constexpr int r[]={0,0,0,1,1,2},s[]={0,1,2,1,2,2};
  bool valid=true;
  a.each([&](int p,int,int,int) {
    Tensor stress{},strain{},local{},modeled{};
    std::array<float,3> mean{};
    float volume=0.f,mass=0.f;
    for (int k=-1;k<=1;++k) for (int j=-1;j<=1;++j) for (int i=-1;i<=1;++i) {
      const int b=p+i+j*a.sy+k*a.sz;
      const float v=std::abs(vol[b]);
      if (!v) continue;
      const float m=rho[b]*v;
      volume+=v;
      mass+=m;
      float vel[]={u[b],u[b+a.n],u[b+2*a.n]};
      for (int d=0;d<3;++d) mean[d]+=m*vel[d];
      for (int d=0;d<6;++d) {
        stress[d]+=m*vel[r[d]]*vel[s[d]];
        const float e=planes[d][b]*v;
        strain[d]+=e;
        local[d]+=e*planes[6][b];
      }
    }
    if (!(mass>0 && volume>0 && rho[p]>0)) {valid=false;return;}
    for (int d=0;d<6;++d) {
      stress[d]=(stress[d]-mean[r[d]]*mean[s[d]]/mass)/volume;
      strain[d]/=volume;
    }
    const float delta=std::cbrt(volume);
    const float factor=mass/volume*std::sqrt(2.f*contract(strain,strain))*delta*delta;
    for (int d=0;d<6;++d) modeled[d]=factor*strain[d]-local[d]/volume;
    deviator(stress);deviator(modeled);
    const float h=std::cbrt(std::abs(vol[p]));
    const float v=mu[p]/(rho[p]*h),regular=10.f*rho[p]/h*v*v*v;
    const float denom=contract(modeled,strain);
    const float square=-.5f*contract(stress,strain)/(denom+std::copysign(regular,denom));
    cs[p]=std::sqrt(std::clamp(square,0.f,.5f));
    eddy[p]=.5f*planes[6][p]*cs[p]*cs[p];
    Tensor cell{};
    for (int d=0;d<6;++d) cell[d]=planes[d][p];
    const float rate=2.f*contract(cell,cell);
    eps[p]=(eddy[p]+mu[p])*rate;
    q[p]=std::pow(eddy[p]*h/rho[p]*rate,2.f/3.f);
    if (!(eddy[p]>=0.f && std::isfinite(eps[p]+q[p]))) valid=false;
  });
  if (!a.minimum(valid ? 1.f : 0.f)) return false;
  float* output[]={eddy,q,eps};
  a.linear().exchange(output,3,2,1);
  return true;
}
}  // namespace hundun::detail
