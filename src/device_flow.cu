// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include <cuda_runtime.h>
#include "device_domain.cuh"
#include "device_pressure_blocks.cuh"
#include "device_flow_detail.hpp"
#include "linsys_bicgstab_detail.hpp"

namespace hundun::detail::device {
namespace {
constexpr int threads=128;
int blocks(int n) {return (n+threads-1)/threads;}
__device__ int index() {return int(blockDim.x*blockIdx.x+threadIdx.x);}
__device__ int stride(const Mesh& g,int d) {
  return d==0?1:d==1?g.nx+4:(g.nx+4)*(g.ny+4);
}
__device__ int offset(const Mesh& g,int d) {return d==0?1:d==1?g.sy:g.sz;}
struct Vector {
  float v[3];
  __device__ float& operator[](int i) {return v[i];}
};
__device__ Vector cross(Vector a,Vector b) {
  return {{a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]}};
}
__device__ float dot(Vector a,Vector b) {
  return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
__device__ Vector divide(Vector a,float s) {return {{a[0]/s,a[1]/s,a[2]/s}};}
__device__ float length(Vector a) {return sqrtf(dot(a,a));}
__device__ Vector delta(const FlowGeometry& m,int p,int q) {
  Vector v;
  for(int j=0;j<3;++j)v[j]=m.cell[j][p]-m.cell[j][q];
  return v;
}
__device__ Vector difference(const float* u,int n,int p,int q) {
  Vector v;
  for(int j=0;j<3;++j)v[j]=u[p+j*n]-u[q+j*n];
  return v;
}
__device__ Vector tangent(const FlowGeometry& m,int p,int j,int k) {
  Vector v;
  for(int t=0;t<3;++t) {
    const float* x=m.vertex[t]+p;
    v[t]=.5f*((x[0]-x[-j])+(x[-k]-x[-j-k]));
  }
  return v;
}

__global__ void midpoint(Step s,FlowMaterial a,const float* old) {
  const auto& g=s.work.grid;
  const int p=index();
  if(p>=g.full)return;
  for(int t=0;t<3;++t) {
    const int i=t*g.full+p;
    a.midpoint[i]=.5f*(old[i]+s.trial.f[i]);
  }
  a.mid[p]=.5f*(s.trial.rho[p]+s.accepted.rho[p]);
}

__device__ Vector slope(const Mesh& g,const float* u,int p,const int* pos) {
  const int size[]={g.nx,g.ny,g.nz};
  Vector v;
  for(int d=0;d<3;++d) {
    const int h=stride(g,d);
    v[d]=pos[d]<0?u[p+h]-u[p]:pos[d]>=size[d]?u[p]-u[p-h]:.5f*(u[p+h]-u[p-h]);
  }
  return v;
}

// The transport right-hand side scratch is free until the one-lane solve.
// Store transposed velocity derivatives there for a complete one-ring stencil.
__global__ void gradients(Mesh g,FlowGeometry m,FlowMaterial a,int t,float* grad) {
  const int q=index();
  if(q>=g.n)return;
  const int p=g.expand(q);
  const int pos[]={q%g.sy-1,q/g.sy%(g.ny+2)-1,q/g.sz-1};
  const auto x=slope(g,m.cell[t],p,pos),y=slope(g,m.cell[(t+1)%3],p,pos);
  const auto z=slope(g,m.cell[(t+2)%3],p,pos);
  auto cofactor=cross(y,z);
  const float det=dot(x,cofactor);
  cofactor=divide(cofactor,det+copysignf(a.small,det));
  for(int j=0;j<3;++j) {
    const auto du=slope(g,a.midpoint+((t+j)%3)*g.full,p,pos);
    grad[j*g.n+q]=dot(du,cofactor);
  }
}

__device__ float stress(const Mesh& g,const FlowGeometry& m,int t,int d,int p,int q,
                        const float* gradient,float mu) {
  const int h=stride(g,d),r=offset(g,d);
  const int a=stride(g,(d+1)%3),b=stride(g,(d+2)%3);
  Vector basis[3],row[3],du,area;
  basis[d]=delta(m,p+h,p);
  basis[(d+1)%3]=tangent(m,p,a,b);
  basis[(d+2)%3]=tangent(m,p,b,a);
  const float w=m.weight[d][p];
  for(int k=0;k<3;++k) {
    for(int j=0;j<3;++j)row[k][j]=basis[j][(t+k)%3];
    const int i=k*g.n+q;
    du[k]=w*gradient[i]+(1.f-w)*gradient[i+r];
  }
  const float jac=dot(row[0],cross(row[1],row[2]));
  for(int k=0;k<3;++k)area[k]=cross(row[(k+1)%3],row[(k+2)%3])[d];
  return jac*dot(du,divide(area,jac))*mu;
}

__device__ float diffusivity(const FlowMaterial& a,int p,int t) {
  return t==4 ? a.turbulent[p]/.70f+a.molecular[p]/.70f : a.turbulent[p]+a.molecular[p];
}

__device__ float limiter(const Mesh& g,const FlowGeometry& m,const FlowMaterial& a,
                         int d,int p,bool low,bool high,const float* x,float mu0,
                         float mu1,float gamma,float mass) {
  const int h=stride(g,d);
  const bool l=a.fluid[p]>=.5f,r=a.fluid[p+h]>=.5f;
  if(l!=r)gamma=l?mu0:mu1;
  gamma=fmaxf(0.f,gamma);
  const bool left=mass*g.volume[p]>0.f && l && r && a.fluid[p+2*h]>=.5f;
  const float weight=m.weight[d][p];
  const float scale=(left?1.f-weight:weight)*fabsf(mass)/m.metric[d][p];
  if(scale<=gamma)return gamma;
  const float ds=left?(low?0.f:length(delta(m,p,p-h))):(high?0.f:length(delta(m,p+2*h,p+h)));
  if(ds==0.f)return scale;
  const float center=(x[p+h]-x[p])/length(delta(m,p+h,p));
  const float outer=(left?x[p]-x[p-h]:x[p+2*h]-x[p+h])/ds;
  const float eps=fmaxf(a.small,a.epsilon*fmaxf(fabsf(center),fabsf(outer)));
  const float ratio=outer/(center+copysignf(eps,center));
  return fmaxf(gamma,scale*(1.f-fminf(1.f,fmaxf(0.f,2.f*ratio))));
}

// A single face evaluation supplies diffusion, the explicit skew term and
// the transpose stress to both rows. Physical ghost mu is zero before TVD.
__global__ void faces(Step s,FlowGeometry m,FlowMaterial a,int t,bool limited,
                       float* gamma,float* skew,float* shear) {
  const auto& g=s.work.grid;
  const int c=index();
  if(c>=g.inside)return;
  const int cell=g.owner(c),q=g.row(c);
  const float* x=s.trial.f+t*g.full;
  for(int d=0;d<3;++d) {
    const int h=stride(g,d),r=offset(g,d);
    for(int j=m.patch[6*c+2*d].mark==-100;j<=1;++j) {
      const int p=j?cell:cell-h,i=j?q:q-r;
      const float w=m.weight[d][p];
      const bool high=j && m.patch[6*c+2*d+1].mark!=-100;
      const float left=j?diffusivity(a,p,t):0.f,right=high?0.f:diffusivity(a,p+h,t);
      const float mu=w*left+(1.f-w)*right;
      const int k=d*g.n+i;
      gamma[k]=limited?limiter(g,m,a,d,p,!j,high,x,left,right,mu,s.trial.face[d*g.full+p+h]):mu;
      float sum=0.f;
      for(int b=0;b<3;++b)if(d!=b) {
        const int shift=stride(g,b);
        const float slope=.25f*(x[p+shift]+x[p+h+shift]-x[p-shift]-x[p+h-shift]);
        sum+=(a.metric[d][b][p]*mu)*slope;
      }
      skew[k]=sum;
      if(t<3)shear[k]=stress(g,m,t,d,p,i,s.work.rhs,mu);
    }
  }
}

__device__ float wall_viscosity(Vector u,Vector n,float h,float mu,float rho) {
  const float vn=dot(u,n);
  const float speed=sqrtf(fmaxf(dot(u,u)-vn*vn,0.f));
  const float friction=sqrtf((mu*speed/h)/rho);
  if(rho*friction*h/mu<=10.6f)return mu;
  const float re=rho*speed*h/mu;
  float ratio=friction/speed;
  for(int i=0;i<10;++i) {
    const float value=ratio*(5.5f+logf(re*ratio)/.4f);
    const float step=.4f*(1.f-value)/(1.f+.4f*value/ratio);
    ratio+=step;
    if(!(ratio>0.f))break;
    if(fabsf(step)<ratio*1.e-5f) {
      const float wall=speed*ratio;
      return rho*(wall*wall)*h/speed;
    }
  }
  return nanf("");
}
struct Equation {
  float center,link[6],rhs;
  __device__ void traction(int t,int face,Vector n,Vector u,float tip) {
    const float drag=tip*(1.f-n[t]*n[t]);
    center+=drag;
    link[face]+=drag;
    const int i=t==0?1:0,j=t==2?1:2;
    rhs+=tip*n[t]*(n[i]*u[i]+n[j]*u[j]);
  }
  __device__ PdfRow centered(const Mesh& g,int p,const float* previous,float rate) {
    center*=.5f;
    for(int j=0;j<6;++j) {
      link[j]*=.5f;
      rhs+=link[j]*previous[p+(j%2?1:-1)*stride(g,j/2)];
    }
    rhs-=center*previous[p];
    center+=rate;
    rhs+=rate*previous[p];
    return {center,link[0],link[1],link[2],link[3],link[4],link[5],rhs};
  }
};

__device__ void wall(Equation& e,const Step& s,const FlowGeometry& m,const FlowMaterial& a,
                     int p,int q,int t,int face,bool logarithmic) {
  const auto& g=s.work.grid;
  const int d=face/2,low=face%2?p:q;
  const int j=stride(g,(d+1)%3),k=stride(g,(d+2)%3);
  auto n=cross(tangent(m,low,j,k),tangent(m,low,k,j));
  const float surface=length(n);
  n=divide(n,surface);
  const auto dx=delta(m,p,q);
  if(dot(n,dx)<0.f)for(int i=0;i<3;++i)n[i]=-n[i];
  const float h=dot(n,dx);
  float mu=a.molecular[p];
  if(logarithmic)mu=wall_viscosity(difference(a.wall_velocity,g.full,p,q),n,h,mu,s.trial.rho[p]);
  e.traction(t,face,n,difference(s.trial.f,g.full,p,q),mu*surface/(fabsf(g.volume[p])*h));
}

__device__ void immersed(Equation& e,const Step& s,const FlowGeometry& m,const FlowMaterial& a,
                         int p,int q,int t,int face,float dt) {
  const auto& g=s.work.grid;
  Vector n{{a.normal[0][p],a.normal[1][p],a.normal[2][p]}};
  const float magnitude=length(n);
  if(magnitude<=1.e-12f)return;
  n=divide(n,magnitude);
  n=divide(n,length(n));
  const int d=face/2,j=stride(g,(d+1)%3),k=stride(g,(d+2)%3);
  const auto y=divide(delta(m,p+j,p-j),2.f),z=divide(delta(m,p+k,p-k),2.f);
  const float surface=length(cross(y,z)),width=length(delta(m,p,q));
  if(surface<=a.small || width<=a.small)return;
  const float h=fmaxf(.05f*width,fminf(2.f*width,a.distance[p]<=a.small?.5f*width:a.distance[p]));
  const auto velocity=difference(s.trial.f,g.full,p,q);
  const float rho=s.trial.rho[p];
  const float mu=a.logarithmic?wall_viscosity(velocity,n,h,a.molecular[p],rho):fmaxf(a.molecular[p],0.f);
  float tip=mu*surface/(fabsf(g.volume[p])*h);
  if(tip<=0.f)return;
  if(a.target_cfl>0.f && dt>a.small) {
    const float cfl=tip*dt/fmaxf(rho,a.small);
    if(cfl>0.f && cfl<a.target_cfl)tip*=fminf(a.target_cfl/cfl,fmaxf(1.f,a.max_multiplier));
  }
  e.traction(t,face,n,velocity,tip);
}

__global__ void build(Step s,FlowGeometry m,FlowMaterial a,Projection b,float dt,int t,
                      const float* gamma,const float* skew,const float* shear) {
  const auto& g=s.work.grid;
  const int c=index();
  if(c>=g.inside)return;
  const int p=g.owner(c),q=g.row(c);
  const float volume=g.volume[p];
  Equation e{};
  for(int d=0;d<3;++d) {
    const int h=stride(g,d),r=offset(g,d),i=d*g.n+q;
    const auto* flux=s.trial.face+d*g.full;
    const float lo=m.metric[d][p-h]*gamma[i-r],hi=m.metric[d][p]*gamma[i];
    e.link[2*d]=(lo+m.weight[d][p-h]*flux[p])/volume;
    e.link[2*d+1]=(hi-(1.f-m.weight[d][p])*flux[p+h])/volume;
    e.rhs+=(skew[i]-skew[i-r])/volume;
  }
  e.center=e.link[1]+e.link[0]+e.link[3]+e.link[2]+e.link[5]+e.link[4];
  if(t<3) {
    e.rhs-=b.gradient[t][p];
    for(int d=0;d<3;++d) {
      const int i=d*g.n+q;
      e.rhs+=(shear[i]-shear[i-offset(g,d)])/volume;
    }
  }
  for(int i=0;i<6;++i) {
    const int d=i%3,j=2*d+i/3;
    const int other=p+(j%2?1:-1)*stride(g,d);
    const auto& face=m.patch[6*c+j];
    if(face.mark==-100)continue;
    if(face.mark==-2 || (face.mark==-5 && t==4))e.center-=e.link[j];
    else if(face.mark==-1 || (t<3 && (face.mark==-5 || face.mark==-50))) {
      if(face.mark!=-1)wall(e,s,m,a,p,other,t,j,face.mark==-5);
      e.rhs+=e.link[j]*face.value[t];
    } else atomicOr(b.fault,128);
    e.link[j]=0.f;
  }
  if(a.fluid[p]<.5f) {e={};e.center=1.f;}
  else if(m.inlet[p])e={};
  else for(int j=0;j<6;++j) {
    const int other=p+(j%2?1:-1)*stride(g,j/2);
    if(m.patch[6*c+j].mark==-100 && a.fluid[other]<.5f) {
      if(t<3)immersed(e,s,m,a,p,other,t,j,dt);
      else e.center-=e.link[j];
      e.link[j]=0.f;
    }
  }
  const float* old=m.history?m.history:s.accepted.f;
  const auto row=e.centered(g,p,old+t*g.full,a.mid[p]/dt);
  if(!(isfinite(row.center) && isfinite(row.rhs)))atomicOr(b.fault,256);
  s.work.rows[q]=row;
}
}  // namespace

bool prepare_flow(Resident& r,const FlowGeometry& m,const FlowMaterial& a) {
  auto s=view(r);
  if(!s.trial.f || s.layout.flow<5 || !a.midpoint || !a.mid)return false;
  midpoint<<<blocks(s.work.grid.full),threads,0,s.work.stream>>>(s,a,m.history?m.history:s.accepted.f);
  return cudaGetLastError()==cudaSuccess;
}

namespace {
bool start_rows(Step s,const FlowGeometry& m,const FlowMaterial& a,const Projection& b,
                   float dt,int t) {
  if(!s.trial.f || s.layout.flow<5 || t<0 || t==3 || t>4 || !(dt>0) ||
     !a.midpoint || !a.mid || a.mid!=b.mid || !a.molecular || !a.turbulent || !a.fluid ||
     !a.wall_velocity || !a.distance || !m.patch || !m.inlet || !b.fault)return false;
  for(int d=0;d<3;++d) {
    if(!a.normal[d] || !m.weight[d] || !m.cell[d] || !m.vertex[d] ||
       !m.metric[d] || !b.gradient[d])return false;
    for(int j=0;j<3;++j)if(!a.metric[d][j])return false;
  }
  const auto& g=s.work.grid;
  const auto stream=s.work.stream;
  static_assert(width>=7,"requires six compact scratch planes per array");
  // No initial guess or live extra RHS survives this assembly. Gather the
  // current slot in transport() only after the compact rows are ready.
  if(cudaMemsetAsync(s.work.rows,0,g.n*sizeof(PdfRow),stream)!=cudaSuccess)return false;
  if(t<3)gradients<<<blocks(g.n),threads,0,stream>>>(g,m,a,t,s.work.rhs);
  return cudaGetLastError()==cudaSuccess;
}

bool build_faces(Step s,FlowGeometry m,FlowMaterial a,int t,bool limited) {
  const auto& g=s.work.grid;
  faces<<<blocks(g.inside),threads,0,s.work.stream>>>(s,m,a,t,limited,s.work.x,
      s.work.x+3*g.n,s.work.rhs+3*g.n);
  return cudaGetLastError()==cudaSuccess;
}

bool build_rows(Step s,FlowGeometry m,FlowMaterial a,Projection b,float dt,int t) {
  const auto& g=s.work.grid;
  build<<<blocks(g.inside),threads,0,s.work.stream>>>(s,m,a,b,dt,t,s.work.x,
      s.work.x+3*g.n,s.work.rhs+3*g.n);
  return cudaGetLastError()==cudaSuccess;
}

// Use the validated, directed owner -> compact ghost links. The derivative
// stencil needs both directions. Face coefficients are indexed by the cell
// on the negative side, so only the receiving low plane is missing.
__global__ void overlap(PressureGrid map,bool derivative,bool momentum) {
  const int i=index();
  if(i>=map.directed)return;
  const auto e=map.links[i];
  const auto& source=map.tiles[e.source].step.work;
  const auto& target=map.tiles[e.target].step.work;
  const int n=source.grid.n,m=target.grid.n;
  if(derivative) {
    for(int j=0;j<3;++j)target.rhs[j*m+e.to]=source.rhs[j*n+e.from];
  } else {
    const auto& g=target.grid;
    const int d=e.to%g.sy==0?0:e.to/g.sy%(g.ny+2)==0?1:e.to/g.sz==0?2:-1;
    if(d<0)return;
    const int p=e.from+d*n,q=e.to+d*m;
    target.x[q]=source.x[p];
    target.x[q+3*m]=source.x[p+3*n];
    if(momentum)target.rhs[q+3*m]=source.rhs[p+3*n];
  }
}
}  // namespace

bool assemble_flow(Resident& r,const FlowGeometry& m,const FlowMaterial& a,const Projection& b,
                   float dt,int t,bool limited) {
  const auto s=view(r);
  return start_rows(s,m,a,b,dt,t) && build_faces(s,m,a,t,limited) && build_rows(s,m,a,b,dt,t);
}

bool assemble_flow(const Domain& d,PressureGrid map,float dt,int t) {
  if(map.stream!=d.stream || !d.stream || !map.tiles || map.directed<1)return false;
  for(const auto& tile:d.tiles) {
    const auto& f=tile.gas->flow;
    if(!start_rows(view(*tile.run),f.geo,f.fluid,f.projection,dt,t))return false;
  }
  const int count=blocks(map.directed);
  if(t<3) {
    overlap<<<count,threads,0,d.stream>>>(map,true,true);
    if(cudaGetLastError()!=cudaSuccess)return false;
  }
  for(const auto& tile:d.tiles) {
    const auto& f=tile.gas->flow;
    if(!build_faces(view(*tile.run),f.geo,f.fluid,t,f.limited[t]))return false;
  }
  overlap<<<count,threads,0,d.stream>>>(map,false,t<3);
  if(cudaGetLastError()!=cudaSuccess)return false;
  for(const auto& tile:d.tiles) {
    const auto& f=tile.gas->flow;
    if(!build_rows(view(*tile.run),f.geo,f.fluid,f.projection,dt,t))return false;
  }
  return true;
}
}  // namespace hundun::detail::device
