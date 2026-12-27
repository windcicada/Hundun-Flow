// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include <cuda_runtime.h>
#include "device_pressure_blocks.cuh"
#include "device_flow_detail.hpp"
#include "device_domain.cuh"
#include "flow_impedance_detail.hpp"

namespace hundun::detail::device {
namespace {
constexpr int threads=128;
int blocks(int n) {return (n+threads-1)/threads;}
__device__ int index() {return int(blockDim.x*blockIdx.x+threadIdx.x);}
__device__ int stride(const Mesh& g,int d) {
  return d==0 ? 1 : d==1 ? g.nx+4 : (g.nx+4)*(g.ny+4);
}
struct Vector {
  float v[3];
  __device__ float& operator[](int i) {return v[i];}
  __device__ float operator[](int i) const {return v[i];}
};
__device__ Vector cross(Vector a,Vector b) {
  return {{a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]}};
}
__device__ double norm(Vector a) {
  return sqrt(double(a[0])*a[0]+double(a[1])*a[1]+double(a[2])*a[2]);
}
__device__ Vector area(const Mesh& g,const FlowGeometry& m,int d,int l) {
  const int j=stride(g,(d+1)%3),k=stride(g,(d+2)%3);
  Vector u,v;
  for(int t=0;t<3;++t) {
    const float* x=m.vertex[t]+l;
    u[t]=.5f*((x[0]-x[-j])+(x[-k]-x[-j-k]));
    v[t]=.5f*((x[0]-x[-k])+(x[-j]-x[-j-k]));
  }
  return cross(u,v);
}
__device__ float distance(const FlowGeometry& m,int l,int r) {
  const float x=m.cell[0][r]-m.cell[0][l];
  const float y=m.cell[1][r]-m.cell[1][l];
  const float z=m.cell[2][r]-m.cell[2][l];
  return sqrtf(x*x+y*y+z*z);
}
__device__ float mass_flux(int n,int l,int r,float w,Vector a,float rho,
                           const float* past,const float* cur) {
  Vector u;
  for(int t=0;t<3;++t) {
    const int i=l+t*n,j=r+t*n;
    const float left=.5f*(past[i]+cur[i]),right=.5f*(past[j]+cur[j]);
    u[t]=w*left+(1.f-w)*right;
  }
  return rho*u[0]*a[0]+rho*u[1]*a[1]+rho*u[2]*a[2];
}
__device__ bool open_face(int mark) {
  return mark==-1 || mark==-14 || mark==-2;
}
__device__ bool boundary(int mark) {
  return open_face(mark) || mark==-5 || mark==-50;
}

__global__ void predict(Step s,FlowGeometry m,Projection a,float dt,bool partitioned) {
  const auto& g=s.work.grid;
  const int c=index();
  if(c>=g.inside)return;
  const int p=g.owner(c),n=g.full;
  const int coordinate[]={c%g.nx,c/g.nx%g.ny,c/(g.nx*g.ny)};
  const int size[]={g.nx,g.ny,g.nz};
  for(int d=0;d<3;++d) {
    const int h=stride(g,d);
    for(int high=(coordinate[d]!=0);high<=1;++high) {
      const auto& patch=m.patch[6*c+2*d+high];
      const int mark=patch.mark,l=high?p:p-h,r=l+h;
      const bool end=!high || coordinate[d]+1==size[d];
      const bool shared=end && partitioned && mark==-100;
      if(end ? !shared && !boundary(mark) : mark!=-100) {
        atomicOr(a.fault,1);continue;
      }
      // A rank boundary with an owner on the other side is internal.
      // Only the negative-side owner predicts; its peer receives that flux.
      if(shared && !high)continue;
      const bool edge=end && !shared;
      if(mark==-1)s.trial.rho[high?r:l]=patch.density;
      const float w=m.weight[d][l];
      const float rho=w*a.mid[l]+(1.f-w)*a.mid[r];
      const float* old=m.history?m.history:s.accepted.f;
      const float* past=mark==-1?old:s.trial.f;
      const bool cut=g.flag[l]!=1 || g.flag[r]!=1;
      float value;
      if(d==1 && !high && mark==-1 && m.prescribe_air) {
        const int z=stride(g,2);
        value=patch.density*patch.value[1]*(.5f*distance(m,l-1,l+1))*
              (.5f*distance(m,l-z,l+z));
      } else if(cut && !open_face(mark)) {
        value=d==1 && m.inlet[r] && !g.flag[l] ? m.supply[r] : 0.f;
      } else {
        value=mass_flux(n,l,r,w,area(g,m,d,l),rho,past,s.trial.f);
        const int i=edge?p:l,j=edge?p:r;
        if((!edge || mark==-2) && g.flag[i]==1 && g.flag[j]==1) {
          float change=0.f;
          for(int t=0;t<3;++t) {
            const float slope=w*a.gradient[t][i]+(1.f-w)*a.gradient[t][j];
            change+=slope*(m.cell[t][r]-m.cell[t][l]);
          }
          value+=dt*m.metric[d][l]*(change-(s.trial.p[r]-s.trial.p[l]));
        }
      }
      if(!isfinite(value))atomicOr(a.fault,2);
      s.trial.face[n*d+r]=value;
    }
  }
}

// Only a fluid-owned open patch has an entry. A physically open ghost may
// still be marked solid in the immersed mask.
__device__ ExitFace& law(const Projection& a,int ghost) {
  return a.exit.faces[a.exit.index[ghost]];
}

// A single tile does not allocate a domain table. Both paths use the same
// ordered surface list; the transient descriptors live for this trial only.
struct ExitGroup {
  PressureTile first;
  const PressureTile* parts;
  int count;
  __device__ const PressureTile& operator[](int i) const {return parts?parts[i]:first;}
};

__global__ void reference(ExitGroup group) {
  const auto& t=group[blockIdx.x];
  const auto& s=t.step;
  const auto& g=s.work.grid;
  const auto& a=t.projection;
  const auto& port=a.exit;
  for(int i=threadIdx.x;i<port.count;i+=blockDim.x) {
    auto& f=port.faces[i];
    const int p=f.owner;
    double normal=0.;
    for(int j=0;j<3;++j)normal+=double(t.geometry.history[p+j*g.full])*f.normal[j];
    normal*=(f.side%2?1.:-1.)/f.area;
    const double rho=s.accepted.mass[p],sound=a.sound[p];
    f.mach=fabs(normal)/sound;
    f.sound=0.;
    if(!(rho>0. && sound>fabs(normal) && isfinite(sound)))continue;
    const auto r=RadiationFace::from_owner(f.area,rho,sound,normal,port.old[p]);
    if(!(r.weight>0. && isfinite(r.mass(0.))))continue;
    f.weight=r.weight;
    f.velocity=r.velocity;
    f.sound=sound;
  }
  __syncthreads();
  if(threadIdx.x)return;
  // Preserve the order of impedance_faces within each partition.
  ExitReport sum{};
  sum.faces=port.count;
  for(int i=0;i<port.count;++i) {
    const auto& f=port.faces[i];
    const int q=f.owner+(f.side%2?1:-1)*stride(g,f.side/2);
    if(!g.flag[q])++sum.masked;
    sum.owner_mach=fmax(sum.owner_mach,f.mach);
    if(!f.sound) {++sum.invalid_owners;continue;}
    sum.weight+=f.weight;
    (f.velocity>0.?sum.positive:sum.negative)+=f.weight*f.velocity;
  }
  *port.report=sum;
}

__global__ void match_supply(ExitGroup group) {
  const auto& root=group[0].projection.exit;
  ExitReport sum{};
  for(int i=0;i<group.count;++i) {
    const auto& r=*group[i].projection.exit.report;
    sum.faces+=r.faces;
    sum.masked+=r.masked;
    sum.invalid_owners+=r.invalid_owners;
    sum.owner_mach=fmax(sum.owner_mach,r.owner_mach);
    sum.weight+=r.weight;
    sum.positive+=r.positive;
    sum.negative+=r.negative;
  }
  // feed already includes immersed fuel and is replicated on every rank.
  sum.feed=root.feed;
  sum.raw=sum.positive+sum.negative;
  if(!sum.invalid_owners && sum.weight>0. && isfinite(sum.weight) && isfinite(sum.raw)) {
    const auto fit=RadiationSupply::match(sum.feed,sum.weight,sum.positive,sum.negative);
    sum.shift=fit.addition;
    sum.scale=fit.scale;
  }
  *root.report=sum;
}

__global__ void set_law(ExitGroup group) {
  auto* sum=group[0].projection.exit.report;
  if(sum->invalid_owners || !(sum->weight>0.))return;
  const RadiationSupply fit{sum->shift,sum->scale};
  const auto& port=group[blockIdx.x].projection.exit;
  for(int i=threadIdx.x;i<port.count;i+=blockDim.x) {
    auto& f=port.faces[i];
    const RadiationFace face{f.weight,f.velocity,f.sound,f.area};
    const double shift=fit.offset(face.velocity);
    f.base=face.mass(shift);
    f.gain=float(face.gain(shift));
    if(!face.valid(shift) || !(f.gain>0.f && isfinite(f.gain)))atomicAdd(&sum->invalid_faces,1);
  }
}

// Each outlet flux has exactly one owner. Complete the new face plane
// before computing continuity, which reads both orientations per cell.
__global__ void impedance(Step s,FlowGeometry m,Projection a) {
  const auto& g=s.work.grid;
  const int c=index();
  if(c>=g.inside)return;
  const int p=g.owner(c);
  if(g.flag[p]!=1)return;
  for(int j=0;j<6;++j)if(m.patch[6*c+j].mark==-2) {
    const int d=j/2,h=stride(g,d),l=j%2?p:p-h,r=l+h;
    const float w=m.weight[d][l];
    const double rho=w*a.mid[l]+(1.f-w)*a.mid[r];
    double base;
    float gain;
    if(m.signed_exit) {
      const auto& port=law(a,j%2?r:l);
      gain=port.gain;
      base=port.base;
    } else {
      const double size=norm(area(g,m,d,l));
      gain=float(size/a.sound[p]);
      base=size*rho*(*s.trial.outlet);
    }
    const float mass=float((j%2?1.:-1.)*(base+double(gain)*s.trial.p[p]));
    if(!(gain>0 && rho>0 && isfinite(mass)) ||
       (m.signed_exit && !(a.sound[p]>0 && isfinite(a.sound[p]) && g.volume[p]>0)))
      atomicOr(a.fault,4);
    s.trial.face[g.full*d+r]=mass;
  }
}

__global__ void assemble(Step s,FlowGeometry m,Projection a,float dt) {
  const auto& g=s.work.grid;
  const int c=index();
  if(c>=g.inside)return;
  const int p=g.owner(c);
  const float v=fabsf(g.volume[p]);
  PressureRow row{};
  if(g.flag[p]==1) {
    const auto b=s.work.balance[c];
    row.fixed=b.fixed;
    row.rhs=v*b.rhs;
    for(int i=0;i<6;++i) {
      const int d=i%3,j=2*d+i/3,h=stride(g,d),l=j%2?p:p-h;
      const int mark=m.patch[6*c+j].mark;
      if(mark==-2)row.fixed+=m.signed_exit ? law(a,j%2?p+h:p-h).gain :
                                            float(norm(area(g,m,d,l))/a.sound[p]);
      else if(mark==-100 && g.flag[j%2?p+h:p-h]==1) {
        const float w=m.weight[d][l];
        row.link[j]=m.metric[d][l]*(w*dt+(1.f-w)*dt);
      }
    }
    row.center=row.fixed;
    for(int j=0;j<6;++j)row.center+=row.link[j];
    if(row.center==0. && row.rhs==0.)row.center=v;
  } else row.center=v;
  if(!(row.center>0. && isfinite(row.center) && isfinite(row.rhs)))atomicOr(a.fault,8);
  a.rows[c]=row;
}

// Neumann copy precedes all velocity gradients. The low part of the
// pressure increment is retained through differencing, including patches.
__global__ void unpack(Step s,FlowGeometry m,Projection a,const double* x) {
  const auto& g=s.work.grid;
  const int c=index();
  if(c>=g.inside)return;
  const int p=g.owner(c);
  float* dp=s.trial.f+3*g.full;
  const double value=g.flag[p]==1?x[c]:0.;
  const float upper=float(value),lower=float(value-upper);
  if(!isfinite(upper) || !isfinite(lower))atomicOr(a.fault,16);
  dp[p]=upper;a.remainder[p]=lower;
  for(int j=0;j<6;++j)if(m.patch[6*c+j].mark!=-100) {
    const int q=p+(j%2?1:-1)*stride(g,j/2);
    dp[q]=upper;a.remainder[q]=lower;
  }
}
__device__ float jump(const Mesh& g,const float* x,int r,int h,int mark) {
  const int l=r-h;
  if((g.flag[r]==1 && g.flag[l]!=0) ||
     (open_face(mark) && (g.flag[r]==1 || g.flag[l]==1)))return x[r]-x[l];
  if(g.flag[r]==1)return g.flag[r+h]==1?x[r+h]-x[r]:0.f;
  if(g.flag[l]==1)return g.flag[l-h]==1?x[l]-x[l-h]:0.f;
  if(r+2*h<g.full && g.flag[r+h]==1 && g.flag[r+2*h]==1)return x[r+2*h]-x[r+h];
  return 0.f;
}
__device__ Vector gradient(const Mesh& g,const FlowGeometry& m,int c,
                           const float* value,const float* low) {
  const int p=g.owner(c);
  Vector tangent[3],df,result;
  for(int d=0;d<3;++d) {
    const int h=stride(g,d),r=p+h;
    const int left=m.patch[6*c+2*d].mark,right=m.patch[6*c+2*d+1].mark;
    for(int t=0;t<3;++t)tangent[d][t]=.5f*(m.cell[t][r]-m.cell[t][p-h]);
    const float hi=jump(g,value,r,h,right)+(low?jump(g,low,r,h,right):0.f);
    const float lo=jump(g,value,p,h,left)+(low?jump(g,low,p,h,left):0.f);
    df[d]=.5f*(hi+lo);
  }
  const Vector i=tangent[0],j=tangent[1],k=tangent[2];
  const Vector ci=cross(j,k),cj=cross(k,i),ck=cross(i,j);
  const float det=i[0]*ci[0]+j[0]*cj[0]+k[0]*ck[0];
  for(int t=0;t<3;++t)
    result[t]=df[0]*(ci[t]/det)+df[1]*(cj[t]/det)+df[2]*(ck[t]/det);
  return result;
}

__global__ void pressure_slope(Step s,FlowGeometry m,float* x,float* y,float* z,int* fault) {
  const auto& g=s.work.grid;
  const int c=index();
  if(c>=g.inside)return;
  const int p=g.owner(c);
  const auto v=gradient(g,m,c,s.trial.p,nullptr);
  x[p]=v[0];y[p]=v[1];z[p]=v[2];
  if(!isfinite(v[0]) || !isfinite(v[1]) || !isfinite(v[2]))atomicOr(fault,512);
}
__global__ void correct(Step s,FlowGeometry m,Projection a,float dt) {
  const auto& g=s.work.grid;
  const int c=index();
  if(c>=g.inside)return;
  const int p=g.owner(c),n=g.full;
  if(g.flag[p]!=1)return;
  const float* dp=s.trial.f+3*n;
  const float* low=a.remainder;
  const double delta=double(dp[p])+low[p];
  const auto& row=a.rows[c];
  const auto grad=gradient(g,m,c,dp,low);
  for(int d=0;d<3;++d) {
    const int h=stride(g,d),r=p+h;
    const int left=m.patch[6*c+2*d].mark,right=m.patch[6*c+2*d+1].mark;
    if(right==-100 && g.flag[r]==1)
      s.trial.face[d*n+r]-=row.link[2*d+1]*((dp[r]-dp[p])+(low[r]-low[p]));
    for(int j=0;j<2;++j)if((j?right:left)==-2) {
      const float gain=m.signed_exit ? law(a,j?p+h:p-h).gain :
                                       float(norm(area(g,m,d,j?p:p-h))/a.sound[p]);
      float& mass=s.trial.face[d*n+(j?r:p)];
      mass=float(mass+(j?gain:-gain)*delta);
      if(m.signed_exit && !isfinite(mass))atomicOr(a.fault,4);
    }
    float& u=s.trial.f[d*n+p];
    u-=dt/a.mid[p]*grad[d];
    if(!isfinite(u))atomicOr(a.fault,32);
  }
  a.pressure[p]+=delta;
  s.trial.p[p]=float(a.pressure[p]);
  if(!isfinite(s.trial.p[p]))atomicOr(a.fault,32);
}

__device__ bool opened(const Mesh& g,const FlowGeometry& m,int p) {
  const int x=p%(g.nx+4)-2,y=p/(g.nx+4)%(g.ny+4)-2,z=p/stride(g,2)-2;
  const int k[]={x,y,z},n[]={g.nx,g.ny,g.nz},h[]={1,g.nx,g.nx*g.ny};
  int c=0,face=-1;
  for(int d=0;d<3;++d) {
    if(k[d]>=0 && k[d]<n[d])c+=k[d]*h[d];
    else {
      if(face>=0 || k[d]<-1 || k[d]>n[d])return false;
      face=2*d+(k[d]==n[d]);
      if(face%2)c+=(n[d]-1)*h[d];
    }
  }
  return face>=0 && g.flag[g.owner(c)] && open_face(m.patch[6*c+face].mark);
}
__global__ void mask(Step s,FlowGeometry m,int component) {
  const auto& g=s.work.grid;
  const int p=index();
  if(p>=g.full || g.flag[p] || opened(g,m,p))return;
  for(int t=0;t<3;++t)if(component==t || component==2)s.trial.f[p+t*g.full]=0.f;
}
__global__ void patch_values(Step s,FlowGeometry m,int t) {
  const auto& g=s.work.grid;
  const int c=index();
  if(c>=g.inside)return;
  const int p=g.owner(c),n=g.full;
  float* u=s.trial.f;
  for(int side=0;side<6;++side) {
    const auto& b=m.patch[6*c+side];
    if(b.mark==-100)continue;
    const int d=side/2,q=p+(side%2?1:-1)*stride(g,d);
    if(b.mark==-1 || b.mark==-14)u[t*n+q]=b.value[t];
    else if(t==4 || (m.signed_exit && b.mark==-2))u[t*n+q]=u[t*n+p];
    else if(b.mark==-5 || b.mark==-50)u[t*n+q]=b.value[t];
    else if(b.mark==-2 && t==2) {
      const int j=(d+1)%3,k=(d+2)%3;
      for(int a=0;a<3;++a)u[a*n+q]=u[a*n+p];
      if((side%2?-1.f:1.f)*u[d*n+p]>0.f) {
        constexpr float cosine=-4.371138828673793e-8f;
        const float val=u[k*n+p]+cosine*u[j*n+p];
        u[d*n+q]=side%2?-0.f:0.f;
        u[k*n+q]=float(double(val)-double(cosine)*u[j*n+p]);
      }
    }
  }
}

// Each outer edge depends only on two completed physical patch planes.
// The last admissible pair in the CPU's x,y / z,x / y,z order owns a corner.
__global__ void edges(Step s,FlowGeometry m,int t,bool corner,int cuts) {
  const auto& g=s.work.grid;
  const int p=index();
  if(p>=g.full)return;
  const int k[]={p%(g.nx+4)-2,p/(g.nx+4)%(g.ny+4)-2,p/stride(g,2)-2};
  const int n[]={g.nx,g.ny,g.nz};
  int h[3]{},count=0;
  bool physical[3]{};
  for(int d=0;d<3;++d) {
    if(k[d]<-1 || k[d]>n[d])return;
    if(k[d]==-1 || k[d]==n[d]) {
      h[d]=(k[d]==-1?1:-1)*stride(g,d);
      physical[d]=!(cuts&(1<<(2*d+(k[d]==n[d]))));
      ++count;
    }
  }
  if(count!=(corner?3:2))return;
  // Preserve the exchanged value if fewer than two physical planes meet.
  int d;
  if(physical[1] && physical[2])d=1;
  else if(physical[2] && physical[0])d=2;
  else if(physical[0] && physical[1])d=0;
  else return;
  float* x=s.trial.f+t*g.full;
  const int a=h[d],b=h[(d+1)%3],c=h[(d+2)%3];
  const float l=distance(m,p,p+a),r=distance(m,p,p+b);
  if(!corner)x[p]=(l*x[p+b]+r*x[p+a])/(l+r);
  else {
    const float v=distance(m,p,p+c);
    x[p]=.5f*((l+r)*x[p+c]+(l+v)*x[p+b]+(r+v)*x[p+a])/(l+r+v);
  }
}
__global__ void normal(Step s,FlowGeometry m,Projection a) {
  const auto& g=s.work.grid;
  const int c=index();
  if(c>=g.inside)return;
  const int p=g.owner(c),n=g.full;
  // Refresh only the stored gauge at physical ghosts after the last
  // correction. The double trial remains an interior EOS unknown.
  for(int j=0;j<6;++j)if(m.patch[6*c+j].mark!=-100) {
    const int q=p+(j%2?1:-1)*stride(g,j/2);
    s.trial.p[q]=s.trial.p[p];
  }
  if(g.flag[p]!=1)return;
  for(int j=0;j<6;++j)if(m.patch[6*c+j].mark==-2) {
    const int d=j/2,h=stride(g,d),l=j%2?p:p-h,r=l+h,q=j%2?r:l;
    const float w=m.weight[d][l],rho=w*a.mid[l]+(1.f-w)*a.mid[r];
    auto v=area(g,m,d,l);
    auto* outlet=m.signed_exit ? &law(a,q) : nullptr;
    if(outlet)for(int t=0;t<3;++t)v[t]=outlet->normal[t];
    const double size=outlet?outlet->area:norm(v);
    const double den=(j%2?1.-w:double(w))*rho*size*size;
    float* u=s.trial.f;
    const double goal=s.trial.face[d*n+r];
    if(outlet) {
      outlet->mach=fabs(goal)/(rho*size)/a.sound[p];
      outlet->rebuilt=-1.;  // incomplete until the velocity has been reconstructed
      if(!(fabs(goal)<rho*size*a.sound[p])) {atomicOr(a.fault,64);continue;}
    }
    const double scale=(goal-mass_flux(n,l,r,w,v,rho,u,u))/den;
    if(!(den>0. && isfinite(scale))) {atomicOr(a.fault,64);continue;}
    for(int t=0;t<3;++t)u[t*n+q]=float(u[t*n+q]+scale*v[t]);
    if(outlet) {
      outlet->rebuilt=fabs(double(mass_flux(n,l,r,w,v,rho,u,u))-goal);
      if(!isfinite(outlet->rebuilt))atomicOr(a.fault,64);
    }
  }
}
// Check the corrected face using the committed single-precision gauge and
// flux, after velocity reconstruction and before final material work.
__global__ void exit_balance(ExitGroup group) {
  const int rank=index();
  if(rank>=group.count)return;
  const auto& t=group[rank];
  const auto& g=t.step.work.grid;
  const auto& a=t.projection.exit;
  ExitReport sum=*a.report;
  sum.invalid_faces=sum.reverse_faces=0;
  sum.base=sum.wave=sum.error=sum.gain=sum.mach=0.;
  sum.net=sum.reverse=sum.rebuilt=sum.area=sum.reverse_area=0.;
  for(int i=0;i<a.count;++i) {
    const auto& f=a.faces[i];
    const int d=f.side/2,r=f.owner+(f.side%2?stride(g,d):0);
    const double mass=(f.side%2?1.:-1.)*t.step.trial.face[d*g.full+r];
    const double wave=f.gain*double(t.step.trial.p[f.owner]);
    sum.mach=fmax(sum.mach,f.mach);
    if(!(isfinite(mass) && isfinite(wave) && f.rebuilt>=0. && isfinite(f.rebuilt) &&
         isfinite(f.mach))) {
      ++sum.invalid_faces;
      continue;
    }
    sum.base+=f.base;
    sum.wave+=wave;
    sum.error+=fabs(mass-f.base-wave);
    sum.gain+=f.gain;
    sum.net+=mass;
    sum.rebuilt+=f.rebuilt;
    sum.area+=f.area;
    if(mass<0.) {
      ++sum.reverse_faces;
      sum.reverse+=mass;
      sum.reverse_area+=f.area;
    }
  }
  *a.report=sum;
}

__global__ void sum_exits(ExitGroup group) {
  auto& sum=*group[0].projection.exit.report;
  for(int i=1;i<group.count;++i) {
    const auto& part=*group[i].projection.exit.report;
    sum.invalid_faces+=part.invalid_faces;
    sum.reverse_faces+=part.reverse_faces;
    sum.base+=part.base;
    sum.wave+=part.wave;
    sum.error+=part.error;
    sum.gain+=part.gain;
    sum.mach=fmax(sum.mach,part.mach);
    sum.net+=part.net;
    sum.reverse+=part.reverse;
    sum.rebuilt+=part.rebuilt;
    sum.area+=part.area;
    sum.reverse_area+=part.reverse_area;
  }
}

__device__ void combine(PressureTotals& a,const PressureTotals& b) {
  a.residual+=b.residual;a.absolute+=b.absolute;a.storage+=b.storage;
  a.peak=fmax(a.peak,b.peak);
  a.boundary+=b.boundary;a.outflow+=b.outflow;a.reverse+=b.reverse;
  a.capacity+=b.capacity;a.area_rho+=b.area_rho;
  a.admittance+=b.admittance;a.wave+=b.wave;
}
__device__ void reduce(PressureTotals& local,PressureTotals* partial) {
  __shared__ PressureTotals pool[threads];
  const int t=threadIdx.x;
  pool[t]=local;
  for(int n=threads/2;n>0;n/=2) {
    __syncthreads();
    if(t<n)combine(pool[t],pool[t+n]);
  }
  if(!t)*partial=pool[0];
}
__device__ PressureTotals sample_cell(const Step& s,const FlowGeometry& m,const Projection& a,int c) {
  const auto& g=s.work.grid;
  PressureTotals sum{};
  if(c<g.inside && g.flag[g.owner(c)]==1) {
    const int p=g.owner(c);
    const auto b=s.work.balance[c];
    sum.residual=b.error;sum.absolute=sum.peak=fabs(b.error);
    sum.storage=b.rate;sum.capacity=g.volume[p]*s.work.slope[p];
    for(int j=0;j<6;++j) {
      const int mark=m.patch[6*c+j].mark;
      const int d=j/2,h=stride(g,d),q=p+(j%2?h:-h);
      if(mark==-100 && g.flag[q]==1)continue;
      const int l=j%2?p:q,r=l+h;
      const double mass=(j%2?1.:-1.)*s.trial.face[d*g.full+r];
      sum.boundary+=mass;
      if(mark!=-2)continue;
      sum.outflow+=mass;sum.reverse+=fmin(0.,mass);
      const double size=norm(area(g,m,d,l));
      const float w=m.weight[d][l];
      const double gain=m.signed_exit ? law(a,q).gain : float(size/a.sound[p]);
      sum.area_rho+=size*(w*a.mid[l]+(1.f-w)*a.mid[r]);
      sum.admittance+=gain;
      sum.wave+=gain*s.trial.p[p];
    }
  }
  return sum;
}
__global__ void measure(Step s,FlowGeometry m,Projection a,PressureTotals* partial) {
  auto sum=sample_cell(s,m,a,index());
  reduce(sum,partial+blockIdx.x);
}

// The spatial IJ permutation preserves the single-grid x-fast reduction
// tree. Each rank contributes only its owned cells, with one row even in
// solids. Check reciprocal face coefficients before accepting a joined solve.
__global__ void gather(PressureGrid a,int n) {
  const int i=index();
  PressureTotals sum{};
  if(i<n) {
    const auto q=a.cell[i];
    const auto& t=a.tiles[q.rank];
    const auto& row=t.projection.rows[q.local];
    a.rows[i]=row;
    sum=sample_cell(t.step,t.geometry,t.projection,q.local);
    for(int j=0;j<6;++j)if(q.received&(1u<<j)) {
      const int stride=j<2?1:j<4?a.extent.x:a.extent.x*a.extent.y;
      const auto other=a.cell[i+(j%2?stride:-stride)];
      const auto& u=a.tiles[other.rank];
      if(!(other.received&(1u<<(j^1))) || other.rank==q.rank ||
         row.link[j]!=u.projection.rows[other.local].link[j^1])atomicOr(a.fault,16);
      if(row.link[j]!=0.f)atomicAdd(a.active,1);
    }
  }
  reduce(sum,a.totals+blockIdx.x);
}

__global__ void scatter(PressureGrid a,const double* x,int n) {
  const int i=index();
  if(i<n) {
    const auto q=a.cell[i];
    a.tiles[q.rank].increment[q.local]=x[i];
  }
}
__global__ void total(PressureTotals* parts,int count,int* fault) {
  PressureTotals sum{};
  for(int i=threadIdx.x;i<count;i+=threads)combine(sum,parts[i]);
  reduce(sum,parts);
  if(!threadIdx.x) {
    const auto& x=*parts;
    if(!isfinite(x.residual) || !isfinite(x.absolute) || !isfinite(x.storage) ||
       !isfinite(x.boundary) || !isfinite(x.capacity) || !isfinite(x.area_rho) ||
       !isfinite(x.admittance) || !isfinite(x.wave))atomicOr(fault,1024);
  }
}

__global__ void close_step(Step s,const PressureTotals* parts,float dt,int* fault,
                            const double* shared,bool radiation) {
  const int p=index();
  if(p>=s.work.grid.full)return;
  s.trial.dpdt[p]=(s.trial.p[p]-s.accepted.p[p])/dt;
  if(!isfinite(s.trial.dpdt[p]))atomicOr(fault,2048);
  if(p)return;
  if(radiation) {
    *s.trial.outlet=0.;
    return;
  }
  if(shared) {
    *s.trial.outlet=*shared;
    return;
  }
  // U is constant inside the step. Advance its conjugate outlet mode
  // exactly once after the last physical-density residual has converged.
  const auto& x=*parts;
  if(!(x.capacity>0. && x.area_rho>0. && x.admittance>0.)) {atomicOr(fault,2048);return;}
  const double next=*s.accepted.outlet+dt*(x.admittance/(4.*x.capacity))*(x.wave/x.area_rho);
  if(isfinite(next))*s.trial.outlet=next;
  else atomicOr(fault,2048);
}
bool ready(const Step& s,const FlowGeometry& m,const Projection& a) {
  if(!s.trial.f || s.layout.flow<5 || !a.mid || !a.pressure || !a.rows ||
     !a.remainder || !a.fault || !a.sound || !m.patch || !m.inlet || !m.supply)return false;
  if(m.signed_exit && (!m.history || !s.accepted.mass || !a.exit.old || !a.exit.report ||
      (a.exit.count && (!a.exit.faces || !a.exit.index))))return false;
  for(int t=0;t<3;++t)
    if(!m.weight[t] || !m.metric[t] || !m.cell[t] || !m.vertex[t] || !a.gradient[t])return false;
  return true;
}
}  // namespace

int pressure_blocks(int inside) noexcept {return inside>0?1+(inside-1)/threads:0;}

bool prepare_exit(Resident& r,const FlowGeometry& m,const Projection& a,
                  const PressureGrid* grid,ExitReport& out) {
  const auto s=view(r);
  if(!m.signed_exit || !ready(s,m,a))return false;
  const ExitGroup group{{s,m,a,nullptr,{}},grid?grid->tiles:nullptr,grid?grid->count:1};
  reference<<<group.count,threads,0,s.work.stream>>>(group);
  if(cudaGetLastError()!=cudaSuccess)return false;
  match_supply<<<1,1,0,s.work.stream>>>(group);
  if(cudaGetLastError()!=cudaSuccess)return false;
  set_law<<<group.count,threads,0,s.work.stream>>>(group);
  return cudaGetLastError()==cudaSuccess && read_scalars(r,&out,a.exit.report,sizeof(out)) &&
         out.faces>0 && out.weight>0. && std::isfinite(out.weight) && std::isfinite(out.raw) &&
         !out.invalid_owners && !out.invalid_faces;
}

bool measure_exit(Resident& r,const FlowGeometry& m,const Projection& a,
                  const PressureGrid* grid,ExitReport& out) {
  const auto s=view(r);
  const ExitGroup group{{s,m,a,nullptr,{}},grid?grid->tiles:nullptr,grid?grid->count:1};
  exit_balance<<<blocks(group.count),threads,0,s.work.stream>>>(group);
  if(cudaGetLastError()!=cudaSuccess)return false;
  if(group.count>1)sum_exits<<<1,1,0,s.work.stream>>>(group);
  return cudaGetLastError()==cudaSuccess && read_scalars(r,&out,a.exit.report,sizeof(out)) &&
         !out.invalid_faces;
}

bool pressure_gradient(Resident& r,const FlowGeometry& m,float* const* out,int* fault) {
  auto s=view(r);
  if(!s.trial.p || !m.patch || !out || !fault)return false;
  for(int d=0;d<3;++d) {
    if(!out[d] || !m.cell[d])return false;
    if(cudaMemsetAsync(out[d],0,sizeof(float)*s.work.grid.full,s.work.stream)!=cudaSuccess)return false;
  }
  pressure_slope<<<blocks(s.work.grid.inside),threads,0,s.work.stream>>>(s,m,out[0],out[1],out[2],fault);
  return cudaGetLastError()==cudaSuccess;
}
bool pressure_totals(Resident& r,const FlowGeometry& m,const Projection& a,PressureTotals* parts) {
  auto s=view(r);
  if(!ready(s,m,a) || !parts)return false;
  const int count=pressure_blocks(s.work.grid.inside);
  measure<<<count,threads,0,s.work.stream>>>(s,m,a,parts);
  if(cudaGetLastError()!=cudaSuccess)return false;
  total<<<1,threads,0,s.work.stream>>>(parts,count,a.fault);
  return cudaGetLastError()==cudaSuccess;
}
bool finish_pressure(Resident& r,const PressureTotals* parts,float dt,int* fault,bool radiation) {
  auto s=view(r);
  if(!s.trial.p || !parts || !fault || !(dt>0.f))return false;
  close_step<<<blocks(s.work.grid.full),threads,0,s.work.stream>>>(s,parts,dt,fault,nullptr,radiation);
  return cudaGetLastError()==cudaSuccess;
}

bool predict_flux(Resident& r,const FlowGeometry& m,const Projection& a,float dt) {
  auto s=view(r);
  if(!ready(s,m,a) || !(dt>0.f))return false;
  predict<<<blocks(s.work.grid.inside),threads,0,s.work.stream>>>(s,m,a,dt,false);
  return cudaGetLastError()==cudaSuccess;
}
bool assemble_pressure(Resident& r,const FlowGeometry& m,const Projection& a,float dt) {
  auto s=view(r);
  if(!ready(s,m,a) || !(dt>0.f))return false;
  const auto b=blocks(s.work.grid.inside);
  impedance<<<b,threads,0,s.work.stream>>>(s,m,a);
  if(cudaGetLastError()!=cudaSuccess || !project(r,dt))return false;
  assemble<<<b,threads,0,s.work.stream>>>(s,m,a,dt);
  return cudaGetLastError()==cudaSuccess;
}
bool correct_pressure(Resident& r,const FlowGeometry& m,const Projection& a,float dt,
                      const double* solution) {
  auto s=view(r);
  if(!ready(s,m,a) || !(dt>0.f) || !solution)return false;
  const auto& g=s.work.grid;
  const auto stream=s.work.stream;
  if(cudaMemsetAsync(s.trial.f+3*g.full,0,sizeof(float)*g.full,stream)!=cudaSuccess ||
     cudaMemsetAsync(a.remainder,0,sizeof(float)*g.full,stream)!=cudaSuccess)return false;
  unpack<<<blocks(g.inside),threads,0,stream>>>(s,m,a,solution);
  if(cudaGetLastError()!=cudaSuccess)return false;
  correct<<<blocks(g.inside),threads,0,stream>>>(s,m,a,dt);
  return cudaGetLastError()==cudaSuccess;
}

bool collect_pressure(PressureGrid a) {
  if(!a.stream || !a.totals || !a.active || !a.rows || !a.fault)return false;
  const int n=a.extent.inside(),count=pressure_blocks(n);
  if(!count || cudaMemsetAsync(a.active,0,sizeof(int),a.stream)!=cudaSuccess)return false;
  gather<<<count,threads,0,a.stream>>>(a,n);
  if(cudaGetLastError()!=cudaSuccess)return false;
  total<<<1,threads,0,a.stream>>>(a.totals,count,a.fault);
  return cudaGetLastError()==cudaSuccess;
}

bool correct_pressure(PressureGrid a,const PressureTile* host,float dt,const double* x) {
  if(!host || !a.stream || !x || !(dt>0.f))return false;
  const int n=a.extent.inside();
  scatter<<<blocks(n),threads,0,a.stream>>>(a,x,n);
  if(cudaGetLastError()!=cudaSuccess)return false;
  for(int b=0;b<a.count;++b) {
    const auto& t=host[b];
    const auto& g=t.step.work.grid;
    if(!ready(t.step,t.geometry,t.projection) ||
       cudaMemsetAsync(t.step.trial.f+3*g.full,0,sizeof(float)*g.full,a.stream)!=cudaSuccess ||
       cudaMemsetAsync(t.projection.remainder,0,sizeof(float)*g.full,a.stream)!=cudaSuccess)return false;
    unpack<<<blocks(g.inside),threads,0,a.stream>>>(t.step,t.geometry,t.projection,t.increment);
    if(cudaGetLastError()!=cudaSuccess)return false;
  }
  // Both FP32 parts must reach the opposite pressure stencil before any
  // velocity or outgoing face update reads the interface.
  if(!exchange_pressure(a,true))return false;
  for(int b=0;b<a.count;++b) {
    const auto& t=host[b];
    const int count=blocks(t.step.work.grid.inside);
    correct<<<count,threads,0,a.stream>>>(t.step,t.geometry,t.projection,dt);
    if(cudaGetLastError()!=cudaSuccess)return false;
  }
  return exchange_pressure(a);
}

bool finish_flow_slot(Resident& r,const FlowGeometry& m,int t) {
  auto s=view(r);
  if(!s.trial.f || !m.patch || t<0 || t==3 || t>4 || s.layout.flow<5)return false;
  const auto stream=s.work.stream;
  const int all=blocks(s.work.grid.full),cells=blocks(s.work.grid.inside);
  if(t<3)mask<<<all,threads,0,stream>>>(s,m,t);
  patch_values<<<cells,threads,0,stream>>>(s,m,t);
  edges<<<all,threads,0,stream>>>(s,m,t,false,0);
  edges<<<all,threads,0,stream>>>(s,m,t,true,0);
  if(t<3)mask<<<all,threads,0,stream>>>(s,m,t);
  return cudaGetLastError()==cudaSuccess;
}

bool finish_velocity(Resident& r,const FlowGeometry& m,const Projection& a) {
  auto s=view(r);
  if(!ready(s,m,a))return false;
  const auto stream=s.work.stream;
  const int all=blocks(s.work.grid.full),cells=blocks(s.work.grid.inside);
  mask<<<all,threads,0,stream>>>(s,m,2);
  for(int t=0;t<3;++t) {
    patch_values<<<cells,threads,0,stream>>>(s,m,t);
    edges<<<all,threads,0,stream>>>(s,m,t,false,0);
    edges<<<all,threads,0,stream>>>(s,m,t,true,0);
    if(cudaGetLastError()!=cudaSuccess)return false;
  }
  normal<<<cells,threads,0,stream>>>(s,m,a);
  return cudaGetLastError()==cudaSuccess;
}

// PredictorBoundary::apply updates physical planes on both sides of the
// halo transfer. Projected velocity has a two-layer exchange with edges.
namespace {
bool complete_slot(const Domain& d,int t,bool projected) {
  const bool apply_mask=t<3 && (!projected || t==0);
  for(const auto& tile:d.tiles) {
    const auto s=view(*tile.run);
    const auto& m=tile.gas->flow.geo;
    if(apply_mask)mask<<<blocks(tile.grid.full),threads,0,d.stream>>>(s,m,projected?2:t);
    patch_values<<<blocks(tile.grid.inside),threads,0,d.stream>>>(s,m,t);
    if(cudaGetLastError()!=cudaSuccess)return false;
  }
  if(!halo(d,[t](const Tile& b,Step s){return s.trial.f+t*b.grid.full;},1,2,projected))
    return false;
  for(const auto& tile:d.tiles) {
    const auto s=view(*tile.run);
    const auto& m=tile.gas->flow.geo;
    const int all=blocks(tile.grid.full),cells=blocks(tile.grid.inside);
    int cuts=0;
    for(int side=0;side<6;++side)if(tile.peer[side]>=0)cuts|=1<<side;
    patch_values<<<cells,threads,0,d.stream>>>(s,m,t);
    edges<<<all,threads,0,d.stream>>>(s,m,t,false,cuts);
    edges<<<all,threads,0,d.stream>>>(s,m,t,true,cuts);
    if(apply_mask && !projected)mask<<<all,threads,0,d.stream>>>(s,m,t);
    if(cudaGetLastError()!=cudaSuccess)return false;
  }
  return true;
}
}  // namespace

bool finish_flow_slot(const Domain& d,int t) {
  return t>=0 && t<=4 && t!=3 && complete_slot(d,t,false);
}

bool predict_flux(const Domain& d,PressureGrid a,float dt) {
  for(const auto& tile:d.tiles) {
    const auto s=view(*tile.run);
    const auto& f=tile.gas->flow;
    if(!ready(s,f.geo,f.projection) || !(dt>0.f))return false;
    predict<<<blocks(tile.grid.inside),threads,0,d.stream>>>(s,f.geo,f.projection,dt,true);
    if(cudaGetLastError()!=cudaSuccess)return false;
  }
  return exchange_pressure(a);
}

bool finish_velocity(const Domain& d) {
  for(int t=0;t<3;++t)if(!complete_slot(d,t,true))return false;
  for(const auto& tile:d.tiles) {
    const auto s=view(*tile.run);
    const auto& f=tile.gas->flow;
    normal<<<blocks(tile.grid.inside),threads,0,d.stream>>>(s,f.geo,f.projection);
    if(cudaGetLastError()!=cudaSuccess)return false;
  }
  return halo(d,[](const Tile&,Step s){return s.trial.p;},1,2,true);
}

bool finish_pressure(const Domain& d,PressureGrid a,float dt) {
  if(d.tiles.empty())return false;
  const bool radiation=d.tiles.front().gas->flow.geo.signed_exit;
  if(!finish_pressure(d.root(),a.totals,dt,a.fault,radiation))return false;
  const auto* speed=view(d.root()).trial.outlet;
  for(std::size_t i=1;i<d.tiles.size();++i) {
    const auto s=view(*d.tiles[i].run);
    close_step<<<blocks(s.work.grid.full),threads,0,d.stream>>>(s,a.totals,dt,a.fault,speed,radiation);
    if(cudaGetLastError()!=cudaSuccess)return false;
  }
  return true;
}
}  // namespace hundun::detail::device
