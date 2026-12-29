// SPDX-License-Identifier: Apache-2.0
#include "supersonic_blocks_detail.hpp"
#include "turb_model_detail.hpp"
#include "turb_metric_detail.hpp"

#include <algorithm>
#include <cmath>

namespace hundun::detail {
namespace {

void accumulate(Real3& a,Real3 d,double x) noexcept {
  a.x+=d.x*x; a.y+=d.y*x; a.z+=d.z*x;
}

double length(Real3 x) noexcept { return std::sqrt(metric::dot(x,x)); }

// One factor for all independent species and their closure at the eight
// actual vertices. This only limits the transverse part of a face flux.
void limit(const metric::Block& b,int p,const GasFace& v,double w,
           const double* weights,Real3* g) noexcept {
  const auto n=v.fractions.size;
  const metric::VertexLoss limit(b,p);
  double sum{},theta=1.;
  Real3 closure{};
  for(std::size_t k=0;k<=n;++k) {
    const auto slope=k==n?closure:g[k];
    const double y=k==n?std::max(0.,1.-sum):v.fractions.data[k];
    const double q=weights?y*w/weights[k]:y;
    theta=std::min(theta,limit.factor(q,slope));
    sum+=y;
    accumulate(closure,slope,-1.);
  }
  if(theta<1.) for(std::size_t k=0;k<n;++k)
    g[k]={g[k].x*theta,g[k].y*theta,g[k].z*theta};
}

// Physical rows du_i/dx_j. Use the local map only in direction-dependent
// filters, never to replace the integrated cell volume.
bool viscosity(const metric::Block& b,int p,const Real3* g,double density,
               const TurbulenceModel& model,double coefficient,double& mut) {
  VelocityGradient gradient{};
  for(unsigned j=0;j<3;++j)
    for(unsigned k=0;k<3;++k) gradient.value[3*j+k]=component(g[j],k);
  double nu{};
  if(model.interior==SubgridKind::vreman) {
    std::array<Real3,3> d;
    for(unsigned j=0;j<3;++j)
      d[j]=metric::difference(metric::midpoint(b.quad(p,2*j+1)),
                              metric::midpoint(b.quad(p,2*j)));
    if(!metric::vreman(gradient,d,coefficient,nu)) return false;
  } else {
    if(!eddy_viscosity(model.interior,gradient,{},std::cbrt(b.volume[p]),coefficient,nu))
      return false;
  }
  mut=density*nu;
  return std::isfinite(mut) && mut>=0.;
}

}  // namespace

bool BlockSlopes::allocate(BlockRun& s,const GasTransport& tr,std::size_t ns) {
  const auto& b=s.mesh.grid;
  mixture=tr.mixture_diffusion();
  width=5+ns+(mixture && tr.les()?ns:0);
  const auto count=s.wet.size();
  const auto total=s.slots;
  gradients.resize(total*width);
  bound.resize(total);
  if(mixture) molar_mass.resize(total);
  if(tr.les()) eddy.resize(total);
  stencil.resize(count);
  for(std::size_t i=0;i<count;++i) {
    const int p=s.wet[i];
    if(!stencil[i].build(b,p)) return false;
    Real3 centre{};
    double sensitivity{};
    for(int side=0;side<6;++side) {
      const int q=p+b.step(side);
      const auto w=stencil[i].row[side];
      if(b.wet[q]) accumulate(centre,w,-1.);
      if(b.wet[q] || s.ports.zone(p,side)<0) sensitivity+=length(w);
      if(b.wet[q] && s.slot[q]<0) return false;
    }
    bound[i]=sensitivity+length(centre);
  }
  return true;
}

// A chemistry half-step only needs current velocity gradients. In
// particular, droplets may already have changed momentum and density.
// Never sample gradients left by an RK stage or a rejected attempt.
bool BlockSlopes::mixing(MPI_Comm comm,BlockRun& s,const GasTransport& tr,
                         const GasConserved* state) {
  if(!tr.les()) return true;
  for(std::size_t i=0;i<s.wet.size();++i) {
    auto& q=s.face[s.wet[i]];
    const auto& x=state[i];
    const auto m=x.momentum_density;
    q.density=x.density;
    q.velocity={m.x/x.density,m.y/x.density,m.z/x.density};
  }
  metric::halos(comm,s.mesh.grid,s.mesh.join,3,halo,[&](int p,double* v) {
    const auto u=s.face[p].velocity;
    v[0]=u.x; v[1]=u.y; v[2]=u.z;
  },[&](int p,const double* v){s.face[p].velocity={v[0],v[1],v[2]};});
  return prepare(comm,s,tr,true);
}

bool BlockSlopes::prepare(MPI_Comm comm,const BlockRun& s,const GasTransport& tr,
                          bool velocity_only) {
  const auto& b=s.mesh.grid;
  const auto& join=s.mesh.join;
  const double* weights=mixture?tr.mechanism->weights().data():nullptr;
  if(mixture && !velocity_only) {
    const auto& w=tr.mechanism->weights();
    for(std::size_t i=0;i<s.wet.size();++i)
      molar_mass[i]=mean_mass(s.face[s.wet[i]],w);
    for(const auto& e:join.links) {
      const int q=e.cell+b.step(e.side);
      if(b.wet[e.cell] && b.wet[q]) molar_mass[s.slot[q]]=mean_mass(s.face[q],w);
    }
  }
  const auto* model=turbulence_model(tr.turbulence.kind);
  const double coefficient=model?model->coefficient(tr.turbulence):0.;
  int valid=1;
  for(std::size_t i=0;i<s.wet.size();++i) {
    const int p=s.wet[i];
    const auto& a=s.face[p];
    const auto n=a.fractions.size;
    auto* g=gradients.data()+width*i;
    std::fill_n(g,velocity_only?3:width,Real3{});
    for(int side=0;side<6;++side) {
      const int q=p+b.step(side);
      const auto w=stencil[i].row[side];
      if(!b.wet[q]) {
        // Open faces have no imposed diffusive gradient. A slip wall
        // removes only the normal velocity over the projected distance.
        if(s.ports.zone(p,side)>=0) continue;
        const auto& wall=s.ports.wall(p,side);
        if(wall.no_slip) {
          for(unsigned j=0;j<3;++j) accumulate(g[j],w,-component(a.velocity,j));
          if(!velocity_only && wall.temperature_k>0.) accumulate(g[3],w,wall.temperature_k-a.temperature_k);
          continue;
        }
        metric::Face f;
        if(!b.face(p,side,f)) { valid=0; break; }
        const double u=-metric::dot(f.area,a.velocity)/metric::dot(f.area,f.area);
        for(unsigned j=0;j<3;++j) accumulate(g[j],w,u*component(f.area,j));
        continue;
      }
      const auto& r=s.face[q];
      const auto dv=metric::difference(r.velocity,a.velocity);
      for(unsigned j=0;j<3;++j) accumulate(g[j],w,component(dv,j));
      if(velocity_only) continue;
      accumulate(g[3],w,r.temperature_k-a.temperature_k);
      accumulate(g[4],w,r.pressure_pa-a.pressure_pa);
      for(std::size_t k=0;k<n;++k) {
        const double l=a.fractions.data[k],h=r.fractions.data[k];
        const double jump=mixture?(h*molar_mass[s.slot[q]]-l*molar_mass[i])/weights[k]:h-l;
        accumulate(g[5+k],w,jump);
        if(width>5+n) accumulate(g[5+n+k],w,h-l);
      }
    }
    if(tr.les() && (!model || !viscosity(b,p,g,a.density,*model,coefficient,eddy[i])))
      valid=0;
    if(velocity_only) continue;
    if(n) limit(b,p,a,mixture?molar_mass[i]:1.,weights,g+5);
    if(width>5+n) limit(b,p,a,1.,nullptr,g+5+n);
    for(std::size_t k=0;k<width;++k) if(!metric::finite(g[k])) valid=0;
  }
  if(MPI_Allreduce(MPI_IN_PLACE,&valid,1,MPI_INT,MPI_MIN,comm)!=MPI_SUCCESS || !valid)
    return false;
  if(velocity_only) return true;
  metric::halos(comm,b,join,int(3*width+1)+int(tr.les()),halo,[&](int p,double* out) {
    const auto i=s.slot[p];
    *out++=bound[i];
    if(tr.les()) *out++=eddy[i];
    const auto* g=gradients.data()+width*i;
    for(std::size_t k=0;k<width;++k) {
      *out++=g[k].x; *out++=g[k].y; *out++=g[k].z;
    }
  },[&](int q,const double* in) {
    const auto i=s.slot[q];
    bound[i]=*in++;
    if(tr.les()) eddy[i]=*in++;
    auto* g=gradients.data()+width*i;
    for(std::size_t k=0;k<width;++k) {
      g[k]={in[0],in[1],in[2]};
      in+=3;
    }
  });
  return true;
}

metric::ViscousCell BlockSlopes::view(const BlockRun& s,int p) const noexcept {
  const auto& v=s.face[p];
  const auto n=v.fractions.size;
  const auto* g=gradients.data()+width*s.slot[p];
  metric::ViscousCell r{v,{g[0],g[1],g[2]},g[3],g[4]};
  if(!eddy.empty()) r.eddy=eddy[s.slot[p]];
  if(mixture) r.mole={g+5,n};
  if(!mixture || width>5+n) r.mass={g+width-n,n};
  return r;
}
}  // namespace hundun::detail
