// SPDX-License-Identifier: Apache-2.0
#include "pdf_blocks_detail.hpp"
#include "pdf_material_detail.hpp"
#include "io_output_detail.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace hundun::detail {
namespace {
constexpr Status reject{StatusCode::rejected_step,893U};

void exchange(GasRun& a,BlockSamples& pdf,int width) {
  const auto& s=*a.blocks;
  metric::halos(a.comm,s.mesh.grid,s.mesh.join,width,pdf.halo,[&](int p,double* out) {
    std::copy_n(pdf.specific.data()+std::size_t(s.slot[p])*width,width,out);
  },[&](int p,const double* in) {
    std::copy_n(in,width,pdf.specific.data()+std::size_t(s.slot[p])*width);
  });
}

// Least-squares derivative in physical space. A missing wet neighbour
// contributes zero normal difference, including on prescribed inlets.
Real3 gradient(const BlockRun& s,std::size_t i,const double* values,int width) {
  Real3 g{};
  const auto& b=s.mesh.grid;
  for(int side=0;side<6;++side) {
    const int q=s.wet[i]+b.step(side);
    if(!b.wet[q]) continue;
    const auto row=s.slopes.stencil[i].row[side];
    const double dx=values[std::size_t(s.slot[q])*width]-values[i*width];
    g.x+=row.x*dx; g.y+=row.y*dx; g.z+=row.z*dx;
  }
  return g;
}
}  // namespace

void BlockSamples::clear_flux() {
  std::fill(weighted.begin(),weighted.end(),Flow{});
}

bool BlockSamples::record(int cell,int side,double area,double mass,double left,double right) {
  const double bound=256.*std::numeric_limits<double>::epsilon()*
                     std::max({1.,std::abs(mass),std::abs(left),std::abs(right)});
  if(!(left>=0. && right<=0. && std::abs((left+right)-mass)<=bound)) return false;
  stage[6*std::size_t(cell)+side]={area*left,area*right};
  return true;
}

void BlockSamples::integrate(double weight) {
  for(std::size_t i=0;i<stage.size();++i) {
    weighted[i].left+=weight*stage[i].left;
    weighted[i].right+=weight*stage[i].right;
  }
}

// Advect the deviations once with the integrated, accepted carrier flows.
// The sample donor is first order, even with second-order carrier traces.
Status BlockSamples::transport(GasRun& a,double dt,bool transport_eddy) {
  auto& s=*a.blocks;
  const auto& b=s.mesh.grid;
  auto& tr=*a.input.grid.transport;
  const auto count=s.wet.size();
  const bool les=tr.les();
  // The IMEX endpoint and mixing() use the same m/rho and Vreman stencil.
  // The PDF still exchanges its own gradients and eddy values below.
  if(!transport_eddy && !s.slopes.mixing(a.comm,s,tr,s.stage.cells.data())) return reject;
  for(std::size_t i=0;i<count;++i) {
    const double rho=a.states[i].density;
    for(int k=0;k<stride;++k) specific[i*stride+k]=trial[i*stride+k]/rho;
  }
  exchange(a,*this,stride);
  if(les) {
    for(std::size_t i=0;i<count;++i)
      for(int k=0;k<material;++k)
        gradients[i*material+k]=gradient(s,i,specific.data()+k,stride);
    metric::halos(a.comm,b,s.mesh.join,3*material+1,halo,[&](int p,double* out) {
      const auto i=std::size_t(s.slot[p]);
      *out++=s.slopes.eddy[i];
      for(int k=0;k<material;++k) {
        const auto g=gradients[i*material+k];
        *out++=g.x; *out++=g.y; *out++=g.z;
      }
    },[&](int p,const double* in) {
      const auto i=std::size_t(s.slot[p]);
      s.slopes.eddy[i]=*in++;
      for(int k=0;k<material;++k,in+=3) gradients[i*material+k]={in[0],in[1],in[2]};
    });
  }
  std::fill(outgoing.begin(),outgoing.end(),0.);
  const double pr=les?tr.turbulence.turbulent_prandtl:1.;
  const double sc=les?tr.turbulence.turbulent_schmidt:1.;
  auto flux=[&](const metric::Panel& f,double* r) {
    const auto i=std::size_t(s.slot[f.p]);
    const auto flow=weighted[6*i+f.side];
    const bool wet=b.wet[f.q];
    const auto j=wet?std::size_t(s.slot[f.q]):i;
    two_way+=flow.left>0. && flow.right<0.;
    through+=flow.left-flow.right;
    const double t=wet && les?metric::weight(b,f):0.;
    if(!(t>=0. && t<=1.)) return false;
    const double mu=wet && les?(1.-t)*s.slopes.eddy[i]+t*s.slopes.eddy[j]:0.;
    for(int k=0;k<stride;++k) {
      const double l=specific[i*stride+k],h=wet?specific[j*stride+k]:0.;
      r[k]=flow.left*l+flow.right*h;
      if(mu>0. && k<material) {
        const auto g=gradients[i*material+k],v=gradients[j*material+k];
        Real3 face{g.x+t*(v.x-g.x),g.y+t*(v.y-g.y),g.z+t*(v.z-g.z)};
        const double scale=k%(width-4)==width-5?pr:sc;
        r[k]-=mu*metric::gradient_flux(f.face,h-l,face)/scale;
      }
      if(!std::isfinite(r[k])) return false;
    }
    // Check the explicit two-point sink even when the carrier is implicit.
    r[stride]=flow.left+mu*f.face.coefficient/std::min(sc,pr);
    r[stride+1]=-flow.right+mu*f.face.coefficient/std::min(sc,pr);
    return true;
  };
  auto add=[&](int p,int,double sign,const double* r) {
    const auto i=std::size_t(s.slot[p]);
    const double h=sign*dt/a.volumes[i];
    for(int k=0;k<stride;++k) trial[i*stride+k]-=h*r[k];
    outgoing[i]+=r[stride+int(sign<0.)];
  };
  if(!metric::sweep(a.comm,b,s.mesh.join,stride+2,halo,flux,add)) return reject;
  const BlockView u{s.stage.cells.data(),trial.data(),width,stride};
  const SamplePhysics model{a.input,a.input.block_pdf,work,width,false,1};
  Status result{};
  for(std::size_t i=0;i<count;++i)
    if(!(dt*outgoing[i]<=a.volumes[i]*a.states[i].density) ||
       !model.project(u,i,a.volumes[i],static_cast<const BlockView*>(nullptr),true)) {
      result=reject;
      break;
    }
  return output_collective_status(a.comm,result);
}

Status BlockSamples::mix(GasRun& a,double dt) {
  auto& s=*a.blocks;
  const auto& opt=a.input.block_pdf;
  auto& tr=*a.input.grid.transport;
  const auto ns=width-5,n=opt.fields;
  const BlockView u{s.stage.cells.data(),trial.data(),width,stride};
  const SamplePhysics model{a.input,opt,work,width,false,1};
  if(tr.les()) for(std::size_t i=0;i<s.wet.size();++i) {
    const auto& state=u.cells[i];
    const double kinetic=.5*metric::dot(state.momentum_density,state.momentum_density)/state.density;
    for(int k=0;k<material;++k) {
      const auto j=k%(ns+1);
      const double mean=j==ns?state.energy_density-kinetic:state.species_density.data[j];
      specific[i*material+k]=(mean+u(i,width+k))/state.density;
    }
  }

  if(tr.les()) exchange(a,*this,material);
  // Read the same immutable pre-noise snapshot on both sides of a partition.
  for(std::size_t i=0;i<s.wet.size();++i) {
    const auto& q=s.face[s.wet[i]];
    const double rho=u(i,0),v=a.volumes[i],mu=tr.les()?s.slopes.eddy[i]:0.;
    work.before+=rho*v*model.variance(u,i);
    if(mu>0.) {
      for(int k=0;k<material;++k) {
        const auto g=gradient(s,i,specific.data()+k,material);
        const int f=k/(ns+1);
        const auto* w=work.signs.data()+f;
        const double sc=k%(ns+1)==ns?tr.turbulence.turbulent_prandtl:tr.turbulence.turbulent_schmidt;
        work.increment[k]=rho*std::sqrt(2.*mu*dt/rho)*(w[0]*g.x+w[n]*g.y+w[2*n]*g.z)/std::sqrt(sc);
      }
      std::copy_n(trial.data()+i*stride,material,work.offset.data());
      const BlockView before{u.cells,work.offset.data(),width,0};
      model.center(u,i);
      if(!model.project(u,i,v,&before,true)) return reject;
    }
    MolecularTransportState mat{};
    double density{},alpha{};
    if(!tr.properties(q.pressure_pa,q.temperature_k,q.fractions,mat,density) ||
       !model.relax(u,i,v,mu,mat.viscosity,opt.cd,dt,0.,alpha)) return reject;
    const double ref=std::max(rho,std::abs(u(i,4)));
    center_energy_offsets(trial.data()+i*stride,ns,n,ref,EnergyCenter::last);
  }
  return {};
}

}  // namespace hundun::detail
