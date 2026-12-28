// SPDX-License-Identifier: Apache-2.0
#include "supersonic_transport_detail.hpp"
#include "supersonic_face_detail.hpp"
#include "chem_material_detail.hpp"

#include <algorithm>
#include <cmath>

namespace hundun::detail {
namespace {

// Keep the fraction reconstructed at each of the four physical corners
// nonnegative, including the implicit last species. One common factor
// preserves the zero sum of gradients. This limits only the transverse
// correction, leaving the normal two-point difference intact.
void bound_fractions(const GasGrid& grid,std::size_t i,const GasFace& cell,
                     const GasMechanism* gas,double* grad) noexcept {
  const auto size=grid.size(i);
  const auto& col=grid.columns.data[i%grid.cells.x];
  const double line=.5*(grid.slope(i,0)+grid.slope(i,1));
  const double scale=size.y/(col.left+col.right);
  const double weight=gas?mean_mass(cell,gas->weights()):1.;
  const auto n=cell.fractions.size;
  double sum{},sx{},sy{},factor=1.;
  for(std::size_t k=0;k<=n;++k) {
    const double y=k==n?1.-sum:cell.fractions.data[k];
    const double value=gas?y*weight/gas->weights()[k]:y;
    const double gx=k==n?-sx:grad[2*k],gy=k==n?-sy:grad[2*k+1];
    const double along=.5*size.x*(gx+line*gy),across=scale*std::abs(gy);
    const double loss=std::max(along+col.left*across,-along+col.right*across);
    if(loss>value) factor=std::min(factor,value/loss);
    sum+=y;sx+=gx;sy+=gy;
  }
  if(factor<1.) for(std::size_t k=0;k<2*n;++k) grad[k]*=factor;
}

}  // namespace

// The computational lines have directions (1,s,0), (0,1,0), (0,0,1).
// Process y before x so the chain rule can use the local y derivative.
// At a corner use the two actual centre-to-centre paths separately.
void GasTransport::channel_slopes(const GasGrid& grid,const GasFace* cells,std::size_t i,
                                   unsigned d,const GasNeighbor& low,const GasNeighbor& high) noexcept {
  const auto& cell=cells[i];
  const auto& left=low.port?cell:cells[low.index];
  const auto& right=high.port?cell:cells[high.index];
  const auto n=cell.fractions.size;
  const double h=component(grid.size(i),d);
  const double a=.5*(low.width+h),b=.5*(high.width+h);
  const double west=d?0.:grid.path_slope(i,-1,low.port!=nullptr);
  const double east=d?0.:grid.path_slope(i,1,high.port!=nullptr);
  const double slope=(b*west+a*east)/(a+b);
  auto* grad=scalar_slopes.data()+i*2*(n+2);
  if(!d) for(unsigned k=0;k<3;++k) gradient[i][3*k]-=slope*gradient[i][3*k+1];
  auto derivative=[&](std::size_t k,double u,double v,double w,bool lo,bool hi) {
    const double gy=d?0.:grad[2*k+1];
    // One-sided estimates at open or insulating boundaries supply the
    // transverse correction only. The wall flux itself is prescribed.
    const double back=(v-u)/a-west*gy,forward=(w-v)/b-east*gy;
    grad[2*k+d]=lo?(hi?(b*back+a*forward)/(a+b):back):hi?forward:0.;
  };
  const double tl=low.port?low.port->wall_temperature:0.;
  const double th=high.port?high.port->wall_temperature:0.;
  derivative(0,tl?2.*tl-cell.temperature_k:left.temperature_k,cell.temperature_k,
             th?2.*th-cell.temperature_k:right.temperature_k,!low.port || tl,!high.port || th);
  if(mixture_diffusion() && n) {
    const auto& weights=mechanism->weights();
    const auto wl=mean_mass(left,weights),wc=mean_mass(cell,weights),wr=mean_mass(right,weights);
    for(std::size_t k=0;k<n;++k)
      derivative(k+1,left.fractions.data[k]*wl/weights[k],cell.fractions.data[k]*wc/weights[k],
                 right.fractions.data[k]*wr/weights[k],!low.port,!high.port);
  } else for(std::size_t k=0;k<n;++k)
    derivative(k+1,left.fractions.data[k],cell.fractions.data[k],right.fractions.data[k],
               !low.port,!high.port);
  derivative(n+1,left.pressure_pa,cell.pressure_pa,right.pressure_pa,!low.port,!high.port);
  if(!d && n) bound_fractions(grid,i,cell,mixture_diffusion()?mechanism:nullptr,grad+2);
  if(mixture_diffusion() && les() && n) {
    grad=mass_slopes.data()+i*2*n;
    for(std::size_t k=0;k<n;++k)
      derivative(k,left.fractions.data[k],cell.fractions.data[k],right.fractions.data[k],
                 !low.port,!high.port);
    if(!d) bound_fractions(grid,i,cell,nullptr,grad);
  }
}

GasDerivative GasTransport::channel_flux(const GasGrid& grid,const GasFace* cells,
                                          std::size_t l,std::size_t r,unsigned d,int side,
                                          const GasPort& port,Real3 n,double* velocity,
                                          double* strain) const noexcept {
  const auto& a=cells[l];
  const auto& b=cells[r];
  const double dl=component(grid.size(l),d),dr=component(grid.size(r),d);
  const double distance=.5*(dl+dr);
  const double weight=dl/(dl+dr);
  const double nx[]{n.x,n.y,n.z};
  // e is the displacement between centres divided by the nominal
  // distance. Only the component along n of the gradient is corrected.
  const double e[]{d==0?1.:0.,d==0?grid.path_slope(l,1,side!=0):d==1?1.:0.,d==2?1.:0.};
  const double cosine=nx[d]; // e dot n
  GasDerivative diff{distance*cosine,weight};
  if(!side && d!=2) {
    diff.gx=nx[0]-e[0]/cosine;
    diff.gy=nx[1]-e[1]/cosine;
    const auto width=2*(a.fractions.size+2);
    diff.left=scalar_slopes.data()+l*width;
    diff.right=scalar_slopes.data()+r*width;
  }
  const bool wall=side && port.kind==GasPortKind::no_slip;
  const double un=a.velocity.x*n.x+a.velocity.y*n.y+a.velocity.z*n.z;
  double g[3][3]{};
  for(unsigned i=0;i<3;++i) {
    const double u=component(a.velocity,i),v=component(b.velocity,i);
    velocity[i]=wall?component(port.wall_velocity,i):side?u-un*nx[i]:(1.-weight)*u+weight*v;
    double along=side?2.*side*(velocity[i]-u)/distance:(v-u)/distance;
    if(!wall) for(unsigned j=0;j<3;++j) {
      const auto k=3*i+j;
      g[i][j]=(1.-weight)*gradient[l][k]+weight*gradient[r][k];
      along-=g[i][j]*e[j];
    }
    for(unsigned j=0;j<3;++j) g[i][j]+=nx[j]*(along/cosine);
  }
  const double div=g[0][0]+g[1][1]+g[2][2];
  double projection=0.;
  for(unsigned i=0;i<3;++i) {
    strain[i]=-(2./3.)*div*nx[i];
    for(unsigned j=0;j<3;++j) strain[i]+=(g[i][j]+g[j][i])*nx[j];
    projection+=strain[i]*nx[i];
  }
  if(side && !wall)
    for(unsigned i=0;i<3;++i) strain[i]=projection*nx[i];
  return diff;
}

}  // namespace hundun::detail
