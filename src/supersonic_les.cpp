// SPDX-License-Identifier: Apache-2.0
#include "turb_model_detail.hpp"
#include "supersonic_transport_detail.hpp"
#include "mpi_supersonic_detail.hpp"
#include "supersonic_face_detail.hpp"

#include <algorithm>
#include <cmath>

namespace hundun::detail {

namespace {
// Physical increments of the mapped cell are (hx,s*hx,0), (0,hy,0)
// and (0,0,hz). Diagonalize their second moment. Transform only the
// derivative directions; velocities and the resulting stresses stay
// Cartesian. The determinant fixes the narrow width without cancellation.
void principal_widths(VelocityGradient& g,Real3& h,double s) noexcept {
  if(s==0.) return;
  const auto xx=h.x*h.x,xy=s*xx,yy=s*xy+h.y*h.y;
  const double gap=std::hypot(xx-yy,2.*xy);
  const double large=std::sqrt(.5*(xx+yy+gap));
  const double x=xx>=yy?gap+(xx-yy):2.*xy;
  const double y=xx>=yy?2.*xy:gap+(yy-xx);
  const double inv=1./std::hypot(x,y),c=x*inv,t=y*inv;
  h={large,h.x*h.y/large,h.z};
  for(unsigned j=0;j<9;j+=3) {
    const double u=g.value[j],v=g.value[j+1];
    g.value[j]=c*u+t*v;
    g.value[j+1]=c*v-t*u;
  }
}
}  // namespace

Status GasTransport::subgrid(const GasGrid& grid,const GasFace* cells,
                             Span<const std::size_t> selected) noexcept {
  // gradient[3*i+j] = d(u_i)/d(x_j) for the stage Favre velocity.
  // Only the owner has the two physical channel slopes of a cell.
  const auto* model=turbulence_model(turbulence.kind);
  if(!model) return {StatusCode::invalid_plan,876U};
  const auto coefficient=model->coefficient(turbulence);
  const bool mapped=grid.columns.data;
  const auto n=grid.cells;
  const std::size_t dims[]{std::size_t(n.x),std::size_t(n.y),std::size_t(n.z)};
  const auto count=mapped?dims[0]*dims[1]*dims[2]:eddy.size();
  Status result;
  const auto work=selected.data?selected.size:count;
  for(std::size_t j=0;j<work;++j) {
    const auto i=selected.data?selected.data[j]:j;
    if(i>=count) return {StatusCode::invalid_plan,876U};
    if(grid.solid(i)) {eddy[i]=0.;continue;}
    double nu{};
    VelocityGradient g{gradient[i]};
    auto h=grid.size(i);
    const bool directional=model->interior==SubgridKind::vreman;
    if(mapped && directional) principal_widths(g,h,.5*(grid.slope(i,0)+grid.slope(i,1)));
    const double delta=directional?0.:std::cbrt(h.x*h.y*h.z);
    result=eddy_viscosity(model->interior,g,h,delta,coefficient,nu);
    if(!result) break;
    eddy[i]=cells[i].density*nu;
    if(!std::isfinite(eddy[i])) {
      result={StatusCode::numerical_failure,876U};
      break;
    }
  }
  if(!grid.exchange) return result;
  result=grid.exchange->agree(result);
  if(!result || !mapped) return result;
  for(unsigned d=0;d<3;++d) {
    if(!grid.exchange->peer(2*d) && !grid.exchange->peer(2*d+1)) continue;
    result=grid.exchange->planes(d,count/dims[d],1,eddy.data());
    if(!result) return result;
  }
  return {};
}

// A neighbor with much larger dynamic viscosity must also enter the
// diffusive stability bound of a low-density cell. Open and resolved
// impermeable boundaries do not carry an SGS flux.
double GasTransport::eddy_limit(const GasGrid& grid,std::size_t i) const noexcept {
  const auto n=grid.cells;
  const std::size_t sizes[]{std::size_t(n.x),std::size_t(n.y),std::size_t(n.z)};
  std::size_t stride=1;
  double max_mu=0.;
  for(unsigned d=0;d<3;++d) {
    const auto count=sizes[d];
    if(count==1) continue;
    const auto pos=i/stride%count,row=(i/stride/count)*stride+i%stride;
    for(unsigned side:{0U,1U}) {
      std::size_t j{};
      if(side?pos+1<count:pos>0) j=side?i+stride:i-stride;
      else if(grid.exchange && grid.exchange->peer(2*d+side))
        j=grid.exchange->ghost(2*d+side,row,0);
      else if(grid.boundary[d]==GasBoundary::periodic)
        j=side?i-(count-1)*stride:i+(count-1)*stride;
      else continue;
      if(grid.solid(j)) continue;
      const double a=component(grid.size(i),d),b=component(grid.size(j),d);
      const double mu=grid.widths.data?(b*eddy[i]+a*eddy[j])/(a+b):.5*(eddy[i]+eddy[j]);
      max_mu=std::max(max_mu,mu);
    }
    stride*=count;
  }
  return max_mu;
}

// Contract the exact finite-volume mass and momentum fluxes with the two
// derivatives of |m|^2/(2 rho). Interior faces are counted once, by their
// flux owner. Physical boundaries use the final flux including stresses.
void GasTransport::power(double area,const GasFace& a,const GasFace& b,
                         Real3 normal,int side,const GasFlux& flux) noexcept {
  auto& q=stage.kinetic;
  if(side) {
    for(unsigned k=0;k<3;++k) {
      const double u=component(a.velocity,k);
      q.boundary-=side*area*u*(component(flux.momentum,k)-.5*u*flux.mass);
    }
    return;
  }
  const double p=.5*(a.pressure_pa+b.pressure_pa);
  for(unsigned k=0;k<3;++k) {
    const double u=component(a.velocity,k),v=component(b.velocity,k);
    const double dp=component(normal,k)*p;
    q.pressure+=area*(v-u)*dp;
    q.transport+=area*(v-u)*(component(flux.momentum,k)-.5*(u+v)*flux.mass-dp);
  }
}

}  // namespace hundun::detail
