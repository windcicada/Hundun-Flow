// SPDX-License-Identifier: Apache-2.0
#include "supersonic_transport_detail.hpp"
#include "chem_material_detail.hpp"
#include "thermo_diffusion_detail.hpp"
#include "mpi_supersonic_detail.hpp"
#include "supersonic_face_detail.hpp"
#include "supersonic_sweep_detail.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace hundun::detail {
double mean_mass(const GasFace& q,const std::vector<double>& weights) noexcept {
  double total{},inverse{};
  for(std::size_t k=0;k<q.fractions.size;++k) {
    const auto y=q.fractions.data[k];
    total+=y;
    inverse+=y/weights[k];
  }
  return 1./(inverse+(1.-total)/weights.back());
}

namespace {
constexpr Status kTransport{StatusCode::numerical_failure,870U};

double mixture_flux(const GasMechanism& provider,const GasFace& a,const GasFace& b,
                    const GasDerivative& diff,double rho,double right,const std::vector<double>& y,
                    std::vector<double>& raw) noexcept {
  const auto& weights=provider.weights();
  const auto& diffusion=provider.diffusivities();
  const double wa=mean_mass(a,weights),wb=mean_mass(b,weights);
  const double w=right==.5?2.*wa*wb/(wa+wb):1./((1.-right)/wa+right/wb);
  const double dp=(diff.left?diff(weights.size(),b.pressure_pa-a.pressure_pa):
                   (b.pressure_pa-a.pressure_pa))/((1.-right)*a.pressure_pa+right*b.pressure_pa);
  double sum{},dxsum{};
  for(std::size_t k=0;k<weights.size();++k) {
    const double x=y[k]*w/weights[k];
    double delta=-dxsum;
    if(k<a.fractions.size) {
      delta=(b.fractions.data[k]*wb-a.fractions.data[k]*wa)/weights[k];
      if(diff.left) delta=diff(k+1,delta);
    }
    dxsum+=delta;
    raw[k]=-rho*diffusion[k]*(weights[k]/w)*(delta+(x-y[k])*dp)/(diff.left?1.:diff.spacing);
    sum+=raw[k];
  }
  return sum;
}

GasNeighbor adjacent(const GasGrid& grid,const GasFace* cells,std::size_t i,std::size_t row,
                  std::size_t stride,std::size_t size,std::size_t pos,unsigned d,int side) noexcept {
  const auto index=2*d+(side>0);
  std::size_t j=i;
  if(side<0?pos>0:pos+1<size) j=side<0?i-stride:i+stride;
  else if(grid.exchange && grid.exchange->peer(index)) j=grid.exchange->ghost(index,row,0);
  else if(grid.boundary[d]==GasBoundary::periodic)
    j=side<0?i+(size-1)*stride:i-(size-1)*stride;
  const auto* wall=j==i?&grid.port(index,i):grid.solid(j,index);
  if(!wall) return {cells[j].velocity,component(grid.size(j),d),j};
  auto u=cells[i].velocity;
  if(wall->kind==GasPortKind::no_slip) {
    const auto v=wall->wall_velocity;
    u={2.*v.x-u.x,2.*v.y-u.y,2.*v.z-u.z};
  } else if(wall->kind==GasPortKind::slip) {
    if(grid.columns.data && d==1) {
      const GasFrame frame(grid.slope(i,side>0));
      u=frame.world(reflect_normal(frame.trace(cells[i]),1).velocity);
    } else u=reflect_normal(cells[i],d).velocity;
  }
  return {u,component(grid.size(i),d),i,wall};
}

}  // namespace

Status GasTransport::properties(double p,double t,Span<const double> y,
                                MolecularTransportState& value,double& rho) const noexcept {
  return mechanism?mechanism->evaluate(p,t,y,value,rho,mixture_diffusion()):
                   material.evaluate(t,y,value);
}

Status GasTransport::rate(const GasGrid& grid,const GasFace& q,double& result,std::size_t i) noexcept {
  MolecularTransportState m;
  double rho{};
  const auto status=properties(q.pressure_pa,q.temperature_k,q.fractions,m,rho);
  if(!status) return status;
  // rho cv = p / ((gamma-1) T). Allow for the half-cell wall distance
  // and for the common mass correction in the diffusion matrix.
  double max_nu=std::max((4./3.)*m.viscosity/q.density,
                         m.conductivity*(q.gamma-1.)*q.temperature_k/q.pressure_pa);
  for(const auto factor:inverse_sc) max_nu=std::max(max_nu,m.viscosity*factor/q.density);
  if(molecular_schmidt)
    max_nu=std::max(max_nu,m.viscosity / *molecular_schmidt / q.density);
  if(mixture_diffusion())
    for(const auto value:mechanism->diffusivities()) max_nu=std::max(max_nu,value);
  if(les()) {
    const double nu=eddy_limit(grid,i)/q.density;
    const double mass=q.fractions.size?1./turbulence.turbulent_schmidt:0.;
    max_nu+=nu*std::max({4./3.,q.gamma/turbulence.turbulent_prandtl,mass});
  }
  const auto h=grid.size(i);
  result=4.*max_nu*((grid.cells.x>1?1./(h.x*h.x):0.)+
                   (grid.cells.y>1?1./(h.y*h.y):0.)+
                   (grid.cells.z>1?1./(h.z*h.z):0.));
  if(grid.columns.data) {
    const double slope=std::max(std::abs(grid.slope(i,0)),std::abs(grid.slope(i,1)));
    const auto& col=grid.columns.data[i%grid.cells.x];
    const double x=2.*std::max(col.left,col.right)/((col.left+col.right)*h.x)+slope/h.y;
    result=4.*max_nu*(x*x+1./(h.y*h.y)+(grid.cells.z>1?1./(h.z*h.z):0.));
  }
  if(wall_model) result+=wall_rate(grid,i);
  return std::isfinite(result) && result>0.?Status{}:kTransport;
}

Status GasTransport::prepare(const GasGrid& grid,const GasFace* cells,unsigned level) noexcept {
  stage={};
  const auto n=grid.cells;
  const std::size_t dims[]{std::size_t(n.x),std::size_t(n.y),std::size_t(n.z)};
  const auto count=dims[0]*dims[1]*dims[2];
  if(n.x==1 || n.y==1 || n.z==1)
    std::fill_n(gradient.begin(),count,std::array<double,9>{});
  for(unsigned pass=0;pass<3;++pass) {
    const unsigned d=grid.columns.data && pass<2?1-pass:pass;
    const auto stride=d==0?std::size_t(1):d==1?dims[0]:dims[0]*dims[1];
    const auto size=dims[d];
    if(size==1) continue;
    const double inv=.5/component(grid.spacing,d);
    for(std::size_t i=0;i<count;++i) {
      if(grid.solid(i)) {gradient[i]={};continue;}
      const auto pos=i/stride%size, row=(i/stride/size)*stride+i%stride;
      const auto left=adjacent(grid,cells,i,row,stride,size,pos,d,-1);
      const auto right=adjacent(grid,cells,i,row,stride,size,pos,d,1);
      const double width=component(grid.size(i),d);
      const double a=.5*(left.width+width),b=.5*(right.width+width);
      for(unsigned k=0;k<3;++k) {
        const double lo=component(left.velocity,k),hi=component(right.velocity,k);
        const double v=component(cells[i].velocity,k);
        gradient[i][3*k+d]=grid.widths.data?(b*((v-lo)/a)+a*((hi-v)/b))/(a+b):(hi-lo)*inv;
      }
      if(grid.columns.data && d<2) channel_slopes(grid,cells,i,d,left,right);
    }
  }
  if(grid.exchange) {
    auto status=grid.exchange->gradients(level,gradient.data());
    if(!status) return status;
    if(grid.columns.data) for(unsigned d=0;d<2;++d) {
      if(!grid.exchange->peer(2*d) && !grid.exchange->peer(2*d+1)) continue;
      status=grid.exchange->planes(d,count/dims[d],2*(composition.size()+1),scalar_slopes.data());
      if(!status) return status;
      if(mixture_diffusion() && les() && composition.size()>1) {
        status=grid.exchange->planes(d,count/dims[d],2*(composition.size()-1),mass_slopes.data());
        if(!status) return status;
      }
    }
  }
  return les()?subgrid(grid,cells):Status{};
}

Status GasTransport::add(const SupersonicGas& gas,const GasGrid& grid,const GasFace* cells,
                          std::size_t l,std::size_t r,unsigned d,int side,GasFlux& flux,
                          const GasPort* solid) noexcept {
  const auto& port=solid?*solid:side?grid.port(2*d+(side>0),l):grid.ports[2*d];
  const bool wall=side && port.kind==GasPortKind::no_slip;
  const bool slip=side && port.kind==GasPortKind::slip;
  const auto* modeled=wall && port.wall_law!=GasWallLaw::resolved?
      &wall_at(grid,l,2*d+(side>0)):nullptr;
  // No prescribed diffusive flux at open far-field and reservoir planes.
  const auto& a=cells[l];
  const auto& b=cells[r];
  const bool mapped=grid.columns.data;
  const double area=mapped?channel_area(grid,l,d,side>=0):gas_area(grid,l,d);
  Real3 direction=d==0?Real3{1,0,0}:d==1?Real3{0,1,0}:Real3{0,0,1};
  if(mapped && d==1) direction=GasFrame(grid.slope(l,side>=0)).world(direction);
  if(track_energy && !side) power(area,a,b,direction,side,flux);
  if(side && !wall && !slip) {
    if(track_energy) power(area,a,b,direction,side,flux);
    return {};
  }
  const auto ns=flux.species.size;
  const double dl=component(grid.size(l),d),dr=component(grid.size(r),d);
  const double dx=.5*(dl+dr),right=grid.widths.data?dl/(dl+dr):.5;
  auto mean=[&](double lo,double hi) {
    return right==.5?.5*(lo+hi):(1.-right)*lo+right*hi;
  };
  const double t=wall && port.wall_temperature?port.wall_temperature:
                 mean(a.temperature_k,b.temperature_k);
  double sum{};
  for(std::size_t k=0;k<ns;++k) {
    composition[k]=mean(a.fractions.data[k],b.fractions.data[k]);
    sum+=composition[k];
  }
  // Both cell states have passed the composition check. Rounding each
  // convex mean independently can still put their sum one ulp above one.
  // Charge only this interpolation error to the largest face component,
  // leaving the trace species, jumps and evolved densities untouched.
  if(sum>1.) {
    const double excess=sum-1.;
    if(excess>(ns+2)*std::numeric_limits<double>::epsilon()) return kTransport;
    auto& major=*std::max_element(composition.begin(),composition.begin()+ns);
    major-=excess;
    sum=0.;
    for(std::size_t k=0;k<ns;++k) sum+=composition[k];
    if(sum>1. || major<0.) return kTransport;
  }
  composition[ns]=1.-sum;
  MolecularTransportState m;
  double rho{};
  const double p=mean(a.pressure_pa,b.pressure_pa);
  auto status=properties(p,t,{composition.data(),ns},m,rho);
  if(!status) return status;
  const double mut=les() && !side?mean(eddy[l],eddy[r]):0.;
  auto& ke=stage.kinetic;
  ke.viscosity=std::max(ke.viscosity,mut);
  double heat_coefficient{};
  if(mut>0.) {
    double enthalpy{},cp{},r_mix{};
    status=gas.thermo().mixture_enthalpy(t,{composition.data(),ns},enthalpy,cp,r_mix);
    if(!status) return status;
    heat_coefficient=cp*mut/turbulence.turbulent_prandtl;
  }

  // A face-normal difference is taken directly between cell centres.
  // Only the transverse derivatives are interpolated. All directional
  // derivatives use the positive axis, even at a low-side physical wall.
  double velocity[3]{}, normal[3]{}, shear[3]{};
  auto du=[&](unsigned i,unsigned j) {
    const auto k=3*i+j;
    return wall?0.:mean(gradient[l][k],gradient[r][k]);
  };
  double stress[3]{};
  GasDerivative diff{dx};
  if(mapped) diff=channel_flux(grid,cells,l,r,d,side,port,direction,velocity,stress);
  else {
    for(unsigned k=0;k<3;++k) {
      const double u=component(a.velocity,k),v=component(b.velocity,k);
      velocity[k]=wall?component(port.wall_velocity,k):slip && d==k?0.:mean(u,v);
      normal[k]=side?2.*side*(velocity[k]-u)/dx:(v-u)/dx;
    }
    double div=normal[d];
    for(unsigned k=0;k<3;++k) if(k!=d) div+=du(k,k);
    for(unsigned k=0;k<3;++k)
      stress[k]=k==d?2.*normal[d]-(2./3.)*div:slip?0.:normal[k]+du(d,k);
  }
  double work{};
  const double normal_stress=modeled && mapped && d==1?
      m.viscosity*(stress[0]*direction.x+stress[1]*direction.y):0.;
  for(unsigned k=0;k<3;++k) {
    const double strain=stress[k];
    // A wall model replaces the tangential traction only. Preserve
    // the resolved normal stress, including its Cartesian x component.
    if(modeled && mapped && d==1)
      shear[k]=normal_stress*component(direction,k)+side*component(modeled->traction,k);
    else shear[k]=modeled && k!=d?side*component(modeled->traction,k):(m.viscosity+mut)*strain;
    if(track_energy && !side) {
      const double loss=mapped?area*(component(b.velocity,k)-component(a.velocity,k))*strain:
                               (grid.widths.data?area*dx:gas_volume(grid,l))*normal[k]*strain;
      ke.molecular+=m.viscosity*loss;
      ke.subgrid+=mut*loss;
    }
    work+=velocity[k]*shear[k];
  }
  flux.momentum.x-=shear[0];
  flux.momentum.y-=shear[1];
  flux.momentum.z-=shear[2];
  const double delta_t=side?2.*side*(t-a.temperature_k):b.temperature_k-a.temperature_k;
  const double heat=modeled?side*modeled->heat:
      mapped?(m.conductivity+heat_coefficient)*diff(0,delta_t):(m.conductivity+heat_coefficient)*delta_t/dx;
  ke.heat=std::max(ke.heat,std::abs(mapped?heat_coefficient*diff(0,delta_t):
                                           heat_coefficient*delta_t/dx));
  flux.energy-=work+heat;
  if(wall || slip) {
    if(track_energy) power(area,a,b,direction,side,flux);
    const double signed_area=side*area;
    auto* out=stage.walls.data()+5*((solid?6:0)+2*d+(side>0));
    for(unsigned k=0;k<3;++k) out[k]+=signed_area*shear[k];
    out[3]+=signed_area*heat;
    out[4]+=signed_area*work;
    if(modeled) {
      auto* data=stage.wall_data.data()+GasDiffusionReport::wall_terms*(2*d+(side>0));
      data[0]+=area;
      data[1]+=area*modeled->stress;
      data[2]+=area*modeled->friction;
      data[3]+=area*modeled->y_plus;
      data[4]+=area*modeled->temperature;
      data[5]+=area*modeled->iterations;
      data[6]+=area*modeled->height;
    }
  } else if(ns) {
    // Include the closure species in the raw diffusion velocity. With
    // J_c = -sum J_i, sum h_k J_k is exactly sum (h_i-h_c) J_i.
    double total{}, grad_sum{};
    if(molecular_schmidt) {
      // A common mass-fraction coefficient gives an exactly dependent
      // closure flux. Do not add SGS again or apply a mole-gradient drift.
      const double gamma=schmidt_coefficient(m.viscosity,mut,*molecular_schmidt,
                                              turbulence.turbulent_schmidt);
      double sum_j{},sum_sgs{};
      for(std::size_t k=0;k<ns;++k) {
        const double dy=diff(k+1,b.fractions.data[k]-a.fractions.data[k]);
        mass_flux[k]=-gamma*dy;
        sum_j+=mass_flux[k];
        const double j_sgs=-mut*dy/turbulence.turbulent_schmidt;
        ke.species=std::max(ke.species,std::abs(j_sgs));
        sum_sgs+=j_sgs;
      }
      mass_flux[ns]=-sum_j;
      ke.species=std::max(ke.species,std::abs(sum_sgs));
    } else if(mixture_diffusion())
      total=mixture_flux(*mechanism,a,b,diff,rho,right,composition,mass_flux);
    else for(std::size_t k=0;k<=ns;++k) {
      const double dy=k==ns?-grad_sum:diff(k+1,b.fractions.data[k]-a.fractions.data[k]);
      grad_sum+=dy;
      mass_flux[k]=-m.viscosity*inverse_sc[k]*dy;
      total+=mass_flux[k];
    }
    if(mut>0. && !molecular_schmidt) {
      double sum_sgs{};
      // Turbulent diffusion uses mass fractions even when the molecular
      // transport law uses mole fractions and the pressure gradient.
      GasDerivative mass=diff;
      if(mixture_diffusion() && diff.left) {
        mass.left=mass_slopes.data()+2*ns*l;
        mass.right=mass_slopes.data()+2*ns*r;
      }
      for(std::size_t k=0;k<ns;++k) {
        const double jump=b.fractions.data[k]-a.fractions.data[k];
        const double j=mapped?-mut*mass(mixture_diffusion()?k:k+1,jump)/turbulence.turbulent_schmidt:
                              -mut*jump/(dx*turbulence.turbulent_schmidt);
        mass_flux[k]+=j;
        sum_sgs+=j;
        ke.species=std::max(ke.species,std::abs(j));
      }
      mass_flux[ns]-=sum_sgs;
      ke.species=std::max(ke.species,std::abs(sum_sgs));
    }
    double independent{}, energy{};
    for(std::size_t k=0;k<ns;++k) {
      double dh{};
      status=gas.thermo().independent_species_enthalpy_difference(k,t,dh);
      if(!status) return status;
      const double j=mass_flux[k]-composition[k]*total;
      flux.species.data[k]+=j;
      independent+=j;
      energy+=dh*j;
    }
    flux.energy+=energy;
    const double residual=independent+(mass_flux[ns]-composition[ns]*total);
    stage.mass_defect=std::max(stage.mass_defect,std::abs(residual));
    stage.enthalpy_flux=std::max(stage.enthalpy_flux,std::abs(energy));
    stage.correction=std::max(stage.correction,std::abs(total));
  }
  return std::isfinite(flux.energy)?Status{}:kTransport;
}

void GasTransport::integrate(double weight,GasDiffusionReport& result) const noexcept {
  for(std::size_t i=0;i<stage.walls.size();++i) result.walls[i]+=weight*stage.walls[i];
  if(wall_model)
    for(std::size_t i=0;i<stage.wall_data.size();++i)
      result.wall_data[i]+=weight*stage.wall_data[i];
  result.mass_defect=std::max(result.mass_defect,stage.mass_defect);
  result.enthalpy_flux=std::max(result.enthalpy_flux,stage.enthalpy_flux);
  result.correction=std::max(result.correction,stage.correction);
  auto& k=result.kinetic;
  const auto& f=stage.kinetic;
  k.pressure+=weight*f.pressure;
  k.transport+=weight*f.transport;
  k.molecular+=weight*f.molecular;
  k.subgrid+=weight*f.subgrid;
  k.boundary+=weight*f.boundary;
  k.viscosity=std::max(k.viscosity,f.viscosity);
  k.heat=std::max(k.heat,f.heat);
  k.species=std::max(k.species,f.species);
}

}  // namespace hundun::detail
