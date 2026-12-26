// SPDX-License-Identifier: Apache-2.0
#include "supersonic_face_detail.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace hundun::detail {

bool GasBasis::build(const ThermodynamicsPlan& plan,const GasFace& l,const GasFace& r,
                     unsigned d,Span<double> work) noexcept {
  const auto ns=plan.independent_species_count();
  if(d>2 || l.fractions.size!=ns || r.fractions.size!=ns ||
     work.size<2*ns || (ns && (!work.data || !l.fractions.data || !r.fractions.data)))
    return false;
  axis=d;
  y={work.data,ns};
  beta={ns?work.data+ns:nullptr,ns};
  for(std::size_t k=0;k<ns;++k) y.data[k]=.5*(l.fractions.data[k]+r.fractions.data[k]);
  const double t=.5*(l.temperature_k+r.temperature_k);
  double cp{},gas_r{};
  if(!plan.mixture_enthalpy(t,{y.data,ns},h,cp,gas_r) || !(cp>gas_r && gas_r>0.))
    return false;
  velocity={.5*(l.velocity.x+r.velocity.x),.5*(l.velocity.y+r.velocity.y),
            .5*(l.velocity.z+r.velocity.z)};
  const auto v=velocity;
  h-=.5*(v.x*v.x+v.y*v.y+v.z*v.z);
  sound=std::sqrt(cp/(cp-gas_r)*gas_r*t);
  scale=1./(cp*t); // (gamma-1)/c^2
  for(std::size_t k=0;k<ns;++k) {
    double dh{},dr{};
    if(!plan.independent_species_enthalpy_difference(k,t,dh) ||
       !plan.independent_species_gas_constant_difference(k,dr)) return false;
    beta.data[k]=scale*dh-dr/gas_r;
  }
  return std::isfinite(sound) && sound>0. && std::isfinite(h);
}

// Apply this linear map both to conserved increments and to split fluxes.
// The entropy wave is d(rho) - dp/c^2. Absolute formation energies enter
// through h (mixture enthalpy minus kinetic energy) and the beta terms.
void GasBasis::project(double* a) const noexcept {
  const auto v=velocity;
  const double rho=a[0];
  double entropy=scale*(h*rho+v.x*a[1]+v.y*a[2]+v.z*a[3]-a[4]);
  for(std::size_t k=0;k<y.size;++k) {
    a[5+k]-=rho*y.data[k];
    entropy+=beta.data[k]*a[5+k];
  }
  for(unsigned d=0;d<3;++d) a[1+d]=(a[1+d]-rho*component(v,d))/sound;
  const double pressure=rho-entropy,normal=a[1+axis];
  a[0]=entropy;
  a[1+axis]=.5*(pressure-normal);
  a[4]=.5*(pressure+normal);
}

void GasBasis::restore(double* a) const noexcept {
  const auto v=velocity;
  const double rho=a[0]+a[1+axis]+a[4];
  double thermal=-a[0];
  for(std::size_t k=0;k<y.size;++k) {
    thermal+=beta.data[k]*a[5+k];
    a[5+k]+=rho*y.data[k];
  }
  a[1+axis]=a[4]-a[1+axis];
  for(unsigned d=0;d<3;++d) a[1+d]=a[1+d]*sound+rho*component(v,d);
  a[0]=rho;
  a[4]=thermal/scale+h*rho+v.x*a[1]+v.y*a[2]+v.z*a[3];
}

// Each candidate interpolates cell averages to the right face. Use the
// mirrored ordering for the negative flux. Normalize first so a change
// of units cannot switch a smooth component to a one-sided stencil.
void TenoSensor::add(const double* v,double reference,std::size_t w) noexcept {
  auto square=[](double x){return x*x;};
  double magnitude=reference;
  for(int i=0;i<5;++i) magnitude=std::max(magnitude,std::abs(v[i*w]));
  const double a=v[w]-v[0],b=v[2*w]-v[w],c=v[3*w]-v[2*w],d=v[4*w]-v[3*w];
  const auto beta=[&](double x,double y) {
    return (13./12.)*square(x/magnitude)+.25*square(y/magnitude);
  };
  left+=beta(b-a,3.*b-a);
  middle+=beta(c-b,b+c);
  right+=beta(d-c,3.*c-d);
}

unsigned TenoSensor::mask() const noexcept {
  const double tau=std::abs(std::abs(right-left)-(left+4.*middle+right)/6.);
  const auto score=[&](double indicator) {
    const double x=1.+tau/(indicator+std::numeric_limits<double>::epsilon());
    const double y=x*x*x;
    return y*y;
  };
  const double l=score(left),m=score(middle),r=score(right);
  const double cut=1.e-4*(l+m+r);
  return unsigned(l>=cut) | (unsigned(m>=cut)<<1) | (unsigned(r>=cut)<<2);
}

namespace {

unsigned select_wave(const double* v,std::size_t w,double reference) noexcept {
  TenoSensor sensor;
  sensor.add(v,reference,w);
  return sensor.mask();
}

void split(const GasFace& q,unsigned d,double speed,double* out) noexcept {
  const auto u=q.velocity;
  const double un=component(u,d);
  const double factor=.5*(un+speed);
  const double mass=q.density*factor;
  out[0]=mass;
  out[1]=u.x*mass;
  out[2]=u.y*mass;
  out[3]=u.z*mass;
  out[1+d]+=.5*q.pressure_pa;
  out[4]=factor*q.energy_density+.5*un*q.pressure_pa;
  for(std::size_t k=0;k<q.fractions.size;++k) out[5+k]=mass*q.fractions.data[k];
}

// Apply the same FV correction to every accepted sub-stencil combination.
// For the linear reconstruction R_m associated with a TENO mask m, add
// (F(R_m U) - R_m F(U))/2 to R_m F^+ or R_m F^-. This is algebraically
// the split flux evaluated at R_m U and vanishes as a correction for
// any linear flux. No second Riemann solver is used.
bool reconstruct(const SupersonicGas& gas,const GasFace* q,int sign,unsigned d,
                 double speed,unsigned mask,double* scratch,double* out) noexcept {
  const auto ns=q->fractions.size;
  const int wl=mask&1,wm=(mask&2)?6:0,wr=(mask&4)?3:0;
  auto trace=[&](auto value) {
    const double center=value(q[0]);
    const double a=value(q[-2*sign])-center,b=value(q[-sign])-center;
    const double c=value(q[sign])-center,e=value(q[2*sign])-center;
    return center+(wl*(2.*a-7.*b)+wm*(2.*c-b)+wr*(5.*c-e))/(6.*(wl+wm+wr));
  };
  GasConserved u;
  u.density=trace([](const GasFace& z){return z.density;});
  for(unsigned axis=0;axis<3;++axis) {
    auto& m=u.momentum_density;
    (axis==0?m.x:axis==1?m.y:m.z)=trace([&](const GasFace& z) {
      return z.density*component(z.velocity,axis);
    });
  }
  u.energy_density=trace([](const GasFace& z){return z.energy_density;});
  u.species_density={scratch,ns};
  for(std::size_t k=0;k<ns;++k)
    scratch[k]=trace([&](const GasFace& z){return z.density*z.fractions.data[k];});
  GasRecovery state;
  state.primitive.fractions={scratch+ns,ns};
  if(!gas.recover(u,state,q->temperature_k)) return false;
  split(gas_face(u,state),d,speed,out);
  return true;
}

// For each donor, assign its local spectral radius to the two outgoing
// directions in the same proportions as a local Lax-Friedrichs split.
// With sum(dt*lambda/dx) <= 1 this budgets at most its conserved partial
// density over all faces. Test the closure species as a flux difference.
bool carries_inventory(const GasFace& l,const GasFace& r,unsigned d,
                       const double* f) noexcept {
  const auto ns=l.fractions.size;
  const auto un_l=component(l.velocity,d),un_r=component(r.velocity,d);
  const auto left=l.density*(std::max(un_l,0.)+.5*l.sound_speed);
  const auto right=r.density*(std::max(-un_r,0.)+.5*r.sound_speed);
  double yl=0.,yr=0.,sum=0.;
  for(std::size_t k=0;k<ns;++k) {
    const auto a=l.fractions.data[k],b=r.fractions.data[k];
    if(f[5+k]>left*a || -f[5+k]>right*b) return false;
    yl+=a;
    yr+=b;
    sum+=f[5+k];
  }
  return f[0]-sum<=left*(1.-yl) && sum-f[0]<=right*(1.-yr);
}

}  // namespace

TenoChoice teno_flux(const SupersonicGas& gas,const GasStencil& line,
                     Span<double> work,GasFlux& flux,const double* correction) noexcept {
  const auto ns=gas.thermo().independent_species_count(),w=5+ns;
  if(!work.data || work.size<teno_storage(ns) || line.axis>2 ||
     line.left!=2 || line.cells.size!=6 || !line.cells.data ||
     flux.species.size!=ns || (ns && !flux.species.data)) return TenoChoice::invalid;
  const auto d=line.axis;
  const auto* q=line.cells.data;
  double alpha{};
  for(int i=0;i<6;++i) {
    if(q[i].fractions.size!=ns || (ns && !q[i].fractions.data)) return TenoChoice::invalid;
    alpha=std::max(alpha,std::abs(component(q[i].velocity,d))+q[i].sound_speed);
  }
  // If a pressure front cuts a compressing face, independently selected
  // waves can carry incompatible mass and acoustic fluxes across it.
  // Use one limited Riemann pair there. A pure entropy wave keeps TENO.
  if(component(q[2].velocity,d)>component(q[3].velocity,d)) {
    double p[6]{};
    for(int j=0;j<6;++j) p[j]=q[j].pressure_pa;
    if(select_wave(p,1,p[2])!=7 || select_wave(p+1,1,p[3])!=7)
      return TenoChoice::compression;
  }
  GasBasis basis;
  if(!(alpha>0.) || !std::isfinite(alpha) ||
     !basis.build(gas.thermo(),q[2],q[3],d,work)) return TenoChoice::invalid;
  double* data=work.data+2*w;
  double* a=data+5*w;
  double* b=a+w;
  double* scratch=b+w;
  const double reference=.5*(q[2].density+q[3].density)*alpha;
  auto choice=TenoChoice::smooth;
  for(int sign:{1,-1}) {
    auto* out=sign>0?a:b;
    const auto* center=q+(sign>0?2:3);
    double closure[5]{};
    for(int j=-2;j<=2;++j) {
      auto* state=data+(j+2)*w;
      split(center[j*sign],d,sign*alpha,state);
      basis.project(state);
      for(std::size_t k=5;k<w;++k) closure[j+2]-=state[k];
    }
    // A composition jump requires a common limited pair. Separate masks
    // can transport energy and partial densities in incompatible ratios
    // even at constant temperature. Include the dependent species.
    if(ns>1 && select_wave(closure,1,reference)!=7) return TenoChoice::material;
    // Retain the mask of each characteristic field. Fields selecting
    // the same mask share a single nonlinear thermodynamic inversion.
    unsigned active{};
    for(std::size_t k=0;k<w;++k) {
      const auto m=select_wave(data+k,w,reference);
      if(!m) return TenoChoice::invalid;
      if(k>=5 && m!=7) return TenoChoice::material;
      out[k]=m;
      active|=1U<<m;
    }
    if(active!=(1U<<7)) choice=TenoChoice::selected;
    if((active&(active-1))==0) {
      if(!reconstruct(gas,center,sign,d,sign*alpha,unsigned(out[0]),scratch,out))
        return TenoChoice::invalid;
    } else {
      std::copy_n(out,w,data);
      auto* trial=data+w;
      for(unsigned mask=1;mask<=7;++mask) if(active&(1U<<mask)) {
        if(!reconstruct(gas,center,sign,d,sign*alpha,mask,scratch,trial))
          return TenoChoice::invalid;
        basis.project(trial);
        for(std::size_t k=0;k<w;++k) if(data[k]==mask) out[k]=trial[k];
      }
      basis.restore(out);
    }
  }
  for(std::size_t k=0;k<w;++k) {
    a[k]+=b[k];
    if(k && correction) a[k]+=correction[k];
    if(!std::isfinite(a[k])) return TenoChoice::invalid;
  }
  if(ns && !carries_inventory(q[2],q[3],d,a)) return TenoChoice::outflow;
  flux.mass=a[0];
  flux.momentum={a[1],a[2],a[3]};
  flux.energy=a[4];
  for(std::size_t k=0;k<ns;++k) flux.species.data[k]=a[5+k];
  flux.left_speed=-alpha;
  flux.right_speed=alpha;
  flux.fallback=GasFallback::none;
  return choice;
}

}  // namespace hundun::detail
