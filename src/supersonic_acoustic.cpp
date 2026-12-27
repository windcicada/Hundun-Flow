// SPDX-License-Identifier: Apache-2.0
#include "supersonic_step.hpp"
#include "supersonic_face_detail.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace hundun {
namespace {
using detail::component;

double& axis(Real3& v, unsigned d) noexcept {
  return d==0?v.x:d==1?v.y:v.z;
}
void add(Real3& v, double w, Real3 u) noexcept {
  v.x+=w*u.x;
  v.y+=w*u.y;
  v.z+=w*u.z;
}

// A lagged convective predictor, followed by a single, conservative mass
// flux shared by momentum and total enthalpy. The EOS residual is formed
// after both pressure force and pressure work have acted on the trial.
struct Acoustic {
  const SupersonicGas& gas;
  const GasGrid& grid;
  const GasFace* cells;
  const GasConserved* base;
  GasConserved* trial;
  GasStepReport& report;
  std::size_t n;
  Real3* predictor;
  double *dp, *r, *direction, *image;
  double dt, theta;
  const int size[3]{grid.cells.x,grid.cells.y,grid.cells.z};
  const std::size_t stride[3]{1,std::size_t(size[0]),std::size_t(size[0])*size[1]};
  std::size_t near(std::size_t i,unsigned d,int offset) const noexcept {
    const auto s=stride[d];
    const int k=int(i/s%size[d]);
    if(k+offset>=0 && k+offset<size[d]) return offset<0?i-s:i+s;
    if(grid.boundary[d]!=GasBoundary::periodic) return i;
    const auto wrap=(size[d]-1)*s;
    return offset<0?i+wrap:i-wrap;
  }
  template<typename F>
  void pairs(F visit) const {
    for(unsigned d=0;d<3;++d) {
      if(size[d]==1) continue;
      const double inv=1./component(grid.spacing,d);
      for(std::size_t i=0;i<n;++i) {
        const auto j=near(i,d,1);
        if(i!=j) visit(i,j,d,inv);
      }
    }
  }
  // Reconstruct the transported quantities from the upwind cell.
  void convected(std::size_t i,std::size_t j,unsigned d,double m,
                 Real3& u,double& e,double& volume) const noexcept {
    const auto k=m>=0.?i:j;
    const auto& a=cells[near(k,d,-1)];
    const auto& b=cells[k];
    const auto& c=cells[near(k,d,1)];
    auto trace=[&](double x,double y,double z) {
      const double l=y-x,h=z-y;
      if(l*h<=0.) return y;
      const double v=std::min({std::abs(l),std::abs(h),.25*std::abs(z-x)});
      return y+std::copysign(v,m>=0.?l:-l);
    };
    u={trace(a.velocity.x,b.velocity.x,c.velocity.x),
       trace(a.velocity.y,b.velocity.y,c.velocity.y),
       trace(a.velocity.z,b.velocity.z,c.velocity.z)};
    e=trace(a.energy_density/a.density,b.energy_density/b.density,c.energy_density/c.density);
    volume=trace(1./a.density,1./b.density,1./c.density);
  }
  void predict() {
    for(std::size_t i=0;i<n;++i) predictor[i]=base[i].momentum_density;
    pairs([&](auto i,auto j,unsigned d,double inv){
      const double m=.5*(component(base[i].momentum_density,d)+component(base[j].momentum_density,d));
      Real3 u;
      double e,v;
      convected(i,j,d,m,u,e,v);
      const double q=dt*theta*m*inv;
      add(predictor[i],-q,u);
      add(predictor[j], q,u);
    });
  }
  void force(std::size_t i,unsigned d,int sign,double p) {
    const auto h=grid.spacing;
    const double scale=dt/component(h,d);
    const double impulse=-sign*scale*p;
    axis(trial[i].momentum_density,d)+=impulse;
    report.boundary_change[1+d]+=impulse*h.x*h.y*h.z;
    const auto side=2*d+(sign>0);
    auto* v=report.surfaces.data()+8*side;
    const double area_dt=scale*h.x*h.y*h.z;
    v[0]+=area_dt;
    v[1]+=area_dt*p;
    v[3+d]-=sign*area_dt*p;
    v[7]+=area_dt;
  }
  double residual() {
    report.surfaces={};
    std::fill(report.boundary_change.begin(),report.boundary_change.end(),0.);
    std::copy_n(base,n,trial);
    pairs([&](auto i,auto j,unsigned d,double inv){
      const double delta=(cells[j].pressure_pa-cells[i].pressure_pa)+theta*(dp[j]-dp[i]);
      const double p=cells[i].pressure_pa+theta*dp[i]+.5*delta;
      const double m=.5*(component(predictor[i],d)+component(predictor[j],d))-theta*dt*inv*delta;
      Real3 u;
      double e,v;
      convected(i,j,d,m,u,e,v);
      const double q=dt*inv*m;
      const double energy=q*(e+p*v);
      trial[i].density-=q;
      trial[j].density+=q;
      trial[i].energy_density-=energy;
      trial[j].energy_density+=energy;
      add(trial[i].momentum_density,-q,u);
      add(trial[j].momentum_density, q,u);
      const double impulse=dt*inv*p;
      axis(trial[i].momentum_density,d)-=impulse;
      axis(trial[j].momentum_density,d)+=impulse;
    });
    for(unsigned d=0;d<3;++d) if(size[d]>1 && grid.boundary[d]!=GasBoundary::periodic)
      for(std::size_t i=0;i<n;++i) {
        const int k=int(i/stride[d]%size[d]);
        if(!k || k==size[d]-1) force(i,d,k?1:-1,cells[i].pressure_pa+theta*dp[i]);
      }
    double norm{};
    for(std::size_t i=0;i<n;++i) {
      GasRecovery q{};
      if(!gas.recover(trial[i],q,cells[i].temperature_k))
        return std::numeric_limits<double>::infinity();
      r[i]=(q.primitive.pressure_pa-cells[i].pressure_pa)-dp[i];
      norm=std::max(norm,std::abs(r[i])/cells[i].pressure_pa);
    }
    return norm;
  }
  double dot(const double* x,const double* y) const {
    double sum{};
    for(std::size_t i=0;i<n;++i) sum+=x[i]*y[i];
    return sum;
  }
  // SPD approximate Jacobian for the pressure increment. No null space:
  // finite compressibility supplies the identity including at a wall.
  bool correct() {
    std::copy_n(r,n,direction);
    double rr=dot(r,r);
    const double target=rr*1.e-18;
    for(std::size_t it=0;it<std::min<std::size_t>(2*n,512);++it) {
      ++report.pressure_iterations;
      std::copy_n(direction,n,image);
      pairs([&](auto i,auto j,unsigned,double inv){
        const double a=.5*(cells[i].sound_speed+cells[j].sound_speed)*dt*theta*inv;
        const double diff=a*a*(direction[i]-direction[j]);
        image[i]+=diff;
        image[j]-=diff;
      });
      const double denominator=dot(direction,image);
      if(!(denominator>0.)) return false;
      const double alpha=rr/denominator;
      for(std::size_t i=0;i<n;++i) {
        dp[i]+=alpha*direction[i];
        r[i]-=alpha*image[i];
      }
      const double next=dot(r,r);
      if(next<=target) return true;
      for(std::size_t i=0;i<n;++i) direction[i]=r[i]+(next/rr)*direction[i];
      rr=next;
    }
    return false;
  }
  bool solve() {
    std::fill_n(dp,n,0.);
    predict();
    for(unsigned pass=0;pass<16;++pass) {
      ++report.pressure_updates;
      const double norm=residual();
      if(!std::isfinite(norm)) return false;
      if(norm<=2.e-12) {
        report.pressure_error=norm;
        return true;
      }
      if(!correct()) return false;
    }
    return false;
  }
};
}  // namespace

Status GasStepper::acoustic(const SupersonicGas& gas,const GasGrid& grid,GasControl control,
                            Span<GasConserved> state,double cap,GasStepReport& report) {
  const auto n=state.size;
  double advective{};
  const auto h=grid.spacing;
  for(std::size_t i=0;i<n;++i) {
    const auto v=faces_[i].velocity;
    const double rate=(grid.cells.x>1?std::abs(v.x)/h.x:0.)+
                      (grid.cells.y>1?std::abs(v.y)/h.y:0.)+
                      (grid.cells.z>1?std::abs(v.z)/h.z:0.);
    advective=std::max(advective,rate);
  }
  const double wave=report.diffusion.wave_rate;
  double dt=advective>0.?std::min(cap,control.cfl/advective):cap;
  for(;;) {
    if(!(dt>0.) || !std::isfinite(dt)) return {StatusCode::rejected_step,854U};
    report.peak_cfl=wave*dt;
    const double unresolved=1.-1./std::max(1.,report.peak_cfl);
    const double theta=.5*(1.+unresolved*unresolved);
    auto* work=rates_.data();
    Acoustic job{gas,grid,faces_.data(),state.data,trial_.data(),report,n,
                 predictor_.data(),work,work+n,work+2*n,work+3*n,dt,theta};
    if(job.solve()) {
      for(std::size_t i=0;i<n;++i) {
        const double rate=(trial_[i].density-state.data[i].density)/dt;
        report.mass_residual+=rate*rate*h.x*h.y*h.z;
        state.data[i]=trial_[i];
      }
      report.fluid_volume=n*h.x*h.y*h.z;
      report.dt=dt;
      return {};
    }
    if(report.halvings==control.max_halvings) return {StatusCode::rejected_step,854U};
    ++report.halvings;
    dt*=.5;
  }
}
}  // namespace hundun
