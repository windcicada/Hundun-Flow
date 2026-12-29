// SPDX-License-Identifier: Apache-2.0
#include "supersonic_step.hpp"
#include "supersonic_face_detail.hpp"
#include "mpi_supersonic_detail.hpp"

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
  double *dp, *r, *direction, *image, *normal, *send, *receive;
  double dt, theta;
  std::size_t iterations;
  Status status{};
  const int size[3]{grid.cells.x,grid.cells.y,grid.cells.z};
  const std::size_t stride[3]{1,std::size_t(size[0]),std::size_t(size[0])*size[1]};
  bool peer(unsigned side) const noexcept {
    return grid.exchange && grid.exchange->peer(side);
  }
  std::size_t row(std::size_t i,unsigned d) const noexcept {
    return i/(stride[d]*size[d])*stride[d]+i%stride[d];
  }
  // i is owned even for a negative upwind velocity at a partition face.
  // A positive offset of two selects the second layer of the neighbour.
  std::size_t near(std::size_t i,unsigned d,int offset) const noexcept {
    const auto s=stride[d];
    const int k=int(i/s%size[d]);
    int pos=k+offset;
    if(pos<0 || pos>=size[d]) {
      const unsigned side=2*d+(pos>=size[d]);
      if(peer(side))
        return grid.exchange->ghost(side,row(i,d),unsigned(pos<0?-pos-1:pos-size[d]));
      if(grid.boundary[d]==GasBoundary::periodic) pos+=pos<0?size[d]:-size[d];
      else pos=std::clamp(pos,0,size[d]-1);
    }
    return i-k*s+pos*s;
  }
  // A halo slot belongs to exactly one axis, so the normal component is
  // sufficient for the base momentum and the lagged momentum predictor.
  template<class F>
  bool share(double* field,F prepare) {
    if(!grid.exchange) return true;
    for(unsigned d=0;d<3;++d) if(peer(2*d) || peer(2*d+1)) {
      prepare(d);
      status=grid.exchange->planes(d,n/size[d],1,field);
      if(!status) return false;
    }
    return true;
  }
  // The lower cell owns a face oriented along +d. Send its increments to
  // the upper cell. Physical boundaries are handled only by force().
  template<std::size_t width,class Flux,class Apply>
  bool pairs(Flux flux,Apply apply) {
    for(unsigned d=0;d<3;++d) {
      if(size[d]==1) continue;
      const double inv=1./component(grid.spacing,d);
      for(std::size_t i=0;i<n;++i) {
        const auto j=near(i,d,1);
        if(i==j) continue;
        const std::array<double,width> values=flux(i,j,d,inv);
        apply(i,d,-1.,values.data());
        if(j<n) apply(j,d,1.,values.data());
        else std::copy_n(values.data(),width,send+width*row(i,d));
      }
      if(peer(2*d) || peer(2*d+1)) {
        const auto rows=n/size[d];
        status=grid.exchange->transfer(d,rows*width,send,receive);
        if(!status) return false;
        if(peer(2*d)) for(std::size_t line=0;line<rows;++line) {
          const auto i=(line/stride[d])*stride[d]*size[d]+line%stride[d];
          apply(i,d,1.,receive+width*line);
        }
      }
    }
    return true;
  }
  // Reconstruct the transported quantities from the upwind cell.
  void convected(std::size_t i,std::size_t j,unsigned d,double m,
                 Real3& u,double& e,double& volume) const noexcept {
    const auto k=m>=0.?i:j;
    const auto& a=cells[m>=0.?near(i,d,-1):i];
    const auto& b=cells[k];
    const auto& c=cells[m>=0.?j:near(i,d,2)];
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
  bool predict() {
    for(std::size_t i=0;i<n;++i) predictor[i]=base[i].momentum_density;
    if(!share(normal,[&](unsigned d) {
      for(std::size_t i=0;i<n;++i) normal[i]=component(base[i].momentum_density,d);
    })) return false;
    auto flux=[&](auto i,auto j,unsigned d,double inv){
      const double right=j<n?component(base[j].momentum_density,d):normal[j];
      const double m=.5*(component(base[i].momentum_density,d)+right);
      Real3 u;
      double e,v;
      convected(i,j,d,m,u,e,v);
      const double q=dt*theta*m*inv;
      return std::array<double,3>{q*u.x,q*u.y,q*u.z};
    };
    if(!pairs<3>(flux,[&](auto i,unsigned,double sign,const double* f) {
      add(predictor[i],sign,{f[0],f[1],f[2]});
    })) return false;
    return share(normal,[&](unsigned d) {
      for(std::size_t i=0;i<n;++i) normal[i]=component(predictor[i],d);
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
    const double invalid=std::numeric_limits<double>::infinity();
    if(!share(dp,[](unsigned){})) return invalid;
    report.surfaces={};
    std::fill(report.boundary_change.begin(),report.boundary_change.end(),0.);
    std::copy_n(base,n,trial);
    auto flux=[&](auto i,auto j,unsigned d,double inv){
      const double delta=(cells[j].pressure_pa-cells[i].pressure_pa)+theta*(dp[j]-dp[i]);
      const double p=cells[i].pressure_pa+theta*dp[i]+.5*delta;
      const double right=j<n?component(predictor[j],d):normal[j];
      const double m=.5*(component(predictor[i],d)+right)-theta*dt*inv*delta;
      Real3 u;
      double e,v;
      convected(i,j,d,m,u,e,v);
      const double q=dt*inv*m;
      if(j>=n) ++report.shared_faces;
      return std::array<double,6>{q,q*u.x,q*u.y,q*u.z,q*(e+p*v),dt*inv*p};
    };
    if(!pairs<6>(flux,[&](auto i,unsigned d,double sign,const double* f) {
      trial[i].density+=sign*f[0];
      trial[i].energy_density+=sign*f[4];
      add(trial[i].momentum_density,sign,{f[1],f[2],f[3]});
      axis(trial[i].momentum_density,d)+=sign*f[5];
    })) return invalid;
    for(unsigned d=0;d<3;++d) if(size[d]>1 && grid.boundary[d]!=GasBoundary::periodic)
      for(std::size_t i=0;i<n;++i) {
        const int k=int(i/stride[d]%size[d]);
        if((!k && !peer(2*d)) || (k==size[d]-1 && !peer(2*d+1)))
          force(i,d,k?1:-1,cells[i].pressure_pa+theta*dp[i]);
      }
    double norm{};
    for(std::size_t i=0;i<n;++i) {
      GasRecovery q{};
      // A local EOS failure must still join the global rejection decision.
      if(!gas.recover(trial[i],q,cells[i].temperature_k)) {norm=invalid;break;}
      r[i]=(q.primitive.pressure_pa-cells[i].pressure_pa)-dp[i];
      if(!std::isfinite(r[i])) {norm=invalid;break;}
      norm=std::max(norm,std::abs(r[i])/cells[i].pressure_pa);
    }
    if(grid.exchange) status=grid.exchange->maximum(norm);
    return status?norm:invalid;
  }
  double dot(const double* x,const double* y) {
    double sum{};
    for(std::size_t i=0;i<n;++i) sum+=x[i]*y[i];
    if(grid.exchange) status=grid.exchange->sum(sum);
    return status?sum:std::numeric_limits<double>::quiet_NaN();
  }
  // A symmetric stencil needs only the search direction in the halo.
  // The two owners evaluate matching rows, not additional physical fluxes.
  bool multiply() {
    if(!share(direction,[](unsigned){})) return false;
    std::copy_n(direction,n,image);
    for(unsigned d=0;d<3;++d) {
      if(size[d]==1) continue;
      const double inv=1./component(grid.spacing,d);
      auto diff=[&](std::size_t i,std::size_t j) {
        const double a=.5*(cells[i].sound_speed+cells[j].sound_speed)*dt*theta*inv;
        return a*a*(direction[i]-direction[j]);
      };
      const bool lower=peer(2*d);
      for(std::size_t i=0;i<n;++i) {
        if(lower && i/stride[d]%size[d]==0) image[i]-=diff(near(i,d,-1),i);
        const auto j=near(i,d,1);
        if(i==j) continue;
        const double f=diff(i,j);
        image[i]+=f;
        if(j<n) image[j]-=f;
      }
    }
    return true;
  }
  // SPD approximate Jacobian for the pressure increment. No null space:
  // finite compressibility supplies the identity including at a wall.
  bool correct() {
    std::copy_n(r,n,direction);
    double rr=dot(r,r);
    if(!std::isfinite(rr)) return false;
    const double target=rr*1.e-18;
    for(std::size_t it=0;it<iterations;++it) {
      ++report.pressure_iterations;
      if(!multiply()) return false;
      const double denominator=dot(direction,image);
      if(!(denominator>0. && std::isfinite(denominator))) return false;
      const double alpha=rr/denominator;
      for(std::size_t i=0;i<n;++i) {
        dp[i]+=alpha*direction[i];
        r[i]-=alpha*image[i];
      }
      const double next=dot(r,r);
      if(!std::isfinite(next)) return false;
      if(next<=target) return true;
      for(std::size_t i=0;i<n;++i) direction[i]=r[i]+(next/rr)*direction[i];
      rr=next;
    }
    return false;
  }
  bool solve() {
    std::fill_n(dp,n,0.);
    if(!predict()) return false;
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
                            Span<GasConserved> state,double cap,double wave,GasStepReport& report) {
  const auto n=state.size;
  const auto count=grid.exchange?grid.exchange->storage():n;
  double advective{};
  const auto h=grid.spacing;
  for(std::size_t i=0;i<n;++i) {
    const auto v=faces_[i].velocity;
    const double rate=(grid.cells.x>1?std::abs(v.x)/h.x:0.)+
                      (grid.cells.y>1?std::abs(v.y)/h.y:0.)+
                      (grid.cells.z>1?std::abs(v.z)/h.z:0.);
    advective=std::max(advective,rate);
  }
  // Match the single-domain limit min(2*N,512) even on uneven partitions.
  double budget=double(std::min<std::size_t>(2*n,512));
  if(grid.exchange) {
    auto status=grid.exchange->maximum(advective);
    if(status) status=grid.exchange->sum(budget);
    if(!status) return status;
  }
  const auto iterations=std::size_t(std::min(budget,512.));
  double dt=advective>0.?std::min(cap,control.cfl/advective):cap;
  for(;;) {
    if(!(dt>0.) || !std::isfinite(dt)) return {StatusCode::rejected_step,854U};
    report.peak_cfl=wave*dt;
    const double unresolved=1.-1./std::max(1.,report.peak_cfl);
    const double theta=.5*(1.+unresolved*unresolved);
    auto* work=rates_.data();
    Acoustic job{gas,grid,faces_.data(),state.data,trial_.data(),report,n,
                 predictor_.data(),work,work+count,work+2*count,work+3*count,work+4*count,
                 outgoing_.data(),incoming_.data(),dt,theta,iterations};
    if(job.solve()) {
      for(std::size_t i=0;i<n;++i) {
        const double rate=(trial_[i].density-state.data[i].density)/dt;
        report.mass_residual+=rate*rate*h.x*h.y*h.z;
        state.data[i]=trial_[i];
      }
      // residual() has just accepted these physical wall impulses.
      // It clears its trial surfaces on every update and every retry.
      // Unwrap only after convergence so discarded forces cannot leak.
      std::fill(report.ports.begin(),report.ports.end(),PortFlow{});
      report.port_exchange.clear();
      if(!report.ports.empty()) for(unsigned side=0;side<6;++side) {
        const auto* surface=report.surfaces.data()+8*side;
        report.ports[side].area_m2=surface[0]/dt;
        for(unsigned d=0;d<3;++d)
          report.port_exchange.row(side)[1+d]=surface[3+d]/dt;
      }
      report.fluid_volume=n*h.x*h.y*h.z;
      report.dt=dt;
      return {};
    }
    if(!job.status) return job.status;
    if(report.halvings==control.max_halvings) return {StatusCode::rejected_step,854U};
    ++report.halvings;
    dt*=.5;
  }
}
}  // namespace hundun
