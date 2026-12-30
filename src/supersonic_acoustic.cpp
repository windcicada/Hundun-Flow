// SPDX-License-Identifier: Apache-2.0
#include "supersonic_step.hpp"
#include "bc_characteristic_detail.hpp"
#include "discrete_hybrid_detail.hpp"
#include "thermo_remap_detail.hpp"
#include "flow_pressure_stage_detail.hpp"
#include "supersonic_face_detail.hpp"
#include "supersonic_stage_detail.hpp"
#include "supersonic_sweep_detail.hpp"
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

// Conserved states only borrow their partial-density storage.
void copy_state(GasConserved& dst,const GasConserved& src) noexcept {
  const auto y=dst.species_density;
  dst=src;
  dst.species_density=y;
  if(y.size) std::copy_n(src.species_density.data,y.size,y.data);
}

double complement(const GasFace& face) noexcept {
  double sum{};
  for(std::size_t k=0;k<face.fractions.size;++k) sum+=face.fractions.data[k];
  return face.density*(1.-sum);
}

// Whole-plane boundary kinds are common to all ranks. Only the ranks at
// the physical end visit faces, but every rank joins the status decision.
template<class Visit>
Status openings(const GasGrid& grid,Visit visit,bool fixed_only=false) noexcept {
  const auto n=grid.cells;
  const int size[]{n.x,n.y,n.z};
  const std::size_t stride[]{1,std::size_t(n.x),std::size_t(n.x)*n.y};
  const auto count=stride[2]*n.z;
  bool open=false;
  Status local;
  for(unsigned s=0;s<6;++s) {
    const auto axis=s/2;
    if(fixed_only && !detail::fixed_static(grid.ports[s])) continue;
    if(size[axis]==1 || grid.boundary[axis]==GasBoundary::periodic ||
       grid.ports[s].kind==GasPortKind::slip) continue;
    open=true;
    if(!local || (grid.exchange && grid.exchange->peer(s))) continue;
    const auto step=stride[axis], slab=step*size[axis];
    const auto start=s%2?slab-step:0;
    for(std::size_t base=start;base<count && local;base+=slab)
      for(auto i=base;i<base+step && local;++i) local=visit(i,s,axis,s%2?1:-1);
  }
  return open && grid.exchange?grid.exchange->agree(local):local;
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
  double* outlet;
  double *dp, *r, *direction, *image, *normal, *rhs, *increment, *send, *receive;
  std::vector<double>& packet;
  Span<double> fractions;
  double dt, theta;
  std::size_t iterations;
  std::vector<PortFlow>& ports;
  PortExchange& exchange;
  using Image=detail::remap::Image;
  const double* prior{};
  double *next{}, *heat{};
  Status status{};
  double donor_cfl{};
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
  // sufficient for the momentum or the predicted mixture velocity.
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
  // the upper cell. Physical boundaries have separate owners.
  template<class Flux,class Apply>
  bool pairs(std::size_t width,Flux flux,Apply apply) {
    for(unsigned d=0;d<3;++d) {
      if(size[d]==1) continue;
      const double inv=1./component(grid.spacing,d);
      for(std::size_t i=0;i<n;++i) {
        const auto j=near(i,d,1);
        if(i==j) continue;
        const auto& values=flux(i,j,d,inv);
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
  // Use one material trace for the mass, all species and total energy.
  // The closure species has the same finite donor inventory as the others.
  GasFace material(std::size_t i,std::size_t j,unsigned d,double velocity,unsigned* cut=nullptr) {
    const GasFace line[]{cells[near(i,d,-1)],cells[i],cells[j],cells[near(i,d,2)]};
    const bool left=velocity>=0.;
    const auto& donor=line[left?1:2];
    GasFace face{};
    const auto cuts=detail::muscl_trace(gas,{{line,4},1,d,component(grid.spacing,d)},left,fractions,face);
    report.slope_cuts+=cuts;
    bool fallback=cuts==8 || complement(face)>2.*complement(donor);
    for(std::size_t k=0;k<fractions.size && !fallback;++k)
      fallback=face.density*face.fractions.data[k]>2.*donor.density*donor.fractions.data[k];
    if(cut) *cut=fallback?8:cuts;
    if(fallback) {
      ++report.first_order_faces;
      return donor;
    }
    return face;
  }
  bool predict_openings() {
    status=openings(grid,[&](std::size_t i,unsigned s,unsigned d,int sign) {
      detail::GasOpening face;
      face.flux.species=fractions;
      const auto result=detail::gas_opening(gas,grid.ports[s],d,sign,cells[i],cells[i].velocity,0.,face);
      if(!result) return result;
      if(grid.ports[s].kind==GasPortKind::pressure_outlet)
        outlet[row(i,d)]=component(cells[i].velocity,d);
      // The pressure impulse belongs to the residual only.
      const double dm=-sign*dt*theta*face.flux.mass/component(grid.spacing,d);
      if(fractions.size) r[i]+=dm;
      add(predictor[i],dm,face.donor);
      return Status{};
    });
    return bool(status);
  }
  bool predict_mixture() {
    // Predict density and momentum together. A composition jump at a
    // common velocity must not create an acceleration in this predictor.
    for(std::size_t i=0;i<n;++i) r[i]=base[i].density;
    auto flux=[&](auto i,auto j,unsigned d,double inv) {
      const double v=.5*(component(cells[i].velocity,d)+component(cells[j].velocity,d));
      const auto face=material(i,j,d,v);
      const double q=dt*theta*v*inv*face.density;
      const auto u=face.velocity;
      return std::array<double,4>{q,q*u.x,q*u.y,q*u.z};
    };
    if(!pairs(4,flux,[&](auto i,unsigned,double sign,const double* f) {
      r[i]+=sign*f[0];
      add(predictor[i],sign,{f[1],f[2],f[3]});
    })) return false;
    if(!predict_openings()) return false;
    double invalid{};
    for(std::size_t i=0;i<n;++i) {
      if(!(r[i]>0. && std::isfinite(r[i]))) {invalid=1.;break;}
      auto& u=predictor[i];
      u={u.x/r[i],u.y/r[i],u.z/r[i]};
      if(!std::isfinite(u.x) || !std::isfinite(u.y) || !std::isfinite(u.z)) {invalid=1.;break;}
    }
    if(grid.exchange) status=grid.exchange->maximum(invalid);
    return status && !invalid;
  }
  bool predict_single() {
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
    if(!pairs(3,flux,[&](auto i,unsigned,double sign,const double* f) {
      add(predictor[i],sign,{f[0],f[1],f[2]});
    })) return false;
    return predict_openings();
  }
  bool predict() {
    for(std::size_t i=0;i<n;++i) predictor[i]=base[i].momentum_density;
    if(!(fractions.size?predict_mixture():predict_single())) return false;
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
    if(!ports.empty()) {
      ports[side].area_m2+=area_dt/dt;
      exchange.row(side)[1+d]-=sign*area_dt*p/dt;
    }
  }
  double density(std::size_t i) const {
    const auto& q=trial[i];
    if(!fractions.size) return q.density;
    detail::point::FractionSum total{};
    for(std::size_t k=0;k<fractions.size;++k) total.add(q.species_density.data[k]);
    total.add(r[i]);
    return total.value();
  }
  bool apply_openings() {
    status=openings(grid,[&](std::size_t i,unsigned s,unsigned d,int sign) {
      auto velocity=predictor[i];
      if(!fractions.size) {
        const double rho=base[i].density;
        velocity={velocity.x/rho,velocity.y/rho,velocity.z/rho};
      }
      detail::GasOpening face;
      GasFace traces[2];
      face.traces=traces;
      auto& f=face.flux;
      f.species=fractions;
      const auto h=grid.spacing;
      const double inv=1./component(h,d), area=h.x*h.y*h.z*inv;
      const double scale=-sign*dt*inv;
      auto& q=trial[i];
      const auto& port=grid.ports[s];
      // A cell touches at most one open plane. Other faces already
      // supplied their mass and normal impulse. Slip has neither here.
      const detail::PortBalance balance{
        (1.-theta)*base[i].density+theta*density(i),
        sign*((1.-theta)*component(base[i].momentum_density,d)+theta*component(q.momentum_density,d)),
        theta*dt*inv};
      // The pressure outlet may change branch. Start from its latest
      // local solution, without retaining it across retries.
      const bool pressure=port.kind==GasPortKind::pressure_outlet;
      if(pressure) axis(velocity,d)=outlet[row(i,d)];
      const auto result=detail::gas_opening(gas,port,d,sign,cells[i],velocity,theta*dp[i],face,&balance);
      if(!result) return result;
      if(pressure) outlet[row(i,d)]=face.velocity;
      // Physical ports carry total mass. The internal mixture workspace
      // carries the closure species until all fluxes have been collected.
      if(fractions.size) {
        double independent{};
        for(std::size_t k=0;k<fractions.size;++k) {
          q.species_density.data[k]+=scale*f.species.data[k];
          independent+=f.species.data[k];
        }
        r[i]+=scale*(f.mass-independent);
      } else q.density+=scale*f.mass;
      direction[i]+=scale*f.mass;
      add(q.momentum_density,scale,f.momentum);
      q.energy_density+=scale*f.energy;
      normal[i]+=theta*dt*inv*face.response;
      // A split HLLE return can drain interior gas even at zero net flow.
      double out=sign*f.mass;
      if(face.origin==detail::PortMaterial::split && f.fallback!=GasFallback::none) {
        const auto parts=detail::hybrid::decompose(traces[0],traces[1],
            component(traces[0].velocity,d),component(traces[1].velocity,d),f,true);
        out=sign>0?parts.left:-parts.right;
      }
      image[i]+=dt*inv*std::max(0.,out);
      donor_cfl=std::max(donor_cfl,dt*detail::gas_rate(grid.cells,h,face.donor,0.));
      const double area_dt=area*dt;
      detail::accumulate_flux(report.boundary_change.data(),-sign*area_dt,f);
      auto* v=report.surfaces.data()+8*s;
      v[0]+=area_dt;
      v[2]-=sign*area_dt*f.mass;
      v[3]-=sign*area_dt*f.momentum.x;
      v[4]-=sign*area_dt*f.momentum.y;
      v[5]-=sign*area_dt*f.momentum.z;
      v[6]-=sign*area_dt*f.energy;
      if(!ports.empty()) {
        ports[s].add(area,-sign*area*f.mass);
        detail::accumulate_flux(exchange.row(s),-sign*area,f);
      }
      return Status{};
    });
    return bool(status);
  }
  double residual() {
    const double invalid=std::numeric_limits<double>::infinity();
    if(!share(dp,[](unsigned){})) return invalid;
    report.surfaces={};
    std::fill(ports.begin(),ports.end(),PortFlow{});
    exchange.clear();
    // Only halo entries of normal are needed by the predictor below.
    // Its owned entries now hold the nonnegative boundary diagonal.
    std::fill_n(normal,n,0.);
    std::fill(report.boundary_change.begin(),report.boundary_change.end(),0.);
    const auto ns=fractions.size;
    // Keep the total carried by the face, before species partitioning.
    // CG direction is available until the next linear correction.
    const auto mass_slot=6+ns+(heat?Image::width:0);
    // The CG image is free during residual assembly. Count only outgoing
    // mass per cell volume, before the incoming material can cancel it.
    donor_cfl=0.;
    // The residual vector is free until recovery. Use it to transport
    // the balance species, including an exactly empty incoming stream.
    for(std::size_t i=0;i<n;++i) {
      copy_state(trial[i],base[i]);
      image[i]=direction[i]=0.;
      if(heat) detail::remap::start(base[i],cells[i].pressure_pa,prior[i]).pack(heat+i*Image::width);
      if(ns) r[i]=complement(cells[i]);
    }
    auto flux=[&](auto i,auto j,unsigned d,double inv)->const std::vector<double>& {
      const double delta=(cells[j].pressure_pa-cells[i].pressure_pa)+theta*(dp[j]-dp[i]);
      const double p=detail::PressureStage{cells[i].pressure_pa}.at(dp[i],theta)+.5*delta;
      const double right=j<n?component(predictor[j],d):normal[j];
      const double predicted=.5*(component(predictor[i],d)+right);
      const double correction=theta*dt*inv*delta;
      if(ns) {
        // Pressure work uses the same volume flux as every partial
        // density. The closure occupies slot zero of the MPI packet.
        const double v=predicted-2.*correction/(cells[i].density+cells[j].density);
        unsigned cuts{};
        auto face=material(i,j,d,v,&cuts);
        double specific{};
        if(heat) {
          // Apply the species limiter and its fallback to the energy departure too.
          const auto donor=v>=0.?i:j;
          auto source=[&](auto k){return detail::remap::Donor{cells[k],prior[k]};};
          if(!detail::remap::carry(gas.thermo(),source(v>=0.?near(i,d,-1):i),
                source(donor),source(v>=0.?j:near(i,d,2)),face,v>=0.?1:-1,cuts,specific)) {
            face=cells[donor];
            specific=prior[donor]/face.density;
            if(cuts!=8) ++report.first_order_faces;
          }
        }
        const double volume=dt*inv*v;
        const double q=volume*face.density;
        packet[mass_slot]=q;
        packet[0]=volume*complement(face);
        packet[1]=q*face.velocity.x;
        packet[2]=q*face.velocity.y;
        packet[3]=q*face.velocity.z;
        packet[4]=detail::PressureFace{p}.volume_energy(volume,face.energy_density);
        if(heat) {
          const auto moved=detail::remap::transfer(cells[i],cells[j],face,volume,specific);
          packet[4]+=moved.extra;
          moved.pack(packet.data()+6+ns);
        }
        for(std::size_t k=0;k<ns;++k) packet[6+k]=q*face.fractions.data[k];
      } else {
        const double m=predicted-correction;
        Real3 u;
        double e,v;
        convected(i,j,d,m,u,e,v);
        const double q=dt*inv*m;
        packet[0]=q;
        packet[1]=q*u.x;
        packet[2]=q*u.y;
        packet[3]=q*u.z;
        packet[4]=detail::PressureFace{p}.mass_energy(q,e,v);
      }
      packet[5]=dt*inv*p;
      if(j>=n) ++report.shared_faces;
      return packet;
    };
    if(!pairs(mass_slot+std::size_t(ns!=0),flux,[&](auto i,unsigned d,double sign,const double* f) {
      direction[i]+=sign*f[ns?mass_slot:0];
      double moved=f[0];
      if(ns) {
        r[i]+=sign*f[0];
        if(heat) {
          auto* slot=heat+i*Image::width;
          auto material=Image::unpack(slot);
          material.apply(sign,Image::unpack(f+6+ns));
          material.pack(slot);
        }
        for(std::size_t k=0;k<ns;++k) {
          trial[i].species_density.data[k]+=sign*f[6+k];
          moved+=f[6+k];
        }
      } else trial[i].density+=sign*f[0];
      image[i]+=std::max(0.,-sign*moved);
      trial[i].energy_density+=sign*f[4];
      add(trial[i].momentum_density,sign,{f[1],f[2],f[3]});
      axis(trial[i].momentum_density,d)+=sign*f[5];
    })) return invalid;
    if(!apply_openings()) return invalid;
    for(unsigned d=0;d<3;++d) if(size[d]>1 && grid.boundary[d]!=GasBoundary::periodic)
      for(std::size_t i=0;i<n;++i) {
        const int k=int(i/stride[d]%size[d]);
        if(((!k && !peer(2*d)) || (k==size[d]-1 && !peer(2*d+1))) &&
           grid.ports[2*d+(k!=0)].kind==GasPortKind::slip)
          force(i,d,k?1:-1,cells[i].pressure_pa+theta*dp[i]);
      }
    double norm{};
    for(std::size_t i=0;i<n;++i) {
      GasRecovery q{};
      if(ns) {
        if(!(r[i]>=0.)) {norm=invalid;break;}
        trial[i].density=density(i);
        q.primitive.fractions=fractions;
      }
      // A local EOS failure must still join the global rejection decision.
      auto effective=trial[i];
      if(heat) {
        for(std::size_t k=0;k<ns;++k)
          fractions.data[k]=trial[i].species_density.data[k]/trial[i].density;
        if(!detail::remap::moment(gas.thermo(),trial[i].density,fractions,
                                 Image::unpack(heat+i*Image::width),next[i])) {norm=invalid;break;}
        effective=detail::remap::resolved(trial[i],next[i]);
      }
      if(!gas.recover(effective,q,cells[i].temperature_k)) {norm=invalid;break;}
      const detail::PressureStage stage{cells[i].pressure_pa};
      r[i]=stage.residual(q.primitive.pressure_pa,dp[i]);
      if(!std::isfinite(r[i])) {norm=invalid;break;}
      norm=std::max(norm,stage.relative(r[i]));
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
  // For the initial pressure predictor use only the compact wave part L.
  // The old pressure and its halo are already present in cells.
  bool multiply(bool seed=false) {
    if(!seed && !share(direction,[](unsigned){})) return false;
    for(std::size_t i=0;i<n;++i) image[i]=seed?0.:(1.+normal[i])*direction[i];
    for(unsigned d=0;d<3;++d) {
      if(size[d]==1) continue;
      const double inv=1./component(grid.spacing,d);
      auto diff=[&](std::size_t i,std::size_t j) {
        const double a=.5*(cells[i].sound_speed+cells[j].sound_speed)*dt*theta*inv;
        return a*a*(seed?cells[i].pressure_pa-cells[j].pressure_pa:direction[i]-direction[j]);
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
    std::copy_n(r,n,rhs);
    std::copy_n(r,n,direction);
    std::fill_n(increment,n,0.);
    const double start=dot(r,r);
    if(!(start>0.) || !std::isfinite(start)) return false;
    double rr=start;
    const double target=start*detail::pressure_relative2;
    for(std::size_t it=0;it<iterations;++it) {
      ++report.pressure_iterations;
      if(!multiply()) return false;
      const double denominator=dot(direction,image);
      if(!(denominator>0. && std::isfinite(denominator))) return false;
      const double alpha=rr/denominator;
      for(std::size_t i=0;i<n;++i) {
        increment[i]+=alpha*direction[i];
        r[i]-=alpha*image[i];
      }
      const double next=dot(r,r);
      if(!std::isfinite(next)) return false;
      if(next<=target) {
        // A small correction on top of a large pressure change must
        // not be recovered by subtracting two nearly equal pressures.
        std::copy_n(increment,n,direction);
        if(!multiply()) return false;
        for(std::size_t i=0;i<n;++i) r[i]=rhs[i]-image[i];
        rr=dot(r,r);
        if(!std::isfinite(rr)) return false;
        if(detail::check_pressure(report.linear,rr,start)) {
          for(std::size_t i=0;i<n;++i) dp[i]+=increment[i];
          return true;
        }
        // Replace the residual and restart within the original CG budget.
        std::copy_n(r,n,direction);
        continue;
      }
      for(std::size_t i=0;i<n;++i) direction[i]=r[i]+(next/rr)*direction[i];
      rr=next;
    }
    return false;
  }
  // A pressure impulse can accelerate a cell after the initial advective
  // bound was chosen. Only test a converged trial, on every rank.
  bool stable() {
    // Pressure is implicit. The MUSCL material on every face still
    // comes from the fixed base, also on closed and periodic meshes.
    double cfl=donor_cfl,defect=0.;
    for(std::size_t i=0;i<n;++i) {
      const auto m=trial[i].momentum_density;
      const double rho=trial[i].density;
      defect=std::max(defect,std::abs((rho-base[i].density)-direction[i]));
      const Real3 v{m.x/rho,m.y/rho,m.z/rho};
      cfl=std::max({cfl,image[i]/base[i].density,
                    dt*detail::gas_rate(grid.cells,grid.spacing,v,0.)});
    }
    const auto h=grid.spacing;
    report.continuity_kg_s=defect*(h.x*h.y*h.z/dt);
    if(grid.exchange) status=grid.exchange->maximum(cfl,report.continuity_kg_s);
    report.transport_cfl=cfl;
    if(!detail::PressureWindow::transport_ok(cfl)) {
      report.rejected_transport_cfl=std::max(report.rejected_transport_cfl,cfl);
      return false;
    }
    return bool(status);
  }
  bool solve(bool resolved) {
    std::fill_n(dp,n,0.);
    if(!predict()) return false;
    report.predictor_error=0.;
    constexpr Status reject{StatusCode::rejected_step,854U};
    auto sweep=[&](unsigned used) {
      return detail::pressure_sweeps(report,reject,[&]() {
        report.pressure_error=residual();
        return status;
      },[&]() { return correct()?Status{}:reject; },used);
    };
    const auto first=report.pressure_updates;
    auto result=sweep(0);
    if(!result && status && resolved && report.peak_cfl>1. &&
       report.pressure_updates==first+1 && !std::isfinite(report.pressure_error)) {
      // The old pressure can empty a cell before the first EOS call.
      // Seed only dp with (I + port + L)^{-1} (-L p_old / theta).
      // The failed assembly counts against the same nonlinear limit.
      if(!multiply(true)) return false;
      for(std::size_t i=0;i<n;++i) r[i]=-image[i]/theta;
      if(!correct()) return false;
      result=sweep(1);
    }
    return result && stable();
  }
};
}  // namespace

Status detail::static_planes(const SupersonicGas& gas,const GasGrid& grid,
                             const GasConserved* state,Span<double> work) noexcept {
  return openings(grid,[&](std::size_t i,unsigned s,unsigned d,int sign) {
    const auto& port=grid.port(s,i);
    if(!fixed_static(port) || grid.solid(i)) return Status{};
    const double slope=grid.columns.data && d==1?grid.slope(i,sign>0):0.;
    return check_static(gas,port,d,sign,state[i],work,slope);
  },true);
}

Status detail::acoustic_rate(const SupersonicGas& gas,const GasGrid& grid,const GasFace* cells,
                             Span<double> work,double& rate) noexcept {
  return openings(grid,[&](std::size_t i,unsigned s,unsigned d,int sign) {
    GasOpening face;
    face.flux.species=work;
    const auto result=gas_opening(gas,grid.ports[s],d,sign,cells[i],cells[i].velocity,0.,face);
    if(result) rate=std::max(rate,gas_rate(grid.cells,grid.spacing,face.donor,0.));
    return result;
  });
}

// The caller has already validated all openings at the committed state.
// A tentative pressure, velocity or chemical increment may still drive a
// physical port outside its subsonic domain. Never mask plan or MPI errors.
static Status trial_opening(Status s) noexcept {
  constexpr auto port=detail::point::kPort;
  if(s.code==port.code && s.detail==port.detail)
    return {StatusCode::rejected_step,port.detail};
  return s;
}

// Re-evaluate the next admissible boundary trace without depositing flux.
// The last reaction can change both the incident pressure and sound speed
// while keeping the cell velocity (and its transport CFL) unchanged.
Status GasStepper::acoustic_endpoint(const SupersonicGas& gas,const GasGrid& grid,
    const GasConserved* state,Span<double> y,Span<double> flux,double dt,GasStepReport& report) {
  double donor{},wave{};
  auto status=openings(grid,[&](std::size_t i,unsigned s,unsigned d,int sign) {
    GasRecovery q;
    q.primitive.fractions=y;
    auto recovered=gas.recover(state[i],q);
    if(!recovered) return recovered;
    const auto cell=gas_face(state[i],q);
    detail::GasOpening face;
    face.flux.species=flux;
    const auto result=detail::gas_opening(gas,grid.ports[s],d,sign,cell,cell.velocity,0.,face);
    if(result) {
      donor=std::max(donor,dt*detail::gas_rate(grid.cells,grid.spacing,face.donor,0.));
      wave=std::max(wave,dt*detail::gas_rate(grid.cells,grid.spacing,cell.velocity,cell.sound_speed));
    }
    return result;
  });
  if(!status) return trial_opening(status);
  if(grid.exchange) status=grid.exchange->maximum(donor,wave);
  if(!status) return status;
  report.peak_cfl=std::max(report.peak_cfl,wave);
  report.transport_cfl=std::max(report.transport_cfl,donor);
  if(!detail::PressureWindow::transport_ok(donor)) {
    report.rejected_transport_cfl=std::max(report.rejected_transport_cfl,donor);
    return {StatusCode::rejected_step,854U};
  }
  return {};
}

// One trial at the caller's dt. The enclosing split step owns retries and
// commits only after any second chemical half-step has also succeeded.
Status GasStepper::acoustic(const SupersonicGas& gas,const GasGrid& grid,
                            Span<const GasConserved> state,double dt,double wave,bool resolved,GasStepReport& report) {
  const auto n=state.size;
  // A zero-dimensional reactor has no faces. Its transport map is the
  // identity, including density, without reconstructing a balance species.
  if(n==1 && !grid.exchange) {
    std::fill(port_stage_.begin(),port_stage_.end(),PortFlow{});
    exchange_stage_.clear();
    copy_state(trial_[0],state.data[0]);
    return {};
  }
  const auto count=grid.exchange?grid.exchange->storage():n;
  const auto ns=gas.thermo().independent_species_count();
  // A single face or inversion uses this slot at a time. Neither the
  // start-of-step fractions nor the caller's arrays are scratch storage.
  const Span<double> fractions{ns?species_.data()+(2*n+count)*ns:nullptr,ns};
  // Match the single-domain limit min(2*N,512) even on uneven partitions.
  double budget=double(std::min<std::size_t>(2*n,512));
  if(grid.exchange) {
    const auto status=grid.exchange->sum(budget);
    if(!status) return status;
  }
  const auto iterations=std::size_t(std::min(budget,512.));
  report.peak_cfl=wave*dt;
  const double unresolved=1.-1./std::max(1.,report.peak_cfl);
  const double theta=.5*(1.+unresolved*unresolved);
  auto* work=rates_.data();
  Acoustic job{gas,grid,faces_.data(),state.data,trial_.data(),report,n,
               predictor_.data(),outlet_.data(),work,work+count,work+2*count,work+3*count,work+4*count,
               work+5*count,work+5*count+n,outgoing_.data(),incoming_.data(),boundary_,fractions,dt,theta,iterations,
               port_stage_,exchange_stage_};
  if(grid.thermal_moment.data) {
    job.prior=remap_.data();
    job.next=remap_.data()+count;
    job.heat=job.next+n;
  }
  const auto before=report.pressure_updates;
  if(job.solve(resolved)) return {};
  if(!job.status) {
    const auto status=trial_opening(job.status);
    if(status.code==StatusCode::rejected_step && status.detail==detail::point::kPort.detail) {
      if(report.pressure_updates==before) ++report.rejected_open_predict;
      else ++report.rejected_open_correct;
    }
    return status;
  }
  return {StatusCode::rejected_step,854U};
}
}  // namespace hundun
