// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "flow_block_pressure_detail.hpp"
#include "flow_block_segment_detail.hpp"
#include "discrete_acoustic_detail.hpp"
#include "io_output_detail.hpp"
#include "pdf_blocks_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>

namespace hundun::detail::block_ark {

// With a segment index, dt is the whole H, from is V_(i-1) (V0 at
// i=0) and only the current S_i may change. The previous endpoints,
// earlier S1 and q.first are not scratch. Without an index, retain GKC.
// Use the converged I1 = F1 - S1. At fixed I1, each outward high-order
// excess X contributes -alpha*dt*X/V to B2. Its low-order base L need
// not be admissible by itself. Only the actual physical trial can fail.
inline Status bound_excess(BlockProjection& q,GasRun& a,const GasConserved* from,double dt,
                           bool& overdraft,unsigned level=std::numeric_limits<unsigned>::max()) {
  overdraft=false;
  auto& s=*a.blocks;
  auto& conv=s.work.convection;
  if(!conv.width || q.y.empty()) return {};
  constexpr Status reject{StatusCode::rejected_step,886U};
  constexpr Status communication{StatusCode::mpi_failure,886U};
  const auto& b=s.mesh.grid;
  const auto& join=s.mesh.join;
  const auto w=a.step.boundary_change.size();
  const bool segments=level!=std::numeric_limits<unsigned>::max();
  if(segments && level>3) return reject;
  const auto slot=segments?level%2:1u;
  const double half=segments?dt/6.:0.;
  // The stage-zero pressure trace has zero diagonal, but S0 has span H/6.
  const double h=segments?(level?half:0.):ark::gamma_ark*dt;
  const double span=segments?0.:ark::alpha*dt;
  auto limit=[&](int i){return q.second.data()+w*i;};
  int active[2]{};
  std::size_t seeds{},restricted{},negative{};
  for(std::size_t i=0;i<s.wet.size();++i) {
    const auto j=w*i;
    const auto* full=s.rates.data()+j;
    const auto* slow=q.slow[slot].data()+j;
    auto* r=limit(int(i));
    bool seed=false,cut=false;

    if(segments) {
      auto base=[&](double x,std::size_t k) {
        const double implicit=level?full[k]-slow[k]:0.;
        return segment::bases(level,half,x,implicit,level==2?q.slow[1][j+k]:0.);
      };
      auto reserve=[&](std::size_t k,segment::Bases low,double rate) {
        segment::Allowance allowed;
        if(!segment::allowance(level,half,low,rate,r[k],a.volumes[i],allowed)) {
          active[0]=2; // collective reject before either exchange
          return;
        }
        r[k]=allowed.keep;
        seed|=allowed.seed;
        cut|=allowed.keep<1.;
        if(a.trace && allowed.negative_base) ++negative;
      };
      auto rem=base(from[i].density,0);
      double balance=slow[0];
      for(std::size_t k=5;k<w;++k) {
        const auto low=base(from[i].species_density.data[k-5],k);
        reserve(k,low,slow[k]);
        rem.endpoint-=low.endpoint;
        rem.next-=low.next;
        balance-=slow[k];
      }
      reserve(4,rem,balance);
    } else {
      const double scale=span/a.volumes[i];
      // Store the retained fraction for each outgoing partial density.
      // No credit for a positive increment on another face: that neighbour
      // may have to restrict it. This also protects cells with B2 >= 0.
      auto allowance=[&](std::size_t k,double low,double rate) {
        if(low+span*rate<0. && rate<0.) seed=true;
        if(a.trace && low<0.) ++negative;
        const double loss=scale*r[k];
        // Leave only a rounding margin in the fraction, never edit a state.
        constexpr double roundoff=32.*std::numeric_limits<double>::epsilon();
        r[k]=loss>0. && low<loss?std::max(0.,low/loss-roundoff):1.;
        cut|=r[k]<1.;
      };
      auto base=[&](double z,std::size_t k) {
        return ark::known(2,z,dt,q.first[j+k],q.slow[0][j+k],full[k]-slow[k],0.);
      };
      double rem=base(from[i].density,0),balance=slow[0];
      for(std::size_t k=5;k<w;++k) {
        const double low=base(from[i].species_density.data[k-5],k);
        allowance(k,low,slow[k]);
        rem-=low;
        balance-=slow[k];
      }
      allowance(4,rem,balance);
    }
    r[0]=cut;
    if(seed) ++seeds;
    if(!cut) continue;
    ++restricted;
    const int p=s.wet[i];
    for(int side=0;side<6;++side) {
      const int n=p+b.step(side);
      if(b.wet[n] && b.site[n]==metric::Site::partition) active[1]=1;
    }
  }
  if(!active[0]) active[0]=seeds!=0;
  if(MPI_Allreduce(MPI_IN_PLACE,active,2,MPI_INT,MPI_MAX,a.comm)!=MPI_SUCCESS) return communication;
  if(active[0]==2) return reject;
  if(!active[0]) return {};
  overdraft=true; // collective risk before limiting, not a failed gas recovery

  // Rebuild only faces touching a restricted cell. Use the same physical
  // predictor, slope ranges, pressure traces, orientation and owner as
  // the last complete pass. trial() advanced local velocities only.
  for(std::size_t i=0;i<s.wet.size();++i) {
    auto* r=limit(int(i));
    q.velocity[s.wet[i]].mid={r[1],r[2],r[3]};
    r[1]=0.; // has a nonzero contribution in the scratch sum
    r[2]=0.; // has an actually limited face
  }
  const metric::ProjectionFaces model{s,a.input.blocks->zones,q.p.data(),q.grad.data(),
    q.velocity.data(),q.slopes,{q.y.data(),q.y.size()},a.input.gas.thermo(),h,
    nullptr,false,true,true,q.replaying?q.reduced.data():nullptr};
  auto& work=q.work;
  const bool shared=active[1]!=0;
  const auto links=shared?join.links.size():0;
  const int width=int(w+1);
  auto wet=[&](const metric::Link& e) {
    return b.wet[e.cell] && b.wet[e.cell+b.step(e.side)];
  };
  if(shared) {
    work.prepare(join,width);
    for(std::size_t j=0;j<links;++j) {
      const auto& e=join.links[j];
      if(join.rank>e.peer && wet(e)) {
        const auto* r=limit(s.slot[e.cell]);
        if(r[0]) std::copy_n(r,w,work.send.data()+j*width);
      }
    }
    join.exchange(a.comm,width,work.send,work.receive);
    std::fill(work.send.begin(),work.send.end(),0.);
  }

  // The stage RHS is dead. Accumulate integrated rates there, updating each cell
  // just once. A restricted cell visits ALL its wet pairs and sums the
  // retained flux directly. Its unrestricted neighbour only needs the
  // signed difference. This avoids subtracting a nearly cancelled correction.
  auto add=[&](int i,const double* x,double factor,bool changed) {
    auto* r=limit(i);
    if(changed) r[2]=1.;
    if(!r[0] && !changed) return;
    auto& z=q.known.cells[i];
    if(!r[1]) {
      z.density=z.energy_density=0.;
      z.momentum_density={};
      std::fill_n(z.species_density.data,w-5,0.);
      r[1]=1.;
    }
    z.density+=factor*x[0];
    z.momentum_density.x+=factor*x[1];
    z.momentum_density.y+=factor*x[2];
    z.momentum_density.z+=factor*x[3];
    z.energy_density+=factor*x[4];
    for(std::size_t k=5;k<w;++k) z.species_density.data[k-5]+=factor*x[k];
  };
  std::size_t candidates{},limited{},remote{};
  double smallest=1.;
  auto visit=[&](int p,int side,std::size_t link) {
    const int n=p+b.step(side);
    if(model.lowered && (model.lowered[p] || model.lowered[n])) return true;
    const int i=s.slot[p],j=link==links?s.slot[n]:-1;
    const double* left=limit(i);
    const double* right=j>=0?limit(j):work.receive.data()+link*width;
    if(!left[0] && !right[0]) return true;
    metric::Panel f{p,n,side,{}};
    if(!b.face(p,side,f.face)) return false;
    const auto area=f.face.area;
    const double size=std::sqrt(metric::dot(area,area));
    const Real3 normal{area.x/size,area.y/size,area.z/size};
    projection::Metric m;
    double sound{};
    const double un=model.projected(f,normal,metric::weight(b,f),m,sound);
    const auto pair=conv.pair(model.gas,b,f,s.face.data());
    if(pair.first_order) return true;
    const auto& donor=un>=0.?pair.left:pair.right;
    const auto& cell=s.face[un>=0.?p:n];
    auto* x=work.rate.data();
    metric::ProjectionFlux out{};
    out.normal_velocity=un;
    out.gas.mass=donor.density*un;
    GasFlux delta{};
    delta.species={x+5,w-5};
    metric::ProjectionFaces::correct(delta,out,cell,donor);
    x[0]=delta.mass;
    x[1]=delta.momentum.x;
    x[2]=delta.momentum.y;
    x[3]=delta.momentum.z;
    x[4]=delta.energy;
    for(std::size_t k=0;k<w;++k) x[k]*=size;

    ++candidates;
    double keep=1.;
    auto restrict_rate=[&](std::size_t k,double rate) {
      if(rate>0. && left[0]) keep=std::min(keep,left[k]);
      if(rate<0. && right[0]) keep=std::min(keep,right[k]);
    };
    double closure=x[0];
    for(std::size_t k=5;k<w;++k) {
      restrict_rate(k,x[k]);
      closure-=x[k];
    }
    restrict_rate(4,closure);
    const double remove=1.-keep;
    // The right-cell rate always has the opposite orientation. Where
    // the original correction is retained in storage, send only its change.
    add(i,x,left[0]?-keep:remove,keep<1.);
    const double factor=right[0]?keep:-remove;
    if(j>=0) add(j,x,factor,keep<1.);
    else {
      auto* send=work.send.data()+link*width;
      for(std::size_t k=0;k<w;++k) send[k]=factor*x[k];
      send[w]=keep<1.;
    }
    if(keep==1.) return true;
    ++limited;
    if(j<0) ++remote;
    smallest=std::min(smallest,keep);
    // S0 participates only in the next algebraic RHS. No accepted
    // material or kinetic-energy integral is drawn from that trace.
    if(level==0) return true;
    if(auto* tr=a.input.grid.transport;tr && tr->track_energy) {
      const auto u=s.face[p].velocity,v=s.face[n].velocity;
      const Real3 dm{x[1]-.5*(u.x+v.x)*x[0],x[2]-.5*(u.y+v.y)*x[0],
                     x[3]-.5*(u.z+v.z)*x[0]};
      tr->stage.kinetic.transport-=remove*metric::dot(metric::difference(v,u),dm);
    }
    if(s.pdf) {
      // Both advective donors use the same signed velocity. Overwrite
      // the owner record before the original RK quadrature, exactly once.
      const double mass=un*(keep*donor.density+remove*cell.density);
      if(!s.pdf->record(i,side,size,mass,std::max(mass,0.),std::min(mass,0.))) return false;
    }
    return true;
  };

  Status status;
  // Local pairs use the positive side. Visit a restricted/restricted
  // pair only from its owner; shared pairs always use the lower rank.
  if(restricted) for(int p:s.wet) if(limit(s.slot[p])[0]) {
    for(int side=0;side<6;++side) {
      const int n=p+b.step(side);
      if(!b.wet[n] || b.site[n]!=metric::Site::local) continue;
      if(!(side&1) && limit(s.slot[n])[0]) continue;
      if(!visit(side&1?p:n,side|1,links)) status=reject;
    }
  }
  for(std::size_t j=0;j<links;++j) {
    const auto& e=join.links[j];
    if(join.rank<e.peer && wet(e) && !visit(e.cell,e.side,j)) status=reject;
  }
  if(shared) {
    join.exchange(a.comm,width,work.send,work.receive);
    for(std::size_t j=0;j<links;++j) {
      const auto& e=join.links[j];
      if(join.rank<e.peer || !wet(e)) continue;
      const auto* x=work.receive.data()+j*width;
      add(s.slot[e.cell],x,1.,x[w]!=0.);
    }
  }

  std::size_t remaining{};
  for(std::size_t i=0;i<s.wet.size();++i) {
    auto& v=q.velocity[s.wet[i]];
    v.mid=v.free;
    const auto* r=limit(int(i));
    if(!r[2]) continue;
    const auto& z=q.known.cells[i];
    const auto j=w*i;
    const double inv=1./a.volumes[i];
    auto update=[&](std::size_t k,double sum) {
      auto& full=s.rates[j+k];
      auto& slow=q.slow[slot][j+k];
      const double before=slow;
      const double next=r[0]?inv*sum:before+inv*sum;
      if(next==before) return;
      // Only the advective excess changes. Preserve the entire implicit
      // contribution, including pressure work and physical diffusion.
      full=(full-before)+next;
      slow=next;
      if(!std::isfinite(full) || !std::isfinite(slow)) status=reject;
    };
    update(0,z.density);
    update(1,z.momentum_density.x);
    update(2,z.momentum_density.y);
    update(3,z.momentum_density.z);
    update(4,z.energy_density);
    for(std::size_t k=5;k<w;++k) update(k,z.species_density.data[k-5]);
    if(a.trace && segments) {
      // Inspect the actual recomposed states, including closure. This
      // diagnostic cannot replace a collective physical endpoint check.
      auto inspect=[&](double v0,std::size_t k) {
        const double endpoint=level?v0+2.*half*s.rates[j+k]:v0;
        const double sx=q.slow[slot][j+k];
        const double term=level==2?3.*sx-2.*q.slow[1][j+k]:sx;
        return segment::Bases{endpoint,level==3?0.:endpoint+half*term};
      };
      const auto negative_part=[&](segment::Bases x) {
        return (level && x.endpoint<0.) || (level<3 && x.next<0.);
      };
      auto rem=inspect(from[i].density,0);
      for(std::size_t k=5;k<w;++k) {
        const auto part=inspect(from[i].species_density.data[k-5],k);
        rem.endpoint-=part.endpoint;
        rem.next-=part.next;
        remaining+=negative_part(part);
      }
      remaining+=negative_part(rem);
    } else if(a.trace) {
      auto known=[&](double u,std::size_t k) {
        return ark::known(2,u,dt,q.first[j+k],q.slow[0][j+k],s.rates[j+k],q.slow[1][j+k]);
      };
      double rem=known(from[i].density,0);
      for(std::size_t k=5;k<w;++k) {
        const auto part=known(from[i].species_density.data[k-5],k);
        rem-=part;
        remaining+=part<0.;
      }
      remaining+=rem<0.;
    }
  }
  if(a.trace && (seeds || restricted || candidates)) {
    if(segments)
      std::fprintf(stdout,"GAS imex_budget rank=%d replay=%d seeds=%zu restricted=%zu candidates=%zu "
                   "limited=%zu shared=%zu min_keep=%.9g negative_low=%zu negative_changed=%zu level=%u\n",
                   a.rank,int(q.replaying),seeds,restricted,candidates,limited,remote,smallest,negative,remaining,level);
    else
      std::fprintf(stdout,"GAS imex_budget rank=%d replay=%d seeds=%zu restricted=%zu candidates=%zu "
                 "limited=%zu shared=%zu min_keep=%.9g negative_low=%zu negative_changed=%zu\n",
                 a.rank,int(q.replaying),seeds,restricted,candidates,limited,remote,smallest,negative,remaining);
  }
  return output_collective_status(a.comm,status);
}

}  // namespace hundun::detail::block_ark
