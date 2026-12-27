// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_detail.hpp"
#include "discrete_trace_detail.hpp"

#include <AMReX_MultiFabUtil.H>
#include <cmath>

namespace hundun::detail {

// For two fixed compositions the partial masses are independent. Evolving
// a second, algebraically dependent set of species equations would lose
// relative accuracy as one of the two streams leaves a cell.
void GasHierarchy::stream_totals(const ax::Array4<double>& a,const ax::IntVect& i) const {
  const auto& f=input.amr.feed;
  const double m=a(i,width),n=a(i,width+1);
  a(i,0)=m+n;
  for(int k=5;k<width;++k) a(i,k)=m*f[0].y[k-5]+n*f[1].y[k-5];
}

bool GasHierarchy::stream_state(const ax::Array4<const double>& a,const ax::IntVect& i,
                                Span<double> y,GasFace& q,StreamState& s) const {
  const auto& feeds=input.amr.feed;
  const double rho=a(i,0);
  if(!(rho>0.) || !std::isfinite(rho)) return false;
  for(int j=0;j<2;++j) {
    s.mass[j]=a(i,width+j);
    s.volume[j]=a(i,width+2+j);
  }
  // Verify both representations. Do not project the conserved mixture
  // back onto a pressure surface, including during a failed trial.
  if(!(std::abs(s.mass[0]+s.mass[1]-rho)<1.e-11*rho &&
       std::abs(s.volume[0]+s.volume[1]-1.)<1.e-11)) return false;
  double sum{};
  for(std::size_t k=0;k<y.size;++k) {
    const double mass=a(i,5+int(k));
    const double check=s.mass[0]*feeds[0].y[k]+s.mass[1]*feeds[1].y[k];
    if(!(mass>=0. && std::abs(mass-check)<1.e-11*rho)) return false;
    y.data[k]=mass/rho;
    sum+=mass;
  }
  if(sum>rho) return false;
  q.fractions={y.data,y.size};
  q.density=rho;
  q.velocity={a(i,1)/rho,a(i,2)/rho,a(i,3)/rho};
  q.energy_density=a(i,4);
  return stream_pressure(input.gas.thermo(),feeds,s,q);
}

bool GasHierarchy::stream_flux(const MeshBlock& view,const ax::IntVect& i,int d,GasWave wave,
                              const ax::Array4<double>& dst,GasFlux& f) {
  const auto stride=view.stride(d);
  const auto r=view.offset(tuple(i)),l=r-stride;
  const auto ns=f.species.size;
  const auto& feeds=input.amr.feed;
  GasFace a=traces[l],b=traces[r];
  StreamState sa=streams[l],sb=streams[r];
  auto reconstruct=[&](std::size_t k,int side,GasFace& q,StreamState& mix,Span<double> y) {
    const auto& lo=traces[k-stride];
    const auto& hi=traces[k+stride];
    const auto& prev=streams[k-stride];
    const auto& next=streams[k+stride];
    const auto trace=[&](double left,double mid,double right) {
      return mid+.5*side*point::limited(mid-left,right-mid,1.);
    };
    q.pressure_pa=trace(lo.pressure_pa,q.pressure_pa,hi.pressure_pa);
    q.velocity.x=trace(lo.velocity.x,q.velocity.x,hi.velocity.x);
    q.velocity.y=trace(lo.velocity.y,q.velocity.y,hi.velocity.y);
    q.velocity.z=trace(lo.velocity.z,q.velocity.z,hi.velocity.z);
    for(int j=0;j<2;++j) {
      mix.volume[j]=trace(prev.volume[j],mix.volume[j],next.volume[j]);
      // A missing phase has no temperature and supplies no slope.
      if(prev.volume[j] && mix.volume[j] && next.volume[j])
        mix.temp[j]=trace(prev.temp[j],mix.temp[j],next.temp[j]);
    }
    return stream_energy(input.gas.thermo(),feeds,mix,q,y);
  };
  const auto first=[&]() {
    a=traces[l];
    b=traces[r];
    sa=streams[l];
    sb=streams[r];
  };
  if(wave!=GasWave::hlle && (!reconstruct(l,1,a,sa,{scratch.data(),ns}) ||
      !reconstruct(r,-1,b,sb,{ns?scratch.data()+ns:nullptr,ns}))) return false;
  const auto normal=MeshBlock::normal(d);
  auto status=gas_flux(input.gas,wave,normal,a,b,f);
  if(f.fallback!=GasFallback::none && wave!=GasWave::hlle) {
    const auto why=f.fallback;
    first();
    wave=GasWave::hlle;
    status=gas_flux(input.gas,wave,normal,a,b,f);
    f.fallback=why;
  }
  if(!status) return false;

  // Use exactly the final fan, including HLLE after a failed star.
  // A star's mass velocity differs from its volume velocity.
  const double sl=f.left_speed,sr=f.right_speed;
  const double ul=component(a.velocity,d),ur=component(b.velocity,d);
  double ml{},mr{},vl{},vr{};
  if(sl>=0.) ml=vl=ul;
  else if(sr<=0.) mr=vr=ur;
  else if(wave==GasWave::hlle) {
    ml=vl=(sr/(sr-sl))*(ul-sl);
    mr=vr=(-sl/(sr-sl))*(ur-sr);
  } else {
    const double zl=a.density*(sl-ul),zr=b.density*(sr-ur);
    const double sm=(b.pressure_pa-a.pressure_pa+zl*ul-zr*ur)/(zl-zr);
    if(sm>=0.) {ml=f.mass/a.density;vl=sm;}
    else {mr=f.mass/b.density;vr=sm;}
  }
  for(int j=0;j<2;++j) {
    dst(i,width+j)=ml*sa.mass[j]+mr*sb.mass[j];
    dst(i,width+2+j)=vl*sa.volume[j]+vr*sb.volume[j];
  }
  return true;
}

// Use a single area flux across levels at each RK stage. A single
// end-of-step correction cannot reconstruct beta(stage) * div(u_face).
bool GasHierarchy::stream_stage(unsigned s,GasStage clock) {
  for(unsigned pass=0;;++pass) {
    if(pass) ++replays;
    for(int lev=0;lev<2;++lev) {
      // A failed coarse leaf can depend on a fine-owned face. Retry
      // both levels with the same first-order flux, then reduce dt.
      levels[lev].bad.setVal(pass?1:0);
      if(!faces(lev,s,pass!=0,clock)) return false;
    }
    const auto start=MPI_Wtime();
    for(int d=0;d<3;++d) if(Geom(0).Domain().length(d)>1)
      ax::average_down_faces(levels[1].flux[d],levels[0].flux[d],refRatio(0),Geom(0));
    sync_seconds+=MPI_Wtime()-start;
    bool blocked=false;
    if(update(0,s,clock,blocked) && update(1,s,clock,blocked)) break;
    if(pass) return false;
  }
  const auto start=MPI_Wtime();
  average(s+1);
  sync_seconds+=MPI_Wtime()-start;
  // The next stage checks its own CFL, including restricted parents.
  return s!=2 || std::isfinite(rate(0,3));
}
}  // namespace hundun::detail
