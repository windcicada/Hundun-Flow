// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_detail.hpp"
#include "supersonic_face_detail.hpp"
#ifndef AMREX_USE_GPU
#include "mesh_amrex_pdf_detail.hpp"
#endif

#include <AMReX_MultiFabUtil.H>
#include <AMReX_ParallelDescriptor.H>

#include <algorithm>
#include <cmath>
#include <climits>
#include <cstdio>
#include <iomanip>
#include <numeric>
#include <sstream>

namespace hundun::detail {
namespace {
constexpr double pressure_tolerance=.001;
constexpr Status invalid{StatusCode::numerical_failure,890U};
constexpr int rho=0, pressure=1, temperature=2, sound=3, velocity=4, fraction=7;

// A deterministic tile numbering, also used for the hold counters in restart
// files. Communication volume scales with tiles, not with the cell count.
struct Tiles {
  ax::IntVect size,domain,n;
  Tiles(const ax::Geometry& geom,ax::IntVect step)
      : size(step),domain(geom.Domain().size()),n((domain-ax::IntVect(1))/step+ax::IntVect(1)) {}
  int index(ax::IntVect i) const { return (i[2]*n[1]+i[1])*n[0]+i[0]; }
  ax::Box box(int id) const {
    ax::IntVect lo(id%n[0],(id/n[0])%n[1],id/n[0]/n[1]);
    lo*=size;
    return ax::Box(lo,lo+size-ax::IntVect(1))&ax::Box(ax::IntVect(0),domain-ax::IntVect(1));
  }
  void tag(ax::IntVect i,int radius,const ax::Geometry& g,ax::Vector<int>& marked) const {
    ax::IntVect lo,hi;
    for(int d=0;d<3;++d) {
      const int l=i[d]-radius,r=i[d]+radius;
      const bool wrap=g.isPeriodic(d) && (l<0 || r>=domain[d]);
      if(wrap && 2LL*radius+1>=domain[d]) {lo[d]=0;hi[d]=n[d]-1;}
      else {
        lo[d]=l<0?(wrap?(l+domain[d])/size[d]-n[d]:0):l/size[d];
        hi[d]=r>=domain[d]?(wrap?n[d]+(r-domain[d])/size[d]:n[d]-1):r/size[d];
      }
    }
    for(int z=lo[2];z<=hi[2];++z) for(int y=lo[1];y<=hi[1];++y)
      for(int x=lo[0];x<=hi[0];++x)
        marked[index({(x+n[0])%n[0],(y+n[1])%n[1],(z+n[2])%n[2]})]=2;
  }
};

// Every mixed parent must be covered with a complete ring of neighbors.
// This keeps both staircase states of a physical face on the fine grid.
void pin(const Tiles& tiles,const ax::Geometry& g,const GasMeshPlan& plan,
         ax::Vector<int>& mark,bool initial) {
  for(const auto& e:plan.subcells.mixed)
    tiles.tag({e.parent.x,e.parent.y,e.parent.z},1,g,mark);
  for(const auto& box:plan.fine) if(initial || box.keep) {
    const auto lo=box.lower,hi=box.upper;
    const ax::Box region(ax::IntVect(lo.x,lo.y,lo.z)/tiles.size,
                         ax::IntVect(hi.x-1,hi.y-1,hi.z-1)/tiles.size);
    for(ax::BoxIterator it(region);it.ok();++it) mark[tiles.index(it())]=2;
  }
}

double species_jump(const GasMeshPlan& plan,int k,double gap) {
  const auto& scale=plan.inverse_species_scale;
  return scale.empty()?gap:gap*scale[std::size_t(k)];
}

std::array<double,3> indicators_at(const ax::Array4<const double>& q,ax::IntVect i,
                                   const ax::Geometry& geom,int components,const GasMeshPlan& plan) {
  std::array<double,3> peaks{};
  for(int d=0;d<3;++d) {
    if(geom.Domain().length(d)==1) continue;
    for(int side:{-1,1}) {
      auto j=i;
      j[d]+=side;
      if(!geom.isPeriodic(d) && !geom.Domain().contains(j)) continue;
      if(q(j,rho)==0.) continue; // obstacle in the coarse feature array only
      for(int v:{rho,pressure,temperature}) peaks[0]=std::max(peaks[0],
        std::abs(q(i,v)-q(j,v))/std::min(q(i,v),q(j,v)));
      for(int v=velocity;v<fraction;++v) peaks[1]=std::max(peaks[1],
        std::abs(q(i,v)-q(j,v))/std::max(q(i,sound),q(j,sound)));
      double balance{};
      for(int v=fraction;v<components;++v) {
        const double jump=q(i,v)-q(j,v);
        balance+=jump; // form the physical closure jump before scaling any species
        peaks[2]=std::max(peaks[2],species_jump(plan,v-fraction,std::abs(jump)));
      }
      peaks[2]=std::max(peaks[2],species_jump(plan,components-fraction,std::abs(balance)));
    }
  }
  return peaks;
}

#ifndef AMREX_USE_GPU
// In a reacting block the cell-average state may erase the variation
// entirely. Use the same units as the coarse indicators. The input
// channels of the temporary array are pressure, temperature and sound.
std::array<double,3> sibling_jumps(const PdfArray& state,const ax::Array4<double>& tmp,
                                   const ax::Box& box,int ns,const GasMeshPlan& plan) {
  auto span=[&](auto value,bool relative) {
    double low=value(box.smallEnd()),high=low;
    for(ax::BoxIterator it(box);it.ok();++it) {
      const double x=value(it());
      low=std::min(low,x);
      high=std::max(high,x);
    }
    return relative?(high-low)/low:high-low;
  };
  std::array<double,3> peaks{};
  peaks[0]=span([&](auto i){return state(i,0);},true);
  for(int k:{0,1})
    peaks[0]=std::max(peaks[0],span([&](auto i){return tmp(i,k);},true));
  for(ax::BoxIterator a(box);a.ok();++a) {
    const auto i=a();
    for(ax::BoxIterator b(box);b.ok() && b()!=i;++b) {
      const auto j=b();
      const double speed=std::max(tmp(i,2),tmp(j,2));
      for(int k=1;k<=3;++k) {
        const double delta=state(i,k)/state(i,0)-state(j,k)/state(j,0);
        peaks[1]=std::max(peaks[1],std::abs(delta)/speed);
      }
    }
  }
  for(int k=0;k<=ns;++k) {
    const auto y=[&](auto i){return pdf_component(state,i,5,ns,k,state(i,0))/state(i,0);};
    peaks[2]=std::max(peaks[2],species_jump(plan,k,span(y,false)));
  }
  return peaks;
}
#endif
}  // namespace

// Build from the geometry before taking the first inventory. A restart
// rechecks mandatory coverage without imposing temporary seed regions.
Status GasHierarchy::geometry_layout(ax::BoxArray& fine,bool initial) const {
  const auto r=refRatio(0);
  const Tiles tiles(Geom(0),ax::IntVect(input.amr.block)/r);
  const auto n=std::int64_t(tiles.n[0])*tiles.n[1]*tiles.n[2];
  if(n>INT_MAX) return invalid;
  ax::Vector<int> marked(n,0);
  pin(tiles,Geom(0),input.amr,marked,initial);
  ax::Vector<ax::Box> boxes;
  for(int id=0;id<n;++id) if(marked[id]) boxes.push_back(ax::refine(tiles.box(id),r));
  if(boxes.empty()) return invalid;
  fine=ax::BoxArray(boxes.data(),int(boxes.size()));
  return {};
}

// A coarse center can miss a whole ignition layer. On a fresh start,
// seed tiles cut by region boundaries before taking the initial inventory.
// Interior siblings with the same region need no extra storage.
Status GasHierarchy::initial_regions(ax::BoxArray& fine) const {
  const auto& g=Geom(1);
  const auto ratio=refRatio(0);
  const Tiles tiles(Geom(0),ax::IntVect(input.amr.block)/ratio);
  const auto count=std::int64_t(tiles.n[0])*tiles.n[1]*tiles.n[2];
  if(count>INT_MAX) return invalid;
  ax::Vector<int> marked(count,0);
  // Use the same centers and half-open comparisons as GasCase::region.
  auto first=[&](int d,double edge) {
    int l=0,r=g.Domain().length(d);
    while(l<r) {
      const int m=l+(r-l)/2;
      if(g.ProbLo(d)+(m+.5)*g.CellSize(d)<edge) l=m+1;
      else r=m;
    }
    return l;
  };
  for(std::size_t k=1;k<input.regions.size();++k) {
    const auto& region=input.regions[k];
    ax::IntVect lo,hi;
    for(int d=0;d<3;++d) {
      lo[d]=first(d,component(region.lower,d));
      hi[d]=first(d,component(region.upper,d));
      if(lo[d]==hi[d]) {
        if(!run.rank) std::fprintf(stderr,
            "AMR regions[%zu] contains no fine center on axis %d\n",k-1,d);
        return {StatusCode::invalid_case,861U};
      }
    }
    const auto lower=lo/ratio/tiles.size,upper=(hi-ax::IntVect(1))/ratio/tiles.size;
    for(int d=0;d<3;++d) for(int edge:{lo[d],hi[d]}) {
      if(edge%ratio[d]==0) continue;
      auto l=lower,h=upper;
      l[d]=h[d]=edge/ratio[d]/tiles.size[d];
      const ax::Box face(l,h);
      for(ax::BoxIterator it(face);it.ok();++it) marked[tiles.index(it())]=1;
    }
  }
  ax::Vector<ax::Box> boxes;
  for(int id=0;id<count;++id)
    if(marked[id]) boxes.push_back(ax::refine(tiles.box(id),ratio));
  if(!boxes.empty()) fine=ax::BoxArray(boxes.data(),int(boxes.size()));
  return {};
}

void GasHierarchy::MakeNewLevelFromCoarse(int lev,double,const ax::BoxArray& ba,
                                           const ax::DistributionMapping& dm) {
  auto& fine=levels[lev];
  allocate(fine,lev,ba,dm);
  const auto r=refRatio(lev-1);
  ax::MultiFab parents(ax::coarsen(ba,r),dm,columns,0);
  parents.ParallelCopy(levels[lev-1].state,0,0,columns);
  for(ax::MFIter m(fine.state);m.isValid();++m) {
    const auto b=fine.state.array(m);
    const auto a=parents.const_array(m);
#ifdef AMREX_USE_GPU
    ax::ParallelFor(m.validbox(),columns,[=] AMREX_GPU_DEVICE (int x,int y,int z,int k) noexcept {
      const ax::IntVect i(x,y,z);
      b(i,k)=a(ax::coarsen(i,r),k);
    });
#else
    for(ax::BoxIterator it(m.validbox());it.ok();++it) {
      const auto parent=ax::coarsen(it(),r);
      for(int k=0;k<columns;++k) b(it(),k)=a(parent,k);
    }
#endif
  }
}

void GasHierarchy::RemakeLevel(int lev,double t,const ax::BoxArray& ba,
                               const ax::DistributionMapping& dm) {
  ClearLevel(lev);
  MakeNewLevelFromCoarse(lev,t,ba,dm);
  // Copy the full overlap, including patches that migrated to another rank.
  levels[lev].state.ParallelCopy(previous,0,0,columns);
}

bool GasHierarchy::indicators(ax::MultiFab& q,ax::MultiFab& mean) {
#ifdef AMREX_USE_GPU
  // A failed inversion records a negative sound speed. Do not tag with
  // stale temperature or pressure left in a device scratch array.
  prepare_faces(0,0,0);
  control_bytes+=sizeof(double);
  if(!(levels[0].primitive.min(5,0,true)>0.)) return false;
  for(ax::MFIter m(q);m.isValid();++m) {
    const auto b=q.array(m);
    const auto a=levels[0].state.const_array(m);
    const auto p=levels[0].primitive.const_array(m);
    const auto count=caloric.count;
    const auto box=levels[0].primitive[m].box();
    const auto* y=count?levels[0].primitive[m].dataPtr(7):nullptr;
    ax::ParallelFor(m.validbox(),[=] AMREX_GPU_DEVICE (int x,int j,int z) noexcept {
      const ax::IntVect i(x,j,z);
      b(i,rho)=a(i,0);
      b(i,pressure)=p(i,0);
      b(i,temperature)=p(i,1);
      b(i,sound)=p(i,5);
      for(int d=0;d<3;++d) b(i,velocity+d)=p(i,2+d);
      for(std::size_t k=0;k<count;++k) b(i,fraction+int(k))=y[box.index(i)*count+k];
    });
  }
  if(finestLevel()) {
    prepare_faces(1,0,0);
    control_bytes+=sizeof(double);
    if(!(levels[1].primitive.min(5,0,true)>0.)) return false;
    const ax::MultiFab p(levels[1].primitive,ax::make_alias,0,1);
    ax::average_down(p,mean,0,1,refRatio(0));
  }
#else
  const auto ns=std::size_t(width-5);
  ax::MultiFab child;
  if(finestLevel()) child.define(boxArray(1),DistributionMap(1),mean.nComp(),0);
  int failed{};
  for(int l=0;l<=finestLevel();++l) {
    const auto& state=levels[l].state;
    for(ax::MFIter m(state);m.isValid();++m) {
      const auto a=state.const_array(m);
      const auto b=l?child.array(m):q.array(m);
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        const auto& i=it();
        GasRecovery value;
        auto& v=value.primitive;
        if(ns) v.fractions={scratch.data()+ns,ns};
        if(input.amr.kapila) {
          GasFace face{};
          StreamState phase{};
          if(!stream_state(a,i,v.fractions,face,phase)) {failed=1;break;}
          v.pressure_pa=face.pressure_pa;
          v.temperature_k=face.temperature_k;
          v.velocity=face.velocity;
          value.sound_speed=face.sound_speed;
        } else if(!input.gas.recover(cell(a,i,{scratch.data(),ns},input.amr.thermal_moment),value)) {failed=1;break;}
        if(l) {
          b(i)=v.pressure_pa;
          if(input.grid.reaction) {
            b(i,1)=v.temperature_k;
            b(i,2)=value.sound_speed;
          }
          continue;
        }
        b(i,rho)=!input.fluid_marker.empty() && solid(0,i)?0.:a(i,0);
        b(i,pressure)=v.pressure_pa;
        b(i,temperature)=v.temperature_k;
        b(i,sound)=value.sound_speed;
        b(i,velocity)=v.velocity.x;
        b(i,velocity+1)=v.velocity.y;
        b(i,velocity+2)=v.velocity.z;
        for(int k=0;k<width-5;++k) b(i,fraction+k)=v.fractions.data[k];
      }
    }
  }
  ax::ParallelDescriptor::ReduceIntMax(failed);
  if(failed) return false;
  if(finestLevel()) {
    const auto ratio=refRatio(0);
    // Keep pressure in component zero. Copy the same three jumps to
    // every sibling, so restriction transfers them to the parent owner
    // without dilution or an extra exchange.
    if(input.grid.reaction) for(ax::MFIter m(child);m.isValid();++m) {
      const auto b=child.array(m);
      const auto a=levels[1].state.const_array(m);
      const auto parents=ax::coarsen(m.validbox(),ratio);
      for(ax::BoxIterator it(parents);it.ok();++it) {
        const auto box=ax::refine(ax::Box(it(),it()),ratio);
        const auto jumps=sibling_jumps(a,b,box,width-5,input.amr);
        for(ax::BoxIterator j(box);j.ok();++j)
          for(int k=0;k<3;++k) b(j(),1+k)=jumps[k];
      }
    }
    ax::average_down(child,mean,0,mean.nComp(),ratio);
  }
#endif
  q.FillBoundary(Geom(0).periodicity());
  return true;
}

Status GasHierarchy::adapt(std::uint64_t step,double time,bool check) {
  const auto& plan=input.amr;
  // Parcels can change owners even without a grid change. Only migrate
  // the trial pool. At startup the pool is seeded after the initial remap.
  const auto migrate=[&]() -> Status {
#ifndef AMREX_USE_GPU
    if(step && plan.spray.vapor>=0 && !relocate(flight))
      return {StatusCode::numerical_failure,894U};
#endif
    return {};
  };
  if(!check) return migrate();
  const auto start=MPI_Wtime();
  const auto& g=Geom(0);
  const auto ratio=refRatio(0);
  const Tiles tiles(g,ax::IntVect(plan.block)/ratio);
  const auto nt=std::int64_t(tiles.n[0])*tiles.n[1]*tiles.n[2];
  if(nt>INT_MAX || (!retention.empty() && std::int64_t(retention.size())!=nt)) return invalid;
  retention.resize(nt);
  // The explicit step uses the fastest characteristic of every active level.
  // Allow for a whole tag interval of travel plus the reconstruction stencil.
  const int radius=halo+int(std::ceil(plan.interval*input.control.cfl/(finestLevel()?double(plan.subcells.ratio):1.)));
  ax::Vector<int> mark(nt);
  ax::Vector<double> active(nt);
  double counts[5]{},peaks[2]{};
  double predicted{};
  const bool guard=plan.max_fuel_variance_loss>=0.;
  ax::Vector<double> loss;
  const bool had_fine=finestLevel()!=0;
  {
    const auto& base=levels[0].state;
    ax::MultiFab features(base.boxArray(),base.DistributionMap(),fraction+width-5,1);
#ifdef AMREX_USE_GPU
    constexpr int samples=1;
#else
    const int samples=input.grid.reaction?4:1;
#endif
    ax::MultiFab restricted(base.boxArray(),base.DistributionMap(),samples,0);
    if(!indicators(features,restricted)) return invalid;
#ifdef AMREX_USE_GPU
    const auto pinned=ax::MFInfo().SetArena(ax::The_Pinned_Arena());
    ax::MultiFab q(base.boxArray(),base.DistributionMap(),features.nComp(),1,pinned);
    ax::MultiFab mean;
    ax::iMultiFab selected;
    ax::dtoh_memcpy(q,features);
    if(had_fine) {
      mean.define(base.boxArray(),base.DistributionMap(),1,0,pinned);
      selected.define(base.boxArray(),base.DistributionMap(),1,0,pinned);
      ax::dtoh_memcpy(mean,restricted);
      ax::dtoh_memcpy(selected,leaf);
    }
    ax::Gpu::streamSynchronize();
    for(ax::MFIter m(q);m.isValid();++m) {
      device_to_host+=std::uint64_t(m.fabbox().numPts())*q.nComp()*sizeof(double);
      if(had_fine) device_to_host+=std::uint64_t(m.validbox().numPts())*(sizeof(double)+sizeof(int));
    }
#else
    auto& q=features;
    auto& mean=restricted;
    auto& selected=leaf;
#endif
    for(ax::MFIter m(q);m.isValid();++m) {
      const auto state=q.const_array(m);
      const auto p=had_fine?mean.const_array(m):ax::Array4<const double>{};
      const auto mask=had_fine?selected.const_array(m):ax::Array4<const int>{};
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        const auto& i=it();
#ifndef AMREX_USE_GPU
        if(face_pressure) {
          if(solid(0,i)) continue;
          if(plan.protect_walls && protect_wall(i)) tiles.tag(i,1,g,mark);
        }
#endif
        const auto id=tiles.index(i/tiles.size);
        const bool covered=had_fine && !mask(i);
        const double t=state(i,temperature);
        // A coarse load estimate only. Individual PDF fields enter the reactor independently.
        if(input.grid.reaction && input.reaction.enabled(t)) ++active[id];
        auto jumps=indicators_at(state,i,g,q.nComp(),plan);
        if(covered && samples>1)
          for(int k=0;k<3;++k) jumps[k]=std::max(jumps[k],p(i,1+k));
        for(int k=0;k<3;++k) if(jumps[k]>=plan.refine_jump) ++counts[k];
        const double jump=*std::max_element(jumps.begin(),jumps.end());
        if(jump>=plan.refine_jump) tiles.tag(i,radius,g,mark);
        if(covered) {
          const double gap=std::abs(state(i,pressure)-p(i))/p(i);
          peaks[0]=std::max(peaks[0],gap);
          if(gap>pressure_tolerance) {mark[id]=2;++counts[3];}
          else if(jump>=plan.coarsen_jump) mark[id]=std::max(mark[id],1);
        }
      }
    }
  }
#ifndef AMREX_USE_GPU
  if(guard && had_fine) {
    const auto& fine=levels[1].state;
    const auto h=Geom(1).CellSizeArray();
    const double volume=h[0]*h[1]*h[2];
    loss.resize(nt,0.);
    for(ax::MFIter m(fine);m.isValid();++m) {
      const auto data=fine.const_array(m);
      const auto parents=ax::coarsen(m.validbox(),ratio);
      for(ax::BoxIterator it(parents);it.ok();++it) {
        if(!input.fluid_marker.empty() && solid(0,it())) continue;
        const auto siblings=ax::refine(ax::Box(it(),it()),ratio);
        const auto moment=fuel_moment(data,siblings,width,plan);
        const double gap=moment.loss_density/moment.density_sum;
        const auto id=tiles.index(it()/tiles.size);
        loss[id]+=volume*moment.loss_density;
        peaks[1]=std::max(peaks[1],gap);
        if(gap>plan.max_fuel_variance_loss) {mark[id]=2;++counts[4];}
      }
    }
  }
#endif
  const auto collective=MPI_Wtime();
  ax::ParallelDescriptor::ReduceIntMax(mark.data(),int(nt));
  if(input.grid.reaction) ax::ParallelDescriptor::ReduceRealSum(active.data(),int(nt));
  ax::ParallelDescriptor::ReduceRealMax(peaks,guard?2:1);
  ax::ParallelDescriptor::ReduceRealSum(counts,guard?5:4);
  reduction(collective);

  pin(tiles,g,plan,mark,false);
  auto held=retention;
  ax::Vector<ax::Box> boxes;
  ax::Vector<double> weights;
  for(int id=0;id<nt;++id) {
    if(mark[id]==2) held[id]=plan.hold;
    else if(held[id]) --held[id];
    else if(!mark[id]) {
      if(!loss.empty()) predicted+=loss[id];
      continue;
    }
    const auto parent=tiles.box(id);
    boxes.push_back(ax::refine(parent,ratio));
    weights.push_back(double(parent.numPts())+active[id]*width);
  }
  ax::Vector<int> order(boxes.size()),owners(boxes.size());
  std::iota(order.begin(),order.end(),0);
  std::stable_sort(order.begin(),order.end(),[&](int i,int j){return weights[i]>weights[j];});
  ax::Vector<double> work(run.size);
  for(int id:order) {
    auto light=std::min_element(work.begin(),work.end());
    owners[id]=int(light-work.begin());
    *light+=weights[id];
  }
  const bool has_fine=!boxes.empty();
  const auto next=has_fine?ax::BoxArray(boxes.data(),int(boxes.size())):ax::BoxArray{};
  const bool changed=had_fine!=has_fine || (had_fine &&
    (boxArray(1)!=next || DistributionMap(1).ProcessorMap()!=owners));
  std::vector<double> delta(width);
  double coverage=has_fine?double(next.numPts())/Geom(1).Domain().numPts():0.;
  if(changed) {
    const auto old=inventory();
#ifndef AMREX_USE_GPU
    std::array<double,10> stats{};
    if(input.amr.pdf.fields) stats=pdf_totals();
    if(guard) {
      ax::ParallelDescriptor::ReduceRealSum(predicted);
      predicted/=stats[0];
    }
#endif
    // The synchronized coarse state and the previous fine valid cells stay
    // live until the new hierarchy passes the remap check.
    auto install=[&](bool fine) {
      if(fine) {
        SetFinestLevel(1);
        SetBoxArray(1,levels[1].state.boxArray());
        SetDistributionMap(1,levels[1].state.DistributionMap());
        interfaces();
      } else {
        SetFinestLevel(0);
        ClearBoxArray(1);
        ClearDistributionMap(1);
        leaf.clear();
        correction.reset();
      }
    };
    // work[0] now holds the previous accepted state. Keep its allocation
    // until the new mesh passes the conservative transfer check.
    ax::MultiFab accepted;
    if(had_fine && step) accepted=std::move(levels[1].work[0]);
    if(!has_fine) ClearLevel(1);
    else if(had_fine) RemakeLevel(1,time,next,ax::DistributionMapping(owners));
    else MakeNewLevelFromCoarse(1,time,next,ax::DistributionMapping(owners));
    install(has_fine);
    if(run.trace && !step && has_fine) {
      // With no time advancement, restricting the new fine field must
      // recover the pre-transfer parent even for migrated overlaps.
      ax::MultiFab roundtrip(boxArray(0),DistributionMap(0),width,0);
      ax::MultiFab::Copy(roundtrip,levels[0].state,0,0,width,0);
      ax::average_down(levels[1].state,roundtrip,0,width,ratio);
      ax::MultiFab::Subtract(roundtrip,levels[0].state,0,0,width,0);
      if(!run.rank) std::printf("AMR remap_max_abs");
      for(int k=0;k<width;++k) {
        const auto error=roundtrip.norm0(k);
        if(!run.rank) std::printf(" %.12g",error);
      }
      if(!run.rank) std::printf("\n");
    }
    delta=inventory();
    std::vector<double> scale(width);
    for(int k=0;k<width;++k) {
      scale[k]=std::abs(delta[k])+std::abs(old[k]);
      delta[k]-=old[k];
    }
    ax::ParallelDescriptor::ReduceRealSum(delta.data(),width);
    ax::ParallelDescriptor::ReduceRealSum(scale.data(),width);
    bool valid=std::isfinite(ceiling(0,time));
    for(int k=0;k<width;++k)
      if(!(std::abs(delta[k])<=1.e-11*std::max(1.,scale[k]))) valid=false;
    // Keep both old time levels until the new owners accept their parcels.
    auto status=valid?migrate():invalid;
#ifndef AMREX_USE_GPU
    if(status && input.amr.pdf.fields && !pdf_remap(stats,pdf_totals(),step,time)) status=invalid;
#endif
    if(!status) {
      levels[1]=GasLevel{};
      if(had_fine) {
        allocate(levels[1],1,previous.boxArray(),previous.DistributionMap());
        levels[1].state=std::move(previous);
        if(step) levels[1].work[0]=std::move(accepted);
      }
      install(had_fine);
      return status;
    }
    previous.clear();
    ++revision;
  } else {
    const auto status=migrate();
    if(!status) return status;
  }
  retention.swap(held);
  const auto elapsed=MPI_Wtime()-start;
  regrid_seconds+=elapsed;
  if(!run.rank) {
    std::ostringstream line;
    line<<std::setprecision(17)<<step<<','<<time<<','<<revision<<','<<boxes.size()<<','<<radius;
    for(int k=0;k<4;++k) line<<','<<counts[k]/g.Domain().numPts();
    line<<','<<peaks[0]<<','<<coverage<<','<<elapsed;
    for(double x:delta) line<<','<<x;
    if(guard) line<<','<<counts[4]/g.Domain().numPts()<<','<<peaks[1]<<','<<predicted;
    changes+=line.str()+"\n";
  }
  return {};
}
}  // namespace hundun::detail
