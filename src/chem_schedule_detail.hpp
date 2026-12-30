// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

namespace hundun::detail::chem_schedule {

using Index=std::array<std::int64_t,3>;
using Count=std::uint64_t;
using Work=std::array<double,2>;

// Global half-open coordinates in units of the common finest lattice.
// Caller supplies an unchanged physical domain and nonoverlapping leaves.
struct Grid {
  Index lo,hi,ratio;
};
struct Box {
  int level;
  Index lo,hi;
  Count wet; // number of native, uncovered fluid cells
  int owner; // past chemistry executor or target mesh owner
};
struct Sample {
  Count count,rhs; // samples and actual evaluations, already net of cache hits
};
struct Record {
  Box box;
  std::array<Sample,2> half;
};
struct History {
  Grid grid;
  std::vector<Record> records;
  bool accepted; // both halves of one successful attempt
};
struct Link {
  std::size_t source,target;
  Count units; // common wet volume in finest cells, summed once per pair
};
struct Price {
  double setup{},slot{}; // work units for the full step, including both round trips
  bool calibrated{};
};
struct Plan {
  bool ready{},move{};
  std::vector<Work> work;
  std::vector<int> owner; // target order, mesh owners unless move is true
  Count same{},refined{},coarsened{};
  Work before{},after{}; // baseline and candidate half-step maxima
  Count slots{};
  double margin{},transfer{}; // candidate costs, even if declined
};

inline auto key(const Box& b) {
  return std::tie(b.level,b.lo,b.hi);
}

inline Index stride(const Grid& grid,const Box& b) {
  return b.level==0?grid.ratio:Index{1,1,1};
}

inline Count volume(const Index& size) {
  return Count(size[0])*Count(size[1])*Count(size[2]);
}

inline Count slots(const Box& b) {
  return volume({b.hi[0]-b.lo[0],b.hi[1]-b.lo[1],b.hi[2]-b.lo[2]});
}

inline bool valid(const Grid& grid,const Box& b) {
  if(b.level!=0 && b.level!=1) return false;
  const auto dx=stride(grid,b);
  for(std::size_t k=0;k<3;++k) {
    if(grid.ratio[k]<1 || b.lo[k]<grid.lo[k] || b.hi[k]>grid.hi[k] ||
       b.lo[k]>=b.hi[k] || (b.lo[k]-grid.lo[k])%dx[k] || (b.hi[k]-grid.lo[k])%dx[k])
      return false;
  }
  return b.wet<=slots(b)/volume(dx);
}

// Call only on spatial candidates. Predicates take box-local native cell
// indices. A covered coarse cell and a solid cell both return false.
template<class Source,class Target>
Count wet_overlap(const Grid& grid,const Box& a,const Box& b,Source source,Target target) {
  if(!valid(grid,a) || !valid(grid,b) || !a.wet || !b.wet) return 0;
  const auto da=stride(grid,a),db=stride(grid,b);
  Index lo{},hi{},step{};
  for(std::size_t k=0;k<3;++k) {
    lo[k]=std::max(a.lo[k],b.lo[k]);
    hi[k]=std::min(a.hi[k],b.hi[k]);
    step[k]=std::min(da[k],db[k]);
  }
  Count n=0;
  Index p{},u{},v{};
  for(p[2]=lo[2];p[2]<hi[2];p[2]+=step[2])
    for(p[1]=lo[1];p[1]<hi[1];p[1]+=step[1])
      for(p[0]=lo[0];p[0]<hi[0];p[0]+=step[0]) {
        for(std::size_t k=0;k<3;++k) {
          u[k]=(p[k]-a.lo[k])/da[k];
          v[k]=(p[k]-b.lo[k])/db[k];
        }
        if(source(u) && target(v)) ++n;
      }
  return n*volume(step);
}

// Sum in physical key order, independently of rank and iteration order.
// Each donor provides a per-native-wet-cell estimate for each half.
// Exact volume checks decline unsupported mask changes or missing links.
inline bool project(const History& past,const Grid& grid,const std::vector<Box>& boxes,
                    std::vector<Link>& links,Plan& plan) {
  if(!past.accepted || past.grid.lo!=grid.lo || past.grid.hi!=grid.hi ||
     past.grid.ratio!=grid.ratio || past.records.empty() || boxes.empty()) return false;
  std::set<std::tuple<int,Index,Index>> seen;
  std::vector<Count> supply,demand;
  for(const auto& r:past.records) {
    const auto& b=r.box;
    if(!valid(grid,b) || !seen.emplace(b.level,b.lo,b.hi).second ||
       r.half[0].count!=r.half[1].count) return false;
    for(const auto& s:r.half)
      if(s.count<b.wet || (!b.wet && (s.count || s.rhs))) return false;
    supply.push_back(b.wet*volume(stride(grid,b)));
  }
  seen.clear();
  for(const auto& b:boxes) {
    if(!valid(grid,b) || !seen.emplace(b.level,b.lo,b.hi).second) return false;
    demand.push_back(b.wet*volume(stride(grid,b)));
  }
  for(const auto& l:links)
    if(l.source>=supply.size() || l.target>=demand.size()) return false;
  std::sort(links.begin(),links.end(),[&](const Link& a,const Link& b) {
    if(a.target!=b.target) return key(boxes[a.target])<key(boxes[b.target]);
    return key(past.records[a.source].box)<key(past.records[b.source].box);
  });
  plan.work.resize(boxes.size());
  const Link* previous=nullptr;
  for(const auto& l:links) {
    if(!l.units) continue;
    const auto& r=past.records[l.source];
    const auto& a=r.box;
    const auto& b=boxes[l.target];
    if(l.units>supply[l.source] || l.units>demand[l.target] ||
       (previous && previous->source==l.source && previous->target==l.target)) return false;
    previous=&l;
    Index extent{};
    for(std::size_t k=0;k<3;++k) {
      extent[k]=std::min(a.hi[k],b.hi[k])-std::max(a.lo[k],b.lo[k]);
      if(extent[k]<=0) return false;
    }
    if(l.units>volume(extent)) return false;
    supply[l.source]-=l.units;
    demand[l.target]-=l.units;
    if(a.level==b.level) plan.same+=l.units;
    else if(a.level<b.level) plan.refined+=l.units;
    else plan.coarsened+=l.units;
    const double cells=double(l.units)/double(volume(stride(grid,b)));
    for(std::size_t h=0;h<2;++h) {
      const auto& s=r.half[h];
      plan.work[l.target][h]+=cells*((double(s.count)+double(s.rhs))/double(a.wet));
    }
  }
  const auto missing=[](Count n){return n!=0;};
  return std::none_of(supply.begin(),supply.end(),missing) &&
         std::none_of(demand.begin(),demand.end(),missing);
}

inline double total(Work w) {
  return w[0]+w[1];
}

inline Work peaks(const std::vector<Work>& load) {
  Work result{};
  for(const auto& w:load)
    for(std::size_t h=0;h<2;++h) result[h]=std::max(result[h],w[h]);
  return result;
}

// Only for an accepted regrid. No state is retained between attempts.
// Unpriced plans report a candidate but return the mesh mapping.
inline Plan schedule(const History& past,const Grid& grid,const std::vector<Box>& boxes,
                     std::vector<Link> links,int ranks,Price price={}) {
  Plan plan;
  if(ranks<1 || !std::isfinite(price.setup) || !std::isfinite(price.slot) ||
     price.setup<0. || price.slot<0. || !project(past,grid,boxes,links,plan)) return {};
  std::vector<Work> load(static_cast<std::size_t>(ranks));
  std::vector<std::size_t> order(boxes.size()),jobs;
  std::iota(order.begin(),order.end(),std::size_t{});
  std::sort(order.begin(),order.end(),[&](auto a,auto b){return key(boxes[a])<key(boxes[b]);});
  plan.owner.resize(boxes.size());
  for(auto i:order) {
    const auto& b=boxes[i];
    if(b.owner<0 || b.owner>=ranks) return {};
    plan.owner[i]=b.owner;
    auto& w=load[std::size_t(b.owner)];
    for(std::size_t h=0;h<2;++h) w[h]+=plan.work[i][h];
    if(b.level==1 && b.wet) {
      jobs.push_back(i);
      plan.margin+=total(plan.work[i]);
    }
  }
  plan.ready=true;
  plan.before=plan.after=peaks(load);
  if(jobs.empty()) return plan;
  plan.margin*=.5/double(jobs.size());
  if(ranks==1) return plan;
  std::stable_sort(jobs.begin(),jobs.end(),[&](auto a,auto b) {
    return total(plan.work[a])>total(plan.work[b]);
  });
  // A nearly uniform first half may point in the wrong direction after
  // refinement. Price both peaks together. Require half a typical batch
  // per move to avoid small reverse moves near a tie.
  std::set<std::pair<double,int>> queue;
  for(int r=0;r<ranks;++r) queue.emplace(total(load[std::size_t(r)]),r);
  auto candidate=plan.owner;
  for(auto i:jobs) {
    const int from=candidate[i],to=queue.begin()->second;
    if(from==to) continue;
    auto& a=load[std::size_t(from)];
    auto& b=load[std::size_t(to)];
    Work gain{};
    for(std::size_t h=0;h<2;++h) {
      const auto w=plan.work[i][h];
      gain[h]=std::max(a[h],b[h])-std::max(a[h]-w,b[h]+w);
    }
    const auto cells=slots(boxes[i]); // scratch also copies dry entries
    if(total(gain)<=plan.margin+price.slot*double(cells)) continue;
    queue.erase({total(a),from});
    queue.erase({total(b),to});
    for(std::size_t h=0;h<2;++h) {
      a[h]-=plan.work[i][h];
      b[h]+=plan.work[i][h];
    }
    queue.emplace(total(a),from);
    queue.emplace(total(b),to);
    candidate[i]=to;
    plan.slots+=cells;
  }
  plan.after=peaks(load);
  if(plan.slots) plan.transfer=price.setup+price.slot*double(plan.slots);
  // The total gain must survive the full copy cost. Bound the aggregate
  // predicted penalty in either half independently of the number of jobs.
  plan.move=price.calibrated && plan.slots &&
            plan.after[0]<=plan.before[0]+plan.margin &&
            plan.after[1]<=plan.before[1]+plan.margin &&
            total(plan.before)-total(plan.after)>plan.transfer+plan.margin;
  if(plan.move) plan.owner=std::move(candidate);
  return plan;
}

} // namespace hundun::detail::chem_schedule
