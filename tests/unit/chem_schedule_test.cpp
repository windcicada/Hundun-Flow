// SPDX-License-Identifier: Apache-2.0
#include "chem_schedule_detail.hpp"
#include "../../include/chem_activation.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>

namespace {
using namespace hundun::detail::chem_schedule;

bool activation() {
  using hundun::ReactionRange;
  constexpr ReactionRange range{};
  constexpr ReactionRange custom{650.5,1200.75};
  constexpr ReactionRange restored{600.,3200.,true};
  if(!range.valid() || range.enabled(std::nextafter(800.,0.)) || !range.enabled(800.) ||
     !range.enabled(std::nextafter(3200.,0.)) || range.enabled(3200.) ||
     !custom.valid() || !custom.enabled(650.5) || custom.enabled(1200.75) ||
     !restored.valid() || !restored.enabled(3200.) ||
     restored.enabled(std::nextafter(3200.,3300.))) return false;
  if(ReactionRange{0.,800.}.valid() || ReactionRange{800.,800.}.valid() ||
     ReactionRange{1200.,800.}.valid() ||
     ReactionRange{800.,std::numeric_limits<double>::infinity()}.valid() ||
     ReactionRange{std::numeric_limits<double>::quiet_NaN(),3200.}.valid()) return false;
  return true;
}

bool coverage() {
  // Only the left two parent cells are active in the source. The second
  // refines, the third coarsens, and the dry fourth must carry no cost.
  const Grid grid{{0,0,0},{8,2,2},{2,2,2}};
  const Box parents{0,{0,0,0},{8,2,2},2,0};
  const Box children{1,{4,0,0},{6,2,2},8,1};
  const History past{grid,{{parents,{Sample{2,18},Sample{2,22}}},
                           {children,{Sample{8,152},Sample{8,232}}}},true};
  const Box refined{1,{2,0,0},{4,2,2},8,1};
  const Box dry{1,{6,0,0},{8,2,2},0,1};
  const auto source=[](Index i){return i[0]<2;};
  const auto target=[](Index i){return i[0]==0 || i[0]==2;};
  const auto wet=[](Index){return true;};
  const auto solid=[](Index){return false;};
  const std::vector<Box> boxes{parents,refined,dry};
  std::vector<Link> links{
    {0,0,wet_overlap(grid,parents,parents,source,target)},
    {0,1,wet_overlap(grid,parents,refined,source,wet)},
    {1,0,wet_overlap(grid,children,parents,wet,target)}};
  if(wet_overlap(grid,parents,dry,source,solid)!=0) return false;
  const auto plan=schedule(past,grid,boxes,links,2);
  if(!plan.ready || plan.move || plan.same!=8 || plan.refined!=8 || plan.coarsened!=8 ||
     plan.work[0]!=Work{30.,42.} || plan.work[1]!=Work{80.,96.} ||
     plan.work[2]!=Work{}) return false;
  // An incomplete mask must never be interpreted as zero work.
  links.pop_back();
  return !schedule(past,grid,boxes,links,2).ready;
}

bool assignment() {
  // Fixed work 50/10 on the mesh plus two 20-unit fine blocks per rank.
  const Grid grid{{0,0,0},{8,1,1},{2,1,1}};
  const Price price{1.,1.,true};
  History past{grid,{},true};
  std::vector<Box> boxes;
  std::vector<Link> links;
  for(int i=0;i<6;++i) {
    const int x=i<2?2*i:i+2;
    Box box{i<2?0:1,{x,0,0},{x+(i<2?2:1),1,1},1,i==0 || i==2 || i==3?0:1};
    const Sample half{1,i==0?49u:i==1?9u:19u};
    boxes.push_back(box);
    box.owner=1-box.owner; // The preceding chemistry assignment was different.
    past.records.push_back({box,{half,half}});
    const auto j=links.size();
    links.push_back({j,j,i<2?2u:1u});
  }
  const auto baseline=schedule(past,grid,boxes,links,2);
  const auto plan=schedule(past,grid,boxes,links,2,price);
  if(!baseline.ready || baseline.move || !plan.ready || !plan.move ||
     plan.before!=Work{90.,90.} || plan.after!=Work{70.,70.} ||
     plan.margin!=20. || plan.transfer!=2. || plan.slots!=1 ||
     plan.owner!=std::vector<int>{0,1,1,0,1,1}) return false;
  const auto costly=schedule(past,grid,boxes,links,2,{19.,1.,true});
  if(costly.move || costly.owner!=baseline.owner) return false; // strict threshold
  std::reverse(boxes.begin(),boxes.end());
  for(auto& link:links) link.target=boxes.size()-1-link.target;
  std::reverse(links.begin(),links.end());
  const auto reverse=schedule(past,grid,boxes,links,2,price);
  if(!reverse.move || !std::equal(reverse.owner.begin(),reverse.owner.end(),plan.owner.rbegin()))
    return false;
  // A near tie in the first half should not veto a clear net benefit.
  past.records[0].half[0].rhs=9;
  past.records[1].half[0].rhs=11;
  for(std::size_t i=2;i<past.records.size();++i) past.records[i].half[0].rhs=1;
  const auto split=schedule(past,grid,boxes,links,2,price);
  if(!split.move || split.before!=Work{16.,90.} || split.after!=Work{18.,70.} ||
     split.margin!=11.) return false;
  // Equal, opposite imbalances admit no reduction in the sum of peaks.
  past.records[1].half[0].rhs=49;
  for(std::size_t i=2;i<past.records.size();++i) past.records[i].half[0].rhs=19;
  if(schedule(past,grid,boxes,links,2,price).move) return false;
  past.accepted=false;
  return !schedule(past,grid,boxes,links,2,price).ready;
}
} // namespace

int main() {
  if(!activation()) {
    std::cerr<<"Reaction temperature range check failed\n";
    return 1;
  }
  if(!coverage() || !assignment()) {
    std::cerr<<"Chemical scheduling check failed\n";
    return 1;
  }
  return 0;
}
