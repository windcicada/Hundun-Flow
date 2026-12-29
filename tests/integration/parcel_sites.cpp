// SPDX-License-Identifier: Apache-2.0
// MPI geometry receipt. Only coordinates and site ids enter the search.
#include "spray_sites_detail.hpp"

#include <cstdio>
#include <fstream>
#include <stdexcept>

namespace {
using namespace hundun;
namespace m=hundun::detail::metric;
void check(bool ok) {
  if(!ok) throw std::runtime_error("parcel site geometry");
}
void run(char* argv[],int rank) {
  auto mesh=m::read_blocks(MPI_COMM_WORLD,argv[1],std::string(argv[2])=="-"?"":argv[2]);
  const auto& g=mesh.grid;
  std::vector<int> wet;
  g.each([&](int p,int,int,int){if(g.wet[p]) wet.push_back(p);});
  std::ifstream in(argv[3]);
  SpraySpec spec;
  auto& nozzle=spec.injectors.emplace_back();
  nozzle.id=1;
  auto& r=nozzle.ring.emplace();
  auto& c=nozzle.origin_m;
  auto& a=nozzle.axis;
  check(bool(in>>c.x>>c.y>>c.z>>a.x>>a.y>>a.z>>r.radius_m>>nozzle.cone_half_angle_rad
               >>nozzle.speed_m_per_s>>r.position_tolerance_m));
  SprayInjectionSite pt;
  while(in>>pt.id) {
    check(bool(in>>pt.position_m.x>>pt.position_m.y>>pt.position_m.z));
    r.sites.push_back(pt);
  }
  check(in.eof() && !r.sites.empty());
  m::BlockSites sites;
  check(bool(sites.bind(MPI_COMM_WORLD,mesh,wet,spec)));
  std::uint64_t count[]{wet.size(),0,0,0};
  for(const auto& e:mesh.join.links) {
    int q=e.cell+g.step(e.side);
    if(g.wet[q]) check(sites.cells().owner(sites.id(q))==e.peer);
    else check(sites.id(q)==UINT64_MAX);
    if(g.wet[e.cell] && g.wet[q]) ++count[1];
    if(g.wet[e.cell] && !g.wet[q]) ++count[2];
  }
  std::ofstream out;
  for(const auto& s:r.sites) {
    spray::detail::ParcelLocation found;
    spray::Vector3 x{s.position_m.x,s.position_m.y,s.position_m.z};
    check(bool(sites.locate(x,{0,1,1},found)));
    const auto id=found.global_cell;
    if(found.owner_rank!=rank) {
      check(sites.cell(id)<0);
      continue;
    }
    const int p=sites.cell(id);
    check(p>=0 && g.wet[p] && sites.id(p)==id && sites.contains(id,x));
    if(!count[3]) out.open("found."+std::to_string(rank));
    check(bool(out<<s.id<<','<<rank<<','<<p<<','<<id<<'\n'));
    ++count[3];
  }
  if(count[3]) { out.close(); check(bool(out)); }
  check(MPI_Allreduce(MPI_IN_PLACE,count,4,MPI_UINT64_T,MPI_SUM,MPI_COMM_WORLD)==MPI_SUCCESS);
  check(count[3]==r.sites.size() && count[1]%2==0);
  if(!rank)
    std::printf("wet=%zu joined=%zu wall=%zu points=%zu length=%.12g\n",
                std::size_t(count[0]),std::size_t(count[1]/2),std::size_t(count[2]),
                std::size_t(count[3]),sites.length());
}
}  // namespace

int main(int argc,char** argv) {
  MPI_Init(&argc,&argv);
  int rank{};
  MPI_Comm_rank(MPI_COMM_WORLD,&rank);
  try {
    check(argc==4);
    run(argv,rank);
  } catch(const std::exception& e) {
    std::fprintf(stderr,"rank=%d %s\n",rank,e.what());
    MPI_Abort(MPI_COMM_WORLD,1);
    return 1;
  }
  MPI_Finalize();
}
