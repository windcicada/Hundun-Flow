// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "mpi_block_detail.hpp"
#include "io_coast_grid_detail.hpp"

namespace hundun::detail {
namespace {

struct Message {
  int peer;
  std::size_t offset, count;
};

struct Scatter {
  int cell;
  std::size_t offset;
};

struct Route {
  std::vector<Message> sends, receives;
  std::vector<int> gather;
  std::vector<Scatter> scatter;
};

int slot(int halo,int depth,bool edges) {
  if ((halo!=1 && halo!=2) || depth<1 || depth>halo)
    throw std::invalid_argument("invalid Decomp exchange depth");
  return 2*(halo+depth-2)+int(edges);
}

// The file uses inclusive native indices. A compact pressure vector
// drops the outer layer on every side, including in plane strides.
template<class Visit>
void cells(const std::array<int,6>& b,const std::array<int,3>& n,int halo,Visit visit) {
  const int first=2-halo, sy=n[0]+2*halo, sz=sy*(n[1]+2*halo);
  int inc[3];
  for (int d=0;d<3;++d) {
    const int a=b[2*d], z=b[2*d+1];
    if (std::min(a,z)<first || std::max(a,z)>n[d]+1+halo)
      throw std::invalid_argument("Decomp range outside exchange layout");
    inc[d]=z>=a ? 1 : -1;
  }
  for (int k=b[4];k!=b[5]+inc[2];k+=inc[2])
    for (int j=b[2];j!=b[3]+inc[1];j+=inc[1])
      for (int i=b[0];i!=b[1]+inc[0];i+=inc[0])
        visit(i-first+(j-first)*sy+(k-first)*sz);
}

Route make_route(const CoastDecomp& layout,int rank,int halo,int depth,bool edges) {
  const auto& n=layout.owned[rank];
  const auto ranks=layout.owned.size();
  std::vector<std::vector<int>> from(ranks);
  std::vector<std::size_t> counts(ranks);
  std::vector<int> peer;
  Route plan;
  for (int layer=1;layer<=depth;++layer)
    for (int kind=1;kind<=(edges ? 3 : 1);++kind)
      for (const auto& r:layout.transfers) {
        if (r.depth!=layer || r.kind!=kind) continue;
        if (r.source==rank)
          cells(r.send,n,halo,[&](int i){from.at(r.target).push_back(i);});
        if (r.target==rank)
          cells(r.receive,n,halo,[&](int i){
            peer.push_back(r.source);
            plan.scatter.push_back({i,counts.at(r.source)++});
          });
      }

  // Coalesce all segments to one message per peer, without changing the
  // order in which coincident edge and corner destinations are written.
  std::size_t base=0;
  for (std::size_t p=0;p<ranks;++p) {
    if (!from[p].empty()) {
      plan.sends.push_back({int(p),plan.gather.size(),from[p].size()});
      plan.gather.insert(plan.gather.end(),from[p].begin(),from[p].end());
    }
    if (counts[p]) {
      plan.receives.push_back({int(p),base,counts[p]});
      const auto length=counts[p];
      counts[p]=base;
      base+=length;
    }
  }
  for (std::size_t i=0;i<peer.size();++i) plan.scatter[i].offset+=counts[peer[i]];
  return plan;
}

}  // namespace

struct BlockRoutes {
  std::array<Route,6> plan;
};

// Even a one-rank layout can have self-coupled or periodic ghosts.
bool BlockExchange::local_transport() const noexcept {
  if(!routes)return blocks_x==1 && blocks_z==1;
  const auto& p=routes->plan[slot(1,1,false)];
  return p.gather.empty() && p.scatter.empty();
}

void BlockExchange::bind(const CoastDecomp& layout) {
  int size{},local{};
  if (MPI_Comm_size(comm,&size)!=MPI_SUCCESS || MPI_Comm_rank(comm,&local)!=MPI_SUCCESS ||
      local!=rank || int(layout.owned.size())!=size ||
      layout.owned[rank]!=std::array<int,3>{nx,ny,nz})
    throw std::invalid_argument("Decomp and communicator do not match");
  auto next=std::make_shared<BlockRoutes>();
  for (int halo:{1,2})
    for (int depth=1;depth<=halo;++depth)
      for (bool edges:{false,true})
        next->plan[slot(halo,depth,edges)]=make_route(layout,rank,halo,depth,edges);
  routes=std::move(next);
}

void BlockExchange::transfer_ranges(float* const* fields,int channels,int halo,int depth,
                                    bool edges,int stride) const {
  if (!routes || channels<1 || stride<1) throw std::invalid_argument("invalid block exchange");
  const auto& plan=routes->plan[slot(halo,depth,edges)];
  if (std::max(plan.gather.size(),plan.scatter.size())>
      std::size_t(std::numeric_limits<int>::max()/channels))
    throw std::length_error("Decomp exchange exceeds MPI count");
  outgoing.resize(plan.gather.size()*channels);
  incoming.resize(plan.scatter.size()*channels);
  requests.resize(plan.receives.size()+plan.sends.size());
  std::size_t request=0;
  constexpr int tag=87;
  for (const auto& m:plan.receives)
    if (MPI_Irecv(incoming.data()+m.offset*channels,int(m.count*channels),MPI_FLOAT,
                  m.peer,tag,comm,&requests[request++])!=MPI_SUCCESS)
      throw std::runtime_error("Decomp receive");
  for (const auto& m:plan.sends) {
    auto* dst=outgoing.data()+m.offset*channels;
    for (std::size_t i=m.offset;i<m.offset+m.count;++i) {
      const auto q=std::ptrdiff_t(plan.gather[i])*stride;
      for (int f=0;f<channels;++f) *dst++=fields[f][q];
    }
    if (MPI_Isend(outgoing.data()+m.offset*channels,int(m.count*channels),MPI_FLOAT,
                  m.peer,tag,comm,&requests[request++])!=MPI_SUCCESS)
      throw std::runtime_error("Decomp send");
  }
  if (request && MPI_Waitall(int(request),requests.data(),MPI_STATUSES_IGNORE)!=MPI_SUCCESS)
    throw std::runtime_error("Decomp completion");
  for (const auto& dst:plan.scatter) {
    const auto q=std::ptrdiff_t(dst.cell)*stride;
    const auto* src=incoming.data()+dst.offset*channels;
    for (int f=0;f<channels;++f) fields[f][q]=src[f];
  }
}

}  // namespace hundun::detail
