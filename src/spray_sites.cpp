// SPDX-License-Identifier: Apache-2.0
#include "spray_sites_detail.hpp"

#include "io_output_detail.hpp"
#include "mesh_locate_detail.hpp"
#include "spray_feed_detail.hpp"

#include <climits>
#include <cstdio>

namespace hundun::detail::metric {
namespace {
constexpr Status geometry_error{StatusCode::invalid_case,10407};
constexpr Status comm_error{StatusCode::mpi_failure,10407};
using spray::Vector3;

struct Box {
  Vector3 lo, hi;
  Box(const Block& g, int p) noexcept {
    const auto a=g.quad(p,0), b=g.quad(p,1);
    lo=hi={a[0].x,a[0].y,a[0].z};
    for(const auto* side : {&a,&b}) for(const auto& v:*side) {
      const double x[]{v.x,v.y,v.z};
      for(int d=0;d<3;++d) {
        lo[d]=std::min(lo[d],x[d]);
        hi[d]=std::max(hi[d],x[d]);
      }
    }
    // The box is a search filter only. locate_point decides actual membership.
    for(int d=0;d<3;++d) {
      const double pad=128.*std::numeric_limits<double>::epsilon()*
          std::max(std::abs(lo[d]),std::abs(hi[d]));
      lo[d]-=pad;
      hi[d]+=pad;
    }
  }
  bool covers(const Vector3& x) const noexcept {
    return lo[1]<=x[1] && x[1]<=hi[1] && lo[2]<=x[2] && x[2]<=hi[2];
  }
};
}  // namespace

Status BlockSites::bind(MPI_Comm comm,const Mesh& mesh,const std::vector<int>& wet,
                        const SpraySpec& spec) {
  if(auto status=cells_.bind_wet(comm,wet.size()); !status) return status;
  const auto& g=mesh.grid;
  const auto& join=mesh.join;
  std::vector<std::uint64_t> send,recv,hit;
  std::vector<int> inside;
  double volume=std::numeric_limits<double>::max();
  auto status=output_collective_stage(comm,[&]() -> Status {
    if(grid_ || spec.injectors.empty()) return geometry_error;
    for(const auto& input:spec.injectors) {
      if(!input.ring) {
        const auto& o=input.origin_m;
        points_.push_back({{o.x,o.y,o.z}});
      } else {
        const auto sites=spray_sites(input);
        if(sites.empty()) return geometry_error;
        for(const auto& s:sites) points_.push_back({s.position_m});
      }
    }
    for(const auto& pt:points_)
      for(double x:pt.xyz) if(!std::isfinite(x)) return geometry_error;
    if(points_.size()>std::size_t(INT_MAX/2)) return geometry_error;
    std::sort(points_.begin(),points_.end(),[](const Point& a,const Point& b){return a.xyz<b.xyz;});
    // Equal coordinates may have distinct injectors or distinct directions.
    // Deduplicate only the lookup, never the injection sequence or its weights.
    points_.erase(std::unique(points_.begin(),points_.end(),
                              [](const Point& a,const Point& b){return a.xyz==b.xyz;}),points_.end());
    const auto n=points_.size();
    hit.assign(2*n,missing);
    inside.assign(n,0);
    ids_.assign(g.node.size(),missing);
    for(std::size_t i=0;i<wet.size();++i) {
      const int p=wet[i];
      if(p<0 || std::size_t(p)>=ids_.size() || !g.wet[p] || ids_[p]!=missing ||
         !(g.volume[p]>0.) || !std::isfinite(g.volume[p])) return geometry_error;
      volume=std::min(volume,g.volume[p]);
      ids_[p]=cells_.first()+i;
      const Box box(g,p);
      if(points_.back().xyz[0]<box.lo[0] || points_.front().xyz[0]>box.hi[0]) continue;
      auto it=std::lower_bound(points_.begin(),points_.end(),box.lo[0],
                               [](const Point& pt,double x){return pt.xyz[0]<x;});
      for(;it!=points_.end() && it->xyz[0]<=box.hi[0];++it) {
        const auto& x=it->xyz;
        if(!box.covers(x)) continue;
        const auto test=locate_point(g,p,{x[0],x[1],x[2]});
        if(test.kind==PointClass::invalid) {
          std::fprintf(stderr,"SPRAY uncertain cell rank=%d cell=%d point=(%.17g,%.17g,%.17g)\n",
                       join.rank,p,x[0],x[1],x[2]);
          return geometry_error;
        }
        if(test.kind==PointClass::outside) continue;
        const auto j=std::size_t(it-points_.begin());
        const bool strict=test.kind==PointClass::inside;
        if(strict) ++inside[j];
        auto& best=hit[strict?j:n+j];
        best=std::min(best,ids_[p]);
      }
    }
    send.resize(std::max<std::size_t>(1,join.links.size()));
    recv.resize(send.size());
    for(std::size_t i=0;i<join.links.size();++i) send[i]=ids_[join.links[i].cell];
    return {};
  });
  if(!status) return status;
  const int n=int(points_.size());
  int limits[2]={n,-n};
  if(MPI_Allreduce(MPI_IN_PLACE,limits,2,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS) return comm_error;
  if(limits[0]!=-limits[1]) return geometry_error;
  if(MPI_Alltoallv(send.data(),join.counts.data(),join.offsets.data(),MPI_UINT64_T,
                   recv.data(),join.counts.data(),join.offsets.data(),MPI_UINT64_T,comm)!=MPI_SUCCESS ||
     MPI_Allreduce(MPI_IN_PLACE,&volume,1,MPI_DOUBLE,MPI_MIN,comm)!=MPI_SUCCESS ||
     MPI_Allreduce(MPI_IN_PLACE,hit.data(),2*n,MPI_UINT64_T,MPI_MIN,comm)!=MPI_SUCCESS ||
     MPI_Allreduce(MPI_IN_PLACE,inside.data(),n,MPI_INT,MPI_SUM,comm)!=MPI_SUCCESS)
    return comm_error;

  // Match the same peers and faces used by the gas, including wet-dry joins.
  status=output_collective_stage(comm,[&]() -> Status {
    for(std::size_t i=0;i<join.links.size();++i) {
      const auto& e=join.links[i];
      const int q=e.cell+g.step(e.side);
      if(g.site[q]!=Site::partition || bool(g.wet[q])!=(recv[i]!=missing) ||
         (g.wet[q] && cells_.owner(recv[i])!=e.peer)) return geometry_error;
      ids_[q]=recv[i];
    }
    for(int i=0;i<n;++i) {
      const auto pick=inside[i]?hit[i]:hit[n+i];
      if(inside[i]>1 || pick==missing) {
        const auto& x=points_[i].xyz;
        if(join.rank==0)
          std::fprintf(stderr,"SPRAY wet cell lookup failed interior=%d point=(%.17g,%.17g,%.17g)\n",
                       inside[i],x[0],x[1],x[2]);
        return geometry_error;
      }
      points_[i].id=pick;
    }
    return {};
  });
  if(status) {
    grid_=&g;
    wet_=&wet;
    length_=std::cbrt(volume);
  }
  return status;
}

Status BlockSites::locate(const Vector3& x,portable::Revision revision,
                          spray::detail::ParcelLocation& out) const noexcept {
  if(!grid_) return geometry_error;
  const auto it=std::lower_bound(points_.begin(),points_.end(),x,
                                 [](const Point& p,const Vector3& key){return p.xyz<key;});
  if(it==points_.end() || it->xyz!=x) return geometry_error;
  out={revision,it->id,cells_.owner(it->id)};
  return {};
}

bool BlockSites::contains(std::uint64_t id,const Vector3& x) const noexcept {
  if(!grid_) return false;
  const int p=cell(id);
  if(p<0) return false;
  const auto kind=locate_point(*grid_,p,{x[0],x[1],x[2]}).kind;
  return kind==PointClass::inside || kind==PointClass::boundary;
}

}  // namespace hundun::detail::metric
