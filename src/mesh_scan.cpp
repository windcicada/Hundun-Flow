// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "io_coast_grid_detail.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <stdexcept>

namespace hundun::detail {
namespace {
using Point=std::array<float,3>;
struct Facet {
  Point a,u,v,lo,hi;
  float nz;
};

Point minus(Point a,Point b) { return {a[0]-b[0],a[1]-b[1],a[2]-b[2]}; }

// A positive z ray starting in the z=0 plane, including intersections
// behind the origin. Preserve binary32 barycentric edge decisions.
void intersect(const Facet& f,float x,float y,std::vector<std::pair<float,int>>& hits) {
  if (x<f.lo[0] || x>f.hi[0] || y<f.lo[1] || y>f.hi[1]) return;
  const auto& u=f.u;
  const auto& v=f.v;
  const float det=-v[1]*u[0]+v[0]*u[1];
  if (std::abs(det)<1.e-12f) return;
  const auto s=minus({x,y,0},f.a);
  const float scale=1.f/det;
  const float b=scale*(-v[1]*s[0]+v[0]*s[1]);
  const float w=s[0]*u[1]-s[1]*u[0], c=scale*w;
  if (b<0 || c<0 || 1.f-b-c<0) return;
  const float z=scale*((s[1]*u[2]-s[2]*u[1])*v[0]+(s[2]*u[0]-s[0]*u[2])*v[1]+w*v[2]);
  hits.emplace_back(z,f.nz>0 ? 1 : -1);
}
}  // namespace

void scan_coast_z(const std::filesystem::path& file,const CoastGrid& grid,
                  const std::array<float*,3>& center,int* flag) {
  std::ifstream in(file,std::ios::binary);
  std::uint32_t count=0;
  in.seekg(80);
  if (!in.read(reinterpret_cast<char*>(&count),4) || !count ||
      std::filesystem::file_size(file)!=84+50ULL*count)
    throw std::runtime_error("expected binary STL with millimetre coordinates");
  const auto n=grid.owned;
  // Bin rays by transverse position. A ray is cast only once per (i,j)
  // column, including the external boundary at either end of the column.
  using Column=std::pair<float,int>;
  std::vector<Column> columns;
  std::vector<std::vector<std::pair<float,int>>> hits(grid.sz());
  for (int j=1;j<=n[1]+2;++j)
    for (int i=1;i<=n[0]+2;++i) {
      const int p=grid.offset(i,j,1);
      columns.emplace_back(1000.f*center[0][p],p);
    }
  std::sort(columns.begin(),columns.end());
  for (unsigned t=0;t<count;++t) {
    Point xyz[4];
    if (!in.read(reinterpret_cast<char*>(xyz),48) || !in.ignore(2))
      throw std::runtime_error("truncated surface");
    if (!xyz[0][2]) continue;
    Facet f{xyz[1],minus(xyz[2],xyz[1]),minus(xyz[3],xyz[1]),{},{},xyz[0][2]};
    for (int d:{0,1}) {
      f.lo[d]=std::min({xyz[1][d],xyz[2][d],xyz[3][d]});
      f.hi[d]=std::max({xyz[1][d],xyz[2][d],xyz[3][d]});
    }
    if (f.hi[0]<columns.front().first || f.lo[0]>columns.back().first) continue;
    auto it=std::lower_bound(columns.begin(),columns.end(),Column{f.lo[0],0});
    for (;it!=columns.end() && it->first<=f.hi[0];++it)
      intersect(f,it->first,1000.f*center[1][it->second],hits[it->second-grid.sz()]);
  }
  for (auto [x,p]:columns) {
    auto& h=hits[p-grid.sz()];
    std::sort(h.begin(),h.end());
    h.erase(std::unique(h.begin(),h.end()),h.end());
    for (int k=1;k<=n[2]+2;++k,p+=grid.sz()) {
      const float z=1000.f*center[2][p];
      flag[p]=0;
      for (std::size_t i=1;i<h.size();i+=2)
        if (z>=h[i-1].first && z<=h[i].first) { flag[p]=1; break; }
    }
  }
}
}  // namespace hundun::detail
