// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12
#ifdef HUNDUN_COAST_RUNTIME
#include "app_archive_detail.hpp"
#include "io_coast_mesh_detail.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <map>
#include <stdexcept>

namespace hundun::detail {
namespace {

using Vector = std::array<double,3>;

// Vertex p bounds the high side of cell p. The two opposite-edge
// averages give the oriented area of the actual quadrilateral, including
// on a curvilinear partition. Never infer it from a selector surface.
CoastPorts::Face geometry(const std::array<const float*,3>& vertices,
                           const std::array<const float*,3>& coordinates,
                           const int* stride,int side,int owner,int group) {
  const int d=side/2, j=stride[(d+1)%3], k=stride[(d+2)%3];
  const int high=owner+(side%2)*stride[d], low=high-stride[d];
  Vector center{}, u{}, v{};
  for(int t=0;t<3;++t) {
    const auto* a=vertices[t]+low;
    const double x=a[0], b=a[-j], c=a[-k], q=a[-j-k];
    center[t]=.25*(x+b+c+q);
    u[t]=.5*((x-b)+(c-q));
    v[t]=.5*((x-c)+(b-q));
  }
  Vector n{u[1]*v[2]-v[1]*u[2],u[2]*v[0]-v[2]*u[0],u[0]*v[1]-v[0]*u[1]};
  const double area=std::hypot(n[0],n[1],n[2]);
  double dot=0.;
  for(int t=0;t<3;++t) dot+=n[t]*(center[t]-coordinates[t][owner]);
  if(!(area>0.) || !std::isfinite(area) || !std::isfinite(dot) || dot==0.)
    throw std::runtime_error("invalid port quadrilateral");
  for(double& value:n) value/=std::copysign(area,dot);
  return {side,owner,high,group,center,n,area};
}

}  // namespace

void CoastPorts::bind(CoastBlock& a,const CoastMesh* mesh) {
  if(!enabled) return;
  const auto bc=predictor_boundary(a);
  const int stride[]{1,a.sy,a.sz};
  const std::array<const float*,3> vertex{a.f("xv"),a.f("yv"),a.f("zv")};
  std::map<std::array<int,4>,int> codes;
  const auto record=[&](int side,int marker,int label,int p,bool immersed) {
    const auto inserted=codes.emplace(std::array<int,4>{side,marker,label,immersed},int(groups.size()));
    if(inserted.second) groups.push_back({side,marker,label,immersed});
    faces.push_back(geometry(vertex,bc.coordinate,stride,side,p,inserted.first->second));
  };
  bc.faces([&](int side,int i,int p,int,int marker) {
    if(bc.fluid[p]!=1 || marker==-100) return;
    const int label=mesh && !mesh->cad[side].empty() ? mesh->cad[side].at(i) : 0;
    record(side,marker,label,p,false);
  });
  if(mesh) {
    const int* inlet=a.i("inlet");
    // The signed planar feed in this archive format supplies the lower
    // j face. Each adjacent solid is excluded from both marker and flux.
    a.each([&](int p,int,int,int) {
      if(inlet[p] && bc.fluid[p]==1 && !bc.fluid[p-a.sy])
        record(2,-1,mesh->patch.at(p),p,true);
    });
  }
}

bool CoastPorts::write(CoastBlock& a,const CaseConfig& c,const std::filesystem::path& root,
                       bool layout) const {
  if(!enabled) return true;
  bool ok=true;
  try {
    if(!faces.empty()) {
      const auto suffix=std::to_string(a.rank)+".csv";
      std::ofstream file;
      file.exceptions(std::ios::failbit|std::ios::badbit);
      file.open(root/((layout?"faces_":"flows_")+suffix),
                layout ? std::ios::out : std::ios::app | std::ios::ate);
      file<<std::setprecision(17);
      if(layout) {
        file<<"rank,i,j,k,direction,marker,label,immersed,x_m,y_m,z_m,nx,ny,nz,area_m2\n";
        for(const auto& f:faces) {
          const auto& g=groups[f.group];
          file<<a.rank<<','<<f.owner%a.sy-2<<','<<(f.owner%a.sz)/a.sy-2<<','<<f.owner/a.sz-2
              <<','<<g.side<<','<<g.marker<<','<<g.label<<','<<int(g.immersed);
          for(const auto v:f.center) file<<','<<v;
          for(const auto v:f.normal) file<<','<<v;
          file<<','<<f.area<<'\n';
        }
      } else {
        if(file.tellp()==std::streampos(0))
          file<<"step,time_s,dt_s,rank,direction,marker,label,immersed,area_m2,in_kg_s,out_kg_s,in_m2,out_m2,p_gauge_Pa,T_K\n";
        const float* flux[]{a.f("gi"),a.f("gj"),a.f("gk")};
        const auto* p=a.f("p");
        const auto* t=a.f("temp");
        struct Row { double area{},in{},out{},in_area{},out_area{},pressure{},temperature{}; };
        std::vector<Row> sums(groups.size());
        for(const auto& f:faces) {
          auto& row=sums[f.group];
          const double rate=(f.side%2 ? -1. : 1.)*flux[f.side/2][f.edge];
          row.area+=f.area;
          if(rate>0.) { row.in+=rate; row.in_area+=f.area; }
          if(rate<0.) { row.out-=rate; row.out_area+=f.area; }
          row.pressure+=p[f.owner]*f.area;
          row.temperature+=t[f.owner]*f.area;
          ok&=std::isfinite(rate+row.pressure+row.temperature);
        }
        for(std::size_t i=0;i<groups.size();++i) {
          const auto& g=groups[i]; const auto& r=sums[i];
          file<<c.step<<','<<c.time<<','<<a.dt<<','<<a.rank<<','<<g.side<<','<<g.marker
              <<','<<g.label<<','<<int(g.immersed)<<','<<r.area<<','<<r.in<<','<<r.out
              <<','<<r.in_area<<','<<r.out_area<<','<<r.pressure/r.area<<','<<r.temperature/r.area<<'\n';
        }
      }
      file.close();
    }
  } catch(const std::exception& error) {
    std::fprintf(stderr,"physical boundary record rank=%d: %s\n",a.rank,error.what());
    ok=false;
  }
  return a.minimum(ok ? 1.f : 0.f)>0.f;
}
}  // namespace hundun::detail
#endif
