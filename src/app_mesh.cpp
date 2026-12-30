// SPDX-License-Identifier: Apache-2.0
#include "app_driver_detail.hpp"
#include "io_mesh_blocks_detail.hpp"

#include <algorithm>
#include <iomanip>
#include <iostream>

namespace hundun::detail {
namespace {
using namespace metric;

enum Sum { cells, wet, volume, original, absolute, negative, inner, walls, outside,
           joined, connected, mixed, inlet, wet_inlet, two_inlet, outlet, wet_outlet,
           inlet_area, outlet_area, wall_area, labels, label_area, sx,sy,sz, sums };
enum Max { closure, deviation, skew, correction, error, bad_geometry, maxima };

void inventory(const Mesh& m,double* sum,double* peak) {
  const auto& b=m.grid;
  peak[closure]=m.max_closure;
  for (const auto& e:m.join.links) {
    const bool l=b.wet[e.cell],r=b.wet[e.cell+b.step(e.side)];
    if (m.join.rank<e.peer) {
      ++sum[joined];
      sum[connected]+=l && r;
      sum[mixed]+=l!=r;
    }
  }
  for (std::size_t q=0;q<b.site.size();++q) if (b.site[q]==Site::exterior) {
    sum[inlet]+=b.tag[q]==-1;
    sum[outlet]+=b.tag[q]==-2;
  }
  for (const auto& item:b.internal) {
    Face f;
    if (!b.face(item.cell,item.side,f)) { peak[bad_geometry]=1; continue; }
    ++sum[labels];
    sum[label_area]+=std::sqrt(dot(f.area,f.area));
  }
  b.each([&](int p,int,int,int) {
    ++sum[cells];
    if (!b.wet[p]) return;
    ++sum[wet];
    const double v=b.volume[p],j=m.jacobian[p],gap=std::abs(v-j);
    sum[volume]+=v;
    sum[original]+=j;
    sum[absolute]+=gap;
    sum[negative]+=j<0;
    peak[deviation]=std::max(peak[deviation],gap/v);
    for (int side=0;side<6;++side) {
      const int q=p+b.step(side);
      Face f;
      if (!b.face(p,side,f)) { peak[bad_geometry]=1; continue; }
      const auto s=f.area;
      const auto d=difference(b.wet[q] ? b.centre[q] : f.centre,b.centre[p]);
      const double a=std::sqrt(dot(s,s));
      const double c=std::sqrt(dot(f.remainder,f.remainder))/a;
      peak[correction]=std::max(peak[correction],c);
      peak[error]=std::max({peak[error],
          std::abs(gradient_flux(f,d.x,{1,0,0})-s.x)/a,
          std::abs(gradient_flux(f,d.y,{0,1,0})-s.y)/a,
          std::abs(gradient_flux(f,d.z,{0,0,1})-s.z)/a});
      if (b.wet[q]) {
        peak[skew]=std::max(peak[skew],c);
        if (b.site[q]==Site::local && side%2) ++sum[inner];
        continue;
      }
      sum[sx]+=s.x; sum[sy]+=s.y; sum[sz]+=s.z;
      if (b.site[q]!=Site::exterior) { ++sum[walls]; sum[wall_area]+=a; continue; }
      ++sum[outside];
      if (b.tag[q]==-1) {
        ++sum[wet_inlet];
        if (b.wet[p-b.step(side)]) { ++sum[two_inlet]; sum[inlet_area]+=a; }
      }
      if (b.tag[q]==-2) { ++sum[wet_outlet]; sum[outlet_area]+=a; }
    }
  });
}
}  // namespace

int mesh_info(MPI_Comm comm,const char* path,const char* surface,const char* masks,
              const char* internal) {
  int rank{},size{};
  MPI_Comm_rank(comm,&rank);
  MPI_Comm_size(comm,&size);
  try {
    const auto mesh=metric::read_blocks(comm,path,surface,masks,internal);
    double s[sums]{},p[maxima]{};
    inventory(mesh,s,p);
    MPI_Allreduce(MPI_IN_PLACE,s,sums,MPI_DOUBLE,MPI_SUM,comm);
    MPI_Allreduce(MPI_IN_PLACE,p,maxima,MPI_DOUBLE,MPI_MAX,comm);
    const double pairs=s[inner]+s[connected];
    if (!s[wet] || p[bad_geometry] || 2*pairs+s[outside]+s[walls]!=6*s[wet])
      throw std::runtime_error("no active cells or inconsistent wet face geometry");
    if (!rank) std::cout<<std::setprecision(17)
      <<"MESH blocks="<<size<<" cells="<<s[cells]<<" fluid="<<s[wet]
      <<" mask="<<(*surface ? "stl-z-mm" : *masks ? "cell-masks" : "all-fluid")<<'\n'
      <<"VOLUME integrated_m3="<<s[volume]<<" native_m3="<<s[original]
      <<" absolute_gap_m3="<<s[absolute]<<" max_relative="<<p[deviation]
      <<" negative_native="<<s[negative]<<'\n'
      <<"PARTITION faces="<<s[joined]<<" fluid_pairs="<<s[connected]
      <<" mixed="<<s[mixed]<<" solid_pairs="<<s[joined]-s[connected]-s[mixed]<<'\n'
      <<"FACES fluid_pairs="<<pairs<<" fluid_solid="<<s[walls]
      <<" exterior_wet="<<s[outside]<<" fluid_solid_m2="<<s[wall_area]<<'\n'
      <<"CLOSURE max_relative="<<p[closure]<<" exterior_sum_m2="
      <<s[sx]<<','<<s[sy]<<','<<s[sz]<<" affine_relative="<<p[error]<<'\n'
      <<"METRIC max_tan="<<p[correction]<<" max_internal_deg="
      <<std::atan(p[skew])*180/std::acos(-1.)<<'\n'
      <<"MARKER raw_minus1="<<s[inlet]<<" wet_minus1="<<s[wet_inlet]
      <<" two_layers="<<s[two_inlet]<<" two_layers_m2="<<s[inlet_area]
      <<" raw_minus2="<<s[outlet]<<" wet_minus2="<<s[wet_outlet]
      <<" wet_minus2_m2="<<s[outlet_area]<<'\n';
    if (!rank && *internal)
      std::cout<<"INTERNAL marked="<<s[labels]<<" area_m2="<<s[label_area]<<'\n';
    return 0;
  } catch (const std::exception& e) {
    if (!rank || std::string_view(e.what()).find("another rank")==std::string_view::npos)
      std::cerr<<"mesh-info rank "<<rank<<": "<<e.what()<<'\n';
    return 2;
  }
}

}  // namespace hundun::detail
