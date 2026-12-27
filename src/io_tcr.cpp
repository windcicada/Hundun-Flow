// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#ifdef HUNDUN_COAST_RUNTIME
#include "io_coast_detail.hpp"
#include "io_coast_mesh_detail.hpp"
#include "chem_coast_detail.hpp"
#include "pdf_tcr_detail.hpp"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>

namespace hundun::detail {
namespace {
using Path=std::filesystem::path;

Path archive(const CoastBlock& a,const Path& root) {
  auto suffix=a.suffix();
  return root/("restart_tcr_thesis"+suffix.substr(0,suffix.size()-4));
}

void check(bool okay,const char* field) {
  if (!okay) throw std::runtime_error(std::string("TCR restart mismatch: ")+field);
}

// Fortran stream records have no padding and LOGICAL uses four bytes.
// Keep the geometry, species and progress reference tied to the partition.
std::string prefix(const CoastBlock& a,int step) {
  const int lo=-a.sy-a.sz;
  const int stamp[]={step,lo,lo+a.n-1,JlSpecies::count,JlSpecies::fields,
                     a.nx+1,a.ny+1,a.nz+1};
  std::string bytes="TCR_SCHEME_D_V1";
  bytes.resize(32,' ');
  bytes.append(reinterpret_cast<const char*>(stamp),sizeof(stamp));
  bytes+=std::string("jl4")+std::string(29,' ');
  for (auto name:JlSpecies::names) {
    auto s=std::string(name);
    s.resize(12,' ');
    bytes+=s;
  }
  return bytes;
}

std::array<double,35> reference_map(const double* wm) {
  std::array<double,35> map{};
  const double mass=wm[0]+2*wm[1]+7.52*wm[6];
  const double u[]={wm[0],2*wm[1],0,0,0,0,7.52*wm[6]};
  const double b[]={0,0,wm[2],0,2*wm[4],0,7.52*wm[6]};
  const double carbon[]={1,0,wm[0]/wm[2],wm[0]/wm[3],0,0,0};
  const double scale=carbon[2]*(wm[2]/mass);
  for (int j=0;j<7;++j) {
    map[j]=wm[j];
    map[7+j]=u[j]/mass;
    map[14+j]=b[j]/mass;
    map[21+j]=j==2 || j==3 ? carbon[j]/scale : 0.;
    map[28+j]=carbon[j];
  }
  return map;
}

void check_map(const double* m,const double* wm) {
  const auto ref=reference_map(wm);
  for (int j=0;j<7;++j) check(ref[j]==m[j],"molecular weights");
  for (int j=7;j<35;++j) check(std::abs(ref[j]-m[j])<1.e-14,"progress reference");
}

void check_root(const double* h,int branch) {
  const double s=h[0],eta=h[1],r=h[2];
  if (!branch) {
    check(s==0 && eta==0 && r==0,"inactive history");
    return;
  }
  check(eta>0 && eta<=1 && r>=0 && std::isfinite(r) && std::isfinite(s) &&
        branch==(std::signbit(s) ? -1 : 1),"signed root");
  const double d=1-4*eta*(1-eta)*r;
  const double k=eta<1 ? (1+s)/(2*(1-eta)) : r;
  constexpr double eps=std::numeric_limits<float>::epsilon();
  check(k>=0 && k<=1+8*eps && std::abs(s*s-d)<=32*eps*std::max(1.,std::abs(d)),
        "root residual");
}

constexpr int stride=7*sizeof(double)+5*sizeof(int);
std::string encode(CoastBlock& a,int step) {
  auto bytes=prefix(a,step);
  bytes.append(reinterpret_cast<const char*>(a.d("tcr_map")),35*sizeof(double));
  for (auto key:{"x","y","z"})
    bytes.append(reinterpret_cast<const char*>(a.f(key)),a.n*sizeof(float));
  const auto* h=a.d("tcr_history");
  const auto* branch=a.i("tcr_branch");
  bytes.reserve(bytes.size()+std::size_t(a.n)*stride);
  for (int p=0;p<a.n;++p) {
    const int live=branch[p]!=0;
    const int code[]={branch[p],0,0,live,live};
    check_root(h+3*p,branch[p]);
    bytes.append(reinterpret_cast<const char*>(h+3*p),3*sizeof(double));
    bytes.append(4*sizeof(double),'\0');
    bytes.append(reinterpret_cast<const char*>(code),sizeof(code));
  }
  return bytes;
}
} // namespace

void prepare_tcr(CoastBlock& a,const CoastMesh& mesh) {
  auto* weight=a.arrays["tcr_weight"].allocate<double>(6*a.n);
  auto* color=a.arrays["tcr_color"].allocate<int>(a.n);
  a.arrays["tcr_wire"].allocate<float>(8*a.n);
  a.arrays["tcr_frequency"].allocate<double>(a.n);
  for (auto key:{"tcr_kappa","tcr_eta","tcr_status"})
    a.arrays[key].allocate<float>(a.n);
  const double scale=*a.d("tcr_scale");
  const auto* flag=a.i("imbflag");
  const float* coord[]={a.f("x"),a.f("y"),a.f("z")};
  a.each([&](int p,int x,int y,int z) {
    if (flag[p]!=1) return;
    const int g[]={x+mesh.first[0],y+mesh.first[1],z+mesh.first[2]};
    color[p]=(g[0]+g[1]+g[2]+3)%2;
    double width[3];
    for (int d=0;d<3;++d) {
      const auto& axis=mesh.axes[d];
      width[d]=axis[g[d]+1]-axis[g[d]];
      if (std::abs(.5*(axis[g[d]+1]+axis[g[d]])-coord[d][p])>2.e-7)
        throw std::runtime_error("TCR requires aligned Cartesian cell centers");
    }
    for (int i=0;i<6;++i) {
      const int d=i/2,j=g[d]+(i%2 ? 1 : -1);
      if (j<0 || j>=mesh.global[d]) continue;
      const auto& axis=mesh.axes[d];
      const double area=width[(d+1)%3]*width[(d+2)%3];
      const double distance=std::abs(.5*(axis[g[d]+1]+axis[g[d]])-.5*(axis[j+1]+axis[j]));
      weight[6*p+i]=area/distance/scale;
    }
  });
}

void start_tcr(CoastBlock& a) {
  const auto ref=reference_map(a.d("wm"));
  std::copy(ref.begin(),ref.end(),a.arrays["tcr_map"].allocate<double>(ref.size()));
  a.arrays["tcr_history"].allocate<double>(3*a.n);
  a.arrays["tcr_branch"].allocate<int>(a.n);
  for (auto key:{"tcr_map","tcr_history","tcr_branch"}) a.saved.emplace_back(key);
}

void init_tcr(CoastBlock& a,const Path& root,int step,bool resume) {
  if (resume) {
    check_map(a.arrays.at("tcr_map").get<double>(35),a.d("wm"));
    const auto* h=a.arrays.at("tcr_history").get<double>(3*a.n);
    const auto* branch=a.arrays.at("tcr_branch").get<int>(a.n);
    for (int p=0;p<a.n;++p) check_root(h+3*p,branch[p]);
    return;
  }
  const auto path=archive(a,root);
  auto head=prefix(a,step);
  const auto bytes=head.size()+35*sizeof(double)+(stride+3*sizeof(float))*a.n;
  check(std::filesystem::file_size(path)==bytes,"partition size");
  std::string raw(bytes,'\0');
  std::ifstream in(path,std::ios::binary);
  check(bool(in.read(raw.data(),bytes)) && raw.compare(0,head.size(),head)==0,"clock or layout");
  auto* map=a.arrays["tcr_map"].allocate<double>(35);
  std::memcpy(map,raw.data()+head.size(),35*sizeof(double));
  check_map(map,a.d("wm"));
  const auto* record=raw.data()+bytes-std::size_t(a.n)*stride;
  auto* h=a.arrays["tcr_history"].allocate<double>(3*a.n);
  auto* branch=a.arrays["tcr_branch"].allocate<int>(a.n);
  for (int p=0;p<a.n;++p,record+=stride) {
    std::memcpy(h+3*p,record,3*sizeof(double));
    std::memcpy(branch+p,record+7*sizeof(double),sizeof(int));
  }
  // This readback checks all coordinates, unused history slots and flags.
  check(encode(a,step)==raw,"geometry or unsupported history data");
  for (auto key:{"tcr_map","tcr_history","tcr_branch"}) a.saved.emplace_back(key);
}

void write_tcr_history(CoastBlock& a,const Path& root,int step) {
  const auto bytes=encode(a,step);
  std::ofstream out(archive(a,root),std::ios::binary);
  out.write(bytes.data(),bytes.size());
  out.close();
  check(bool(out),"write");
}
} // namespace hundun::detail
#endif
