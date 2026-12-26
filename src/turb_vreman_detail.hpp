// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "flow_grid_detail.hpp"
#include "flow_velocity_detail.hpp"
#include "pdf_shared_detail.hpp"
#include <type_traits>

namespace hundun::detail {

// The transport arrays have two ghost layers. A width-one exchange must
// leave the outer layer and the physical faces unchanged.
template<class View>
void exchange_inner(View& a, float* x) {
  a.exchange(x,1);
}

template<class View>
PredictorBoundary predictor_boundary(View& a) {
  return {{a.nx,a.ny,a.nz},{a.f("x"),a.f("y"),a.f("z")},a.i("imbflag"),
          {a.i("ibs"),a.i("ibn"),a.i("ibw"),a.i("ibe"),a.i("ibl"),a.i("ibr")},
          {a.f("fsth"),a.f("fnth"),a.f("fwst"),a.f("fest"),a.f("flft"),a.f("frht")},
          a.high("fsth")-a.low("fsth")+1};
}

// On the immersed branch the pressure jump operator replaces the entire
// preliminary scalar gradient, including the exchanged partition faces.
template<class View>
bool pressure_gradient(View& a) {
  if (a.has("ibm_sharp_wall_g1") && *a.i("ibm_sharp_wall_g1")) return false;
  const auto g = flow_grid(a);
  float* out[] = {a.f("dpdx"),a.f("dpdy"),a.f("dpdz")};
  const PdfLayout box{a.nx,a.ny,a.nz};
  for (int i : {-1,a.nx})
    for (int j : {-1,a.ny})
      for (int k : {-1,a.nz})
        for (auto* v : out) v[box.cell(i,j,k)] = 0.f;
  flow_each(a,[&](int p,const auto& mark,const auto&) {
    auto value = g.gradient(p,g.pressure,mark);
    for (int d=0; d<3; ++d) out[d][p] = value[d];
  });
  for (auto* v : out) exchange_inner(a,v);
  return true;
}

struct VremanStress {
  using Vector = CorrectionGrid::Vector;
  std::array<Vector,3> grad; // velocity component, then coordinate

  static VremanStress sample(const CorrectionGrid& g, int p, const float* u) {
    const auto i = g.tangent(p,g.stride[0]);
    const auto j = g.tangent(p,g.stride[1]);
    const auto k = g.tangent(p,g.stride[2]);
    const auto x = g.cross(j,k), y = g.cross(k,i), z = g.cross(i,j);
    const float det = i[0]*x[0]+j[0]*y[0]+k[0]*z[0];
    VremanStress s{};
    for (auto& row : s.grad) {
      const auto delta = [&](int h) { return .5f*(u[p+h]-u[p-h]); };
      const float di = delta(g.stride[0]), dj = delta(g.stride[1]), dk = delta(g.stride[2]);
      for (int d=0; d<3; ++d) row[d] = di*(x[d]/det)+dj*(y[d]/det)+dk*(z[d]/det);
      u += g.cells;
    }
    return s;
  }

  // Preserve the reference tensor contraction and the sequence of the
  // three principal minors. The directional gradients are not transposed.
  float viscosity(float cs, float rho, float width) const {
    auto norm = [](Vector x) { return MomentumState::dot(x,x); };
    const float alpha = norm(grad[0])+norm(grad[1])+norm(grad[2]);
    if (alpha==0.f) return 0.f;
    auto beta = [&](int i, int j) {
      return MomentumState::dot(grad[i],{grad[0][j],grad[1][j],grad[2][j]});
    };
    const float xx=beta(0,0), yy=beta(1,1), zz=beta(2,2);
    const float xy=beta(0,1), xz=beta(0,2), yz=beta(1,2);
    const float b = xx*yy-xy*xy+xx*zz-xz*xz+yy*zz-yz*yz;
    return cs*rho*(width*width)*std::sqrt(std::max(b/alpha,0.f));
  }

  float strain() const {
    auto sq = [](float x) { return x*x; };
    auto shear = [&](int i, int j) { return sq(.5f*(grad[i][j]+grad[j][i])); };
    return sq(grad[0][0])+sq(grad[1][1])+sq(grad[2][2])+
           2.f*(shear(0,1)+shear(0,2)+shear(1,2));
  }
};

bool lilly_stress(CoastBlock& a);

template<class View>
bool refresh_vreman(View& a) {
  if constexpr (std::is_same_v<View,CoastBlock>)
    if (a.shared && a.shared->dynamic_stress) return lilly_stress(a);
  const auto g = flow_grid(a);
  const auto bc = predictor_boundary(a);
  const auto* u = a.f("f");
  auto* mid = a.f("fbar");
  const auto* cs = a.f("cs");
  const auto* mu = a.f("visc");
  auto* eddy = a.f("gam_sgs");
  auto* q = a.f("q");
  auto* eps = a.f("eps");

  // Wall slopes are extrapolated from current velocities. Only the
  // midpoint ghosts are changed, then restored from the patch data.
  auto wall = [&](int mark) { return mark==-4 || mark==-40 || mark==-5 || mark==-50; };
  bc.faces([&](int,int,int p,int b,int mark) {
    if (!wall(mark)) return;
    const int s = p-b;
    const float ds = g.spacing(p,s);
    const float dh = g.spacing(b,s);
    for (int d=0; d<3; ++d) {
      const int cell = p+d*a.n;
      mid[cell-s] = u[cell]-(u[cell+s]-u[cell])/ds*dh;
    }
  });
  float peak = -std::numeric_limits<float>::max(), low = -peak;
  a.each([&](int p,int,int,int) {
    const auto stress = VremanStress::sample(g,p,mid);
    const float width = std::pow(std::abs(g.volume[p]),1.f/3.f);
    const float strain = stress.strain();
    const float mix=cs[p]*width;
    eddy[p] = a.smagorinsky ? g.density[p]*(mix*mix)*std::sqrt(2.f*strain)
                            : stress.viscosity(cs[p],g.density[p],width);
    q[p] = std::pow(2.f*eddy[p]/g.density[p]*width*strain,2.f/3.f);
    eps[p] = 2.f*(eddy[p]+mu[p])*strain;
    peak = std::max(peak,eddy[p]);
    low = std::min(low,eddy[p]);
  });
  for (auto* v : {eddy,q,eps}) exchange_inner(a,v);
  peak = a.maximum(peak);
  low = -a.maximum(-low);
  bc.faces([&](int f,int i,int,int b,int mark) {
    if (wall(mark))
      for (int d=0; d<3; ++d) mid[b+a.n*d] = bc.data[f][i*bc.fields+d];
  });
  return low>=0.f && std::isfinite(peak);
}

}  // namespace hundun::detail
