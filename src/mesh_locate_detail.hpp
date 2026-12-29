// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "mesh_hex_detail.hpp"

#include <algorithm>

namespace hundun::detail::metric {

struct CellBounds {
  std::array<double,3> lo, hi;
  CellBounds(const Block& g, int p) noexcept {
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
  bool contains(Real3 x) const noexcept {
    return lo[0]<=x.x && x.x<=hi[0] && covers({x.x,x.y,x.z});
  }
  bool covers(const std::array<double,3>& x) const noexcept {
    return lo[1]<=x[1] && x[1]<=hi[1] && lo[2]<=x[2] && x[2]<=hi[2];
  }
};

enum class PointClass { invalid, outside, boundary, inside };

struct CellLocation {
  PointClass kind{PointClass::invalid};
  Real3 natural{};  // Local i,j,k in [0,1] for points in the cell. Never clipped.
  double residual_m{std::numeric_limits<double>::infinity()};
  unsigned sides{};  // Boundary bits in Block::quad order. No owner tie-break.
};

namespace inverse {

constexpr double kEpsilon=std::numeric_limits<double>::epsilon();

inline double extent(Real3 v) noexcept {
  return std::max({std::abs(v.x),std::abs(v.y),std::abs(v.z)});
}

inline Real3 blend(Real3 a,Real3 b,double t) noexcept {
  return {a.x+t*(b.x-a.x),a.y+t*(b.y-a.y),a.z+t*(b.z-a.z)};
}

using Edges=std::array<Real3,4>;

inline Real3 patch(const Edges& e,double s,double t) noexcept {
  return blend(blend(e[0],e[1],s),blend(e[2],e[3],s),t);
}

struct Map {
  Edges lower,upper,di,dj,dk;

  explicit Map(const std::array<Real3,8>& v) noexcept {
    for (int a=0;a<4;++a) {
      const int j=4*(a/2)+a%2;
      lower[a]=v[a];
      upper[a]=v[4+a];
      di[a]=difference(v[2*a+1],v[2*a]);
      dj[a]=difference(v[j+2],v[j]);
      dk[a]=difference(v[4+a],v[a]);
    }
  }

  Real3 position(Real3 t) const noexcept {
    return blend(patch(lower,t.x,t.y),patch(upper,t.x,t.y),t.z);
  }

  // Each Jacobian column, also when averaged over any segment in the
  // cube, is a convex combination of its four edge vectors. Positive
  // mixed triples certify a one-to-one map. Reject uncertified cells
  // conservatively; a positive centre determinant alone is insufficient.
  bool regular() const noexcept {
    for (auto a:di) for (auto b:dj) {
      const auto ab=cross(a,b);
      const double floor=64.*kEpsilon*extent(a)*extent(b);
      for (auto c:dk) if (!(dot(ab,c)>floor*extent(c))) return false;
    }
    return true;
  }
};

inline CellLocation classify(Real3 t,Real3 tolerance,double error) noexcept {
  const double x[]={t.x,t.y,t.z},eps[]={tolerance.x,tolerance.y,tolerance.z};
  unsigned sides=0;
  for (int d=0;d<3;++d) {
    if (x[d]<-eps[d] || x[d]>1.+eps[d]) return {PointClass::outside,t,error,0};
    if (x[d]<=eps[d]) sides|=1u<<(2*d);
    if (x[d]>=1.-eps[d]) sides|=2u<<(2*d);
  }
  return {sides ? PointClass::boundary : PointClass::inside,t,error,sides};
}
}  // namespace inverse

// One owned candidate, independent of its wet flag, injection axis or
// partition. The caller supplies candidate cells and resolves shared hits.
// Invalid includes a singular/uncertified map or unsuccessful inversion.
[[nodiscard]] inline CellLocation locate_point(const Block& grid,int p,Real3 point) noexcept {
  using namespace inverse;
  if (!finite(point) || p<0 || std::size_t(p)>=grid.node.size()) return {};
  for (int d=0;d<3;++d) {
    const int i=(p/grid.stride[d])%(grid.n[d]+2);
    if (i<1 || i>grid.n[d]) return {};
  }
  const int base=p-grid.index(1,1,1);
  const auto origin=grid.node[base];
  std::array<Real3,8> v{};
  double h=0.;
  for (int a=0;a<8;++a) {
    v[a]=difference(grid.node[base+grid.index(a&1,(a>>1)&1,a>>2)],origin);
    if (!finite(v[a])) return {};
    h=std::max(h,extent(v[a]));
  }
  if (!(h>0.)) return {};
  const auto scale=[h](Real3 x){return Real3{x.x/h,x.y/h,x.z/h};};
  for (auto& x:v) x=scale(x);
  const auto target=scale(difference(point,origin));
  const Map map(v);
  if (!finite(target) || !map.regular()) return {};

  // Bound physical roundoff componentwise, then map it to each logical
  // direction. A decimal tolerance for a nozzle is not a cell tolerance.
  const Real3 noise{1.+std::abs(origin.x)/h,1.+std::abs(origin.y)/h,1.+std::abs(origin.z)/h};
  Real3 t{.5,.5,.5};
  for (int iter=0;iter<24;++iter) {
    const auto r=difference(target,map.position(t));
    const auto i=patch(map.di,t.y,t.z),j=patch(map.dj,t.x,t.z),k=patch(map.dk,t.x,t.y);
    const auto a=cross(j,k),b=cross(k,i),c=cross(i,j);
    const double det=dot(i,a);
    if (!(det>0.) || !std::isfinite(det) || !finite(r)) return {};
    const Real3 step{dot(a,r)/det,dot(b,r)/det,dot(c,r)/det};
    auto tol=[&](Real3 row) {
      const Real3 size{std::abs(row.x),std::abs(row.y),std::abs(row.z)};
      return 16.*kEpsilon*(1.+dot(size,noise)/det);
    };
    const Real3 eps{tol(a),tol(b),tol(c)};
    if (!finite(step) || !finite(eps) || extent(eps)>=.5) return {};
    const double err=dot(r,r);
    if (extent(r)<=32.*kEpsilon && std::abs(step.x)<=eps.x &&
        std::abs(step.y)<=eps.y && std::abs(step.z)<=eps.z)
      return classify(t,eps,h*std::sqrt(err));
    // Backtrack on physical error. A step outside the cube is allowed:
    // projecting onto a face can turn a genuine outside point into a hit.
    bool improved=false;
    for (double w=1.;w>=1./1024.;w*=.5) {
      const Real3 next{t.x+w*step.x,t.y+w*step.y,t.z+w*step.z};
      const auto residual=difference(target,map.position(next));
      if (dot(residual,residual)<err) {t=next;improved=true;break;}
    }
    if (!improved) return {};
  }
  return {};
}

}  // namespace hundun::detail::metric
