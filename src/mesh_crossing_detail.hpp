// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "mesh_locate_detail.hpp"

namespace hundun::detail::metric {

struct CellExit {
  bool valid{},hit{};
  int side{-1};          // Lowest numbered outgoing side at a tie.
  unsigned sides{};      // All simultaneous outgoing sides, bit 1u<<side.
  double fraction{1.};   // On the supplied straight segment, including 0 and 1.
  Real3 point{},normal{};  // Global position [m], unit exterior normal of side.
};

namespace crossing {

inline Real3 advance(Real3 a,double t,Real3 b) noexcept {
  return {a.x+t*b.x,a.y+t*b.y,a.z+t*b.z};
}

inline Real3 divide(Real3 a,double h) noexcept {
  return {a.x/h,a.y/h,a.z/h};
}

// The desired root has positive derivative. The rationalized form
// avoids cancellation as a tends to zero, including the planar limit.
inline bool positive_slope(double a,double b,double c,double& x) noexcept {
  const double disc=std::fma(-4.*a,c,b*b);
  if (!(disc>64.*inverse::kEpsilon*(b*b+std::abs(4.*a*c)))) return false;
  const double s=std::sqrt(disc);
  if (b>=0.) x=-2.*c/(b+s);
  else if (a!=0.) x=(s-b)/(2.*a);
  else return false;
  return std::isfinite(x);
}

struct Surface {
  Real3 r,a,b,c;  // Outward bilinear patch relative to the ray origin.

  Real3 normal(double u,double v) const noexcept {
    return cross(advance(a,v,c),advance(b,u,c));
  }

  // (r + u*a + v*b + u*v*c) = t*d. Eliminate v and u in turn.
  // At an intersection both derivatives are d dot (Xu cross Xv).
  // Thus the two outward roots belong to the same physical crossing.
  bool intersect(Real3 d,double tol,double& distance,Real3& n) const noexcept {
    const auto det=[&](Real3 x,Real3 y) {return dot(d,cross(x,y));};
    const double ab=det(a,b),rc=det(r,c);
    double u,v;
    if (!positive_slope(det(a,c),ab+rc,det(r,b),u) ||
        !positive_slope(det(c,b),ab-rc,det(a,r),v) ||
        u < -tol || u>1.+tol || v < -tol || v>1.+tol) return false;
    n=normal(u,v);
    const auto x=advance(advance(r,u,a),v,advance(b,u,c));
    distance=dot(x,d)/dot(d,d);
    return inverse::extent(advance(x,-distance,d))<=tol &&
           dot(n,d)>64.*inverse::kEpsilon*inverse::extent(n);
  }
};

inline bool belongs(const CellLocation& loc) noexcept {
  return loc.kind==PointClass::inside || loc.kind==PointClass::boundary;
}

}  // namespace crossing

// Geometry only. A tangent is not an outgoing crossing. A trajectory
// with no resolved exit and an exterior endpoint is invalid, never a stay.
// Retain ties for the caller to resolve using wet flags and connectivity.
[[nodiscard]] inline CellExit first_exit(const Block& grid,int p,Real3 from,Real3 to) noexcept {
  using namespace crossing;
  const auto start=locate_point(grid,p,from);
  const auto step=difference(to,from);
  if (!belongs(start) || !finite(step)) return {};
  const double length=inverse::extent(step);
  CellExit out{true,false,-1,0,1.,to,{}};
  if (length==0.) return out;
  const auto d=divide(step,length);
  const double t[]={start.natural.x,start.natural.y,start.natural.z};
  const int base=p-grid.index(1,1,1);
  double h=0.;
  for (int i=0;i<8;++i) {
    const auto x=grid.node[base+grid.index(i&1,(i>>1)&1,i>>2)];
    h=std::max(h,inverse::extent(difference(x,from)));
  }
  if (!(h>0.) || !std::isfinite(h)) return {};
  const double tol=inverse::kEpsilon*(128.+16.*inverse::extent(from)/h);

  for (int side=0;side<6;++side) {
    const auto quad=grid.quad(p,side);
    const auto a=divide(difference(quad[1],quad[0]),h);
    const auto b=divide(difference(quad[3],quad[0]),h);
    const auto c=difference(divide(difference(quad[2],quad[3]),h),a);
    const Surface face{divide(difference(quad[0],from),h),a,b,c};
    const unsigned bit=1u<<side;
    double distance=0.;
    Real3 n{};
    bool immediate=false;
    if (start.sides&bit) {
      const int i=(side/2+1)%3,j=(side/2+2)%3;
      n=side%2 ? face.normal(t[i],t[j]) : face.normal(t[j],t[i]);
      immediate=dot(n,d)>64.*inverse::kEpsilon*inverse::extent(n);
    }
    if (!immediate) {
      if (!face.intersect(d,tol,distance,n) || distance<0. ||
          (distance<=tol && (start.sides&bit)) || distance*h>length+tol*h) continue;
    }
    const double fraction=immediate ? 0. :
        (std::abs(distance*h-length)<=tol*h ? 1. : distance*h/length);
    if (out.hit && std::abs(fraction-out.fraction)*length<=tol*h) {
      out.sides|=bit;
      continue;
    }
    if (out.hit && fraction>out.fraction) continue;
    const double area=std::sqrt(dot(n,n));
    if (!(area>0.) || !std::isfinite(area)) return {};
    const auto contact=fraction==1. ? to : advance(from,fraction,step);
    out={true,true,side,bit,fraction,contact,divide(n,area)};
  }
  if (!out.hit && !belongs(locate_point(grid,p,to))) return {};
  return out;
}

}  // namespace hundun::detail::metric
