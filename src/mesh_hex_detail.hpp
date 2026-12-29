// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "mesh_metric_detail.hpp"

#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace hundun::detail::metric {

using Shape = std::array<int,3>;
using Quad = std::array<Real3,4>;

inline Real3 midpoint(const Quad& v) noexcept {
  return {.25*((v[0].x+v[2].x)+(v[1].x+v[3].x)),
          .25*((v[0].y+v[2].y)+(v[1].y+v[3].y)),
          .25*((v[0].z+v[2].z)+(v[1].z+v[3].z))};
}

struct Cell {
  Real3 centre{};                    // trilinear midpoint [m]
  double volume{}, closure{};        // signed integral [m^3], |sum S| / sum |S|
};

// Logical cells 1..n, one ghost plane, upper corner node at the cell
// index. Physical coordinates [m] and vectors stay in the global frame.
// A neighbouring fluid cell (including a remote one) has wet=1. Outer
// tags live on the adjacent ghost cell, independently of wet/dry status.
enum class Site : std::uint8_t { local, partition, exterior };

// An internal label belongs to an oriented wet face. A dry cell can
// face distinct streams or a solid wall on its other sides.
struct FaceMarker {
  int cell, side, marker;
};

struct Block {
  Shape n{}, stride{};
  std::vector<Real3> node, centre;
  std::vector<double> volume;
  std::vector<std::uint8_t> wet;
  std::vector<int> tag;
  std::vector<Site> site;
  std::vector<FaceMarker> internal;

  explicit Block(Shape size) : n(size) {
    int count=1;
    for (int d=0;d<3;++d) {
      if (n[d]<1 || n[d]>std::numeric_limits<int>::max()/count-2)
        throw std::invalid_argument("invalid hexahedral block extent");
      stride[d]=count;
      count*=n[d]+2;
    }
    node.resize(count);
    centre.resize(count);
    volume.resize(count);
    wet.resize(count);
    tag.resize(count);
    site.resize(count);
  }
  int index(int i,int j,int k) const noexcept { return i+j*stride[1]+k*stride[2]; }
  int step(int side) const noexcept { return (side%2 ? 1 : -1)*stride[side/2]; }
  template<class F> void each(F visit) const {
    for (int k=1;k<=n[2];++k)
      for (int j=1;j<=n[1];++j)
        for (int i=1;i<=n[0];++i)
          visit(index(i,j,k),i,j,k);
  }
  // Sides -i,+i,-j,+j,-k,+k. Swap the winding, not the area sign alone.
  Quad quad(int p,int side) const noexcept {
    const int d=side/2;
    const int a=stride[(d+1)%3], b=stride[(d+2)%3];
    if (side%2) return {node[p-a-b],node[p-b],node[p],node[p-a]};
    p-=stride[d];
    return {node[p-a-b],node[p-a],node[p],node[p-b]};
  }
  [[nodiscard]] bool face(int p,int side,Face& f) const noexcept {
    const int q=p+step(side);
    const auto v=quad(p,side);
    // At a wall or external boundary use a one-sided difference from
    // centre to face. Never use a dry cell's arbitrary centre or state.
    return build_face(v,centre[p],wet[q] ? centre[q] : midpoint(v),f);
  }
  [[nodiscard]] bool cell(int p,Cell& out) const noexcept {
    const Real3 a=midpoint(quad(p,0)), b=midpoint(quad(p,1));
    const Real3 c{.5*(a.x+b.x),.5*(a.y+b.y),.5*(a.z+b.z)};
    Real3 sum{};
    double area=0., triple=0.;
    for (int s=0;s<6;++s) {
      const auto v=quad(p,s);
      Face f;
      if (!build_face(v,c,midpoint(v),f)) return false;
      const auto nrm=f.area;
      area+=std::sqrt(dot(nrm,nrm));
      sum.x+=nrm.x;
      sum.y+=nrm.y;
      sum.z+=nrm.z;
      // On a bilinear patch, integral (x-c).dS equals (midpoint-c).S.
      // Subtract c first to avoid cancellation far from the origin.
      triple+=dot(difference(f.centre,c),nrm);
    }
    const double r=std::sqrt(dot(sum,sum))/area;
    if (!(triple>0.) || !std::isfinite(triple) || !std::isfinite(r)) return false;
    out={c,triple/3.,r};
    return true;
  }
};

}  // namespace hundun::detail::metric
