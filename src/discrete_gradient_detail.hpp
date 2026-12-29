// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "discrete_faces_detail.hpp"

namespace hundun::detail::metric {

// A normal sample specifies d(phi)/dn, positive out of the fluid.
// Otherwise value is phi at the bilinear face midpoint.
struct Sample {
  bool normal{};
  double value{};
};

// Wet neighbours can all lie on one side of a boundary cell. Bounding
// just their face values does not preserve a nonnegative cell average.
struct VertexLoss {
  std::array<Real3,8> offsets{};

  VertexLoss(const Block& b,int p) noexcept {
    for(int side=0;side<2;++side) {
      const auto v=b.quad(p,side);
      for(int j=0;j<4;++j) offsets[4*side+j]=difference(b.centre[p],v[j]);
    }
  }

  double factor(double value,Real3 slope) const noexcept {
    double loss{};
    for(auto d:offsets) loss=std::max(loss,dot(slope,d));
    return loss>value ? value/loss : 1.;
  }
};

struct Fit {
  Real3 x{},y{},z{},rhs{};

  void add(Real3 d,double jump) noexcept {
    const double inv=1./dot(d,d);
    auto row=[&](Real3& r,double u) {
      r.x+=u*d.x; r.y+=u*d.y; r.z+=u*d.z;
    };
    row(x,d.x*inv);
    row(y,d.y*inv);
    row(z,d.z*inv);
    row(rhs,jump*inv);
  }
  bool solve(Real3& g) const noexcept {
    const auto a=cross(y,z),b=cross(z,x),c=cross(x,y);
    const double det=dot(x,a);
    // The six normalized observation directions have unit length.
    if (!(det>256*std::numeric_limits<double>::epsilon())) return false;
    g={dot(a,rhs)/det,dot(b,rhs)/det,dot(c,rhs)/det};
    return finite(g);
  }
};

// Rows of the local least-squares operator in physical coordinates.
// Geometry is static. All transported components share these six weights.
// A boundary datum is a jump over the projected centre-to-face distance
// (a prescribed normal derivative times this distance), never a dry value.
struct Stencil {
  std::array<Real3,6> row{};

  bool build(const Block& b,int p) noexcept {
    Fit fit;
    for (int side=0;side<6;++side) {
      const int q=p+b.step(side);
      auto& d=row[side];
      if (b.wet[q]) d=difference(b.centre[q],b.centre[p]);
      else {
        Face f;
        if (!b.face(p,side,f)) return false;
        const double h=1./f.coefficient;
        d={h*f.area.x,h*f.area.y,h*f.area.z};
      }
      fit.add(d,0.);
    }
    const auto x=cross(fit.y,fit.z),y=cross(fit.z,fit.x),z=cross(fit.x,fit.y);
    const double det=dot(fit.x,x);
    if (!(det>256*std::numeric_limits<double>::epsilon())) return false;
    for (auto& d:row) {
      const double r=1./(dot(d,d)*det);
      d={r*dot(x,d),r*dot(y,d),r*dot(z,d)};
      if (!finite(d)) return false;
    }
    return true;
  }
};

// Scalar values in the one-layer face halo must already be current.
// Fit in physical space. The centre of a solid never acts as a sample.
template<class Boundary>
[[nodiscard]] bool reconstruct(const Block& b,int p,const double* phi,Boundary boundary,
                               Real3& g) {
  Fit fit;
  for (int side=0;side<6;++side) {
    const int q=p+b.step(side);
    if (b.wet[q]) {
      fit.add(difference(b.centre[q],b.centre[p]),phi[q]-phi[p]);
    } else {
      Panel v{p,q,side,{}};
      if (!b.face(p,side,v.face)) return false;
      const Sample bc=boundary(v);
      if (bc.normal) {
        const auto s=v.face.area;
        fit.add(s,bc.value*std::sqrt(dot(s,s)));
      } else fit.add(difference(v.face.centre,b.centre[p]),bc.value-phi[p]);
    }
  }
  return fit.solve(g);
}

inline double weight(const Block& b,const Panel& v) noexcept {
  return dot(v.face.area,difference(v.face.centre,b.centre[v.p]))/
         dot(v.face.area,difference(b.centre[v.q],b.centre[v.p]));
}

// For a prescribed normal derivative the full boundary flux is known.
// Other faces keep the two-point term implicit and allow a deferred
// correction. The factor multiplying the gradient is external.
struct Gradient {
  double main{}, correction{};
  double integral() const noexcept { return main+correction; }
};

template<class Boundary>
Gradient split(const Block& b,const Panel& v,const double* phi,const Real3* gradient,
               Boundary boundary) {
  Real3 g=gradient[v.p];
  double other{};
  if (b.wet[v.q]) {
    other=phi[v.q];
    const auto delta=difference(gradient[v.q],g);
    const double t=weight(b,v);
    g.x+=t*delta.x; g.y+=t*delta.y; g.z+=t*delta.z;
  } else {
    const Sample bc=boundary(v);
    if (bc.normal) return {0.,bc.value*std::sqrt(dot(v.face.area,v.face.area))};
    other=bc.value;
  }
  return {v.face.coefficient*(other-phi[v.p]),dot(v.face.remainder,g)};
}

template<class Boundary>
[[nodiscard]] bool gradients(MPI_Comm comm,const Block& b,const Interface& join,
                             Workspace& memory,double* phi,Real3* g,Boundary boundary) {
  halos(comm,b,join,1,memory,[&](int p,double* a){ a[0]=phi[p]; },
        [&](int p,const double* a){ phi[p]=a[0]; });
  int valid=1;
  b.each([&](int p,int,int,int) {
    if (b.wet[p] && !reconstruct(b,p,phi,boundary,g[p])) valid=0;
  });
  MPI_Allreduce(MPI_IN_PLACE,&valid,1,MPI_INT,MPI_MIN,comm);
  if (!valid) return false;
  halos(comm,b,join,3,memory,[&](int p,double* a) {
    a[0]=g[p].x; a[1]=g[p].y; a[2]=g[p].z;
  },[&](int p,const double* a){ g[p]={a[0],a[1],a[2]}; });
  return true;
}

}  // namespace hundun::detail::metric
