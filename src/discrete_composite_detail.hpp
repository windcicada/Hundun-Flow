// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <cmath>
#include <cstddef>
#include <limits>

namespace hundun::detail::composite {

// One planar coarse/fine pressure interface. Distances are physical.
// owner and neighbor are positive half-cell resistances rho * distance,
// in kg/m^2. (y,z) are tangential offsets relative to the coarse centre.
// The complete family of fine face pieces is owned and applied together.
struct Piece {
  double area,owner,neighbor,y,z;
  double coefficient() const noexcept { return area/(owner+neighbor); }
};

struct Patch {
  double yy{},yz{},zz{};  // inverse of the active tangential Gram block
};
struct Slope { double y,z; };
struct Response {
  double rate;           // dQ/dt in m^3/s^2, positive owner -> neighbor
  double neighbor_drop;  // Pa to add to the neighbor trace to get face p
};

// Require one complete centred plane. A cut face or a singular
// tangential basis needs a geometry-aware reconstruction by the caller.
// Rebuild if the mesh or density-dependent resistances change.
inline bool prepare(const Piece* f,std::size_t count,unsigned dimensions,
                    Patch& patch) noexcept {
  if(!count || dimensions>2) return false;
  double a=0.,b=0.,c=0.,sy=0.,sz=0.,ay=0.,az=0.;
  for(std::size_t i=0;i<count;++i) {
    const auto& v=f[i];
    if(!(v.area>0. && v.owner>0. && v.neighbor>0.)) return false;
    const double w=v.coefficient();
    a+=w*v.y*v.y;b+=w*v.y*v.z;c+=w*v.z*v.z;
    sy+=v.area*v.y;sz+=v.area*v.z;
    ay+=v.area*std::abs(v.y);az+=v.area*std::abs(v.z);
  }
  constexpr double tol=256.*std::numeric_limits<double>::epsilon();
  if(!std::isfinite(a+b+c+ay+az) || std::abs(sy)>tol*ay || std::abs(sz)>tol*az)
    return false;
  if((dimensions<1 && ay>0.) || (dimensions<2 && az>0.)) return false;
  if(!dimensions) {patch={};return true;}
  if(!(a>0.)) return false;
  if(dimensions==1) {patch={1./a,0.,0.};return true;}
  const double determinant=a*c-b*b;
  if(!(determinant>tol*a*c)) return false;
  patch={c/determinant,-b/determinant,a/determinant};
  return true;
}

// J_i = p_owner - p_neighbor_i. Eliminate the unknown linear transverse
// pressure in the weighted jump norm. W - W T (T' W T)^-1 T' W is
// symmetric positive semidefinite even for nonuniform face coefficients.
inline Slope fit(Patch p,const Piece* f,std::size_t count,
                 const double* jumps) noexcept {
  double y=0.,z=0.;
  for(std::size_t i=0;i<count;++i) {
    const double v=f[i].coefficient()*jumps[i];
    y+=v*f[i].y;
    z+=v*f[i].z;
  }
  return {p.yy*y+p.yz*z,p.yz*y+p.zz*z};
}

inline Response respond(Piece f,Slope t,double jump) noexcept {
  const double difference=jump-t.y*f.y-t.z*f.z;
  const double acceleration=difference/(f.owner+f.neighbor);
  return {f.area*acceleration,f.neighbor*acceleration};
}

// Sum FINAL rates, including the completed pressure work and each
// independent component. Do not form products of separately averaged
// traces. Divide by coarse area only for a per-area register.
inline void accumulate(double area,const double* flux,std::size_t count,
                       double* integral) noexcept {
  for(std::size_t k=0;k<count;++k) integral[k]+=area*flux[k];
}

}  // namespace hundun::detail::composite
