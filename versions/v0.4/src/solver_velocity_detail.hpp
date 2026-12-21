// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "solver_momentum_detail.hpp"
#include "solver_correction_detail.hpp"

namespace hundun::v04::detail {

// The final predictor limit follows all component exchanges. Do not
// exchange again: the face predictor sees the original halo velocities.
inline int limit_predictor(const PdfLayout& box, const int* fluid, const float* drhodp,
                           float* u, float* v, float* w, float limit) {
  int clipped = 0;
  box.each(0,[&](const int*, int p, int) {
    if (!fluid[p]) {
      u[p] = v[p] = w[p] = 0.f;
      return;
    }
    const float speed = std::sqrt(u[p]*u[p]+v[p]*v[p]+w[p]*w[p]);
    const float mach = speed*std::sqrt(drhodp[p]);
    if (mach>limit) {
      const float ratio = limit/mach;
      u[p] *= ratio;
      v[p] *= ratio;
      w[p] *= ratio;
      ++clipped;
    }
  });
  return clipped;
}

// Compressible predictor on the two-halo transport layout. Each marker
// plane uses cyclic transverse axes and includes one index on either end
// for the edge stencil. Component slots 0..2 are velocity; 4 is mixture.
struct PredictorBoundary {
  PdfLayout box;
  MomentumState::Field coordinate;
  const int* fluid;
  std::array<const int*,6> marker;
  std::array<const float*,6> data;
  int fields;

  using Velocity = std::array<float*,3>;

  // Cartesian outlet, inward normal. At backflow the local solve keeps
  // both tangential projections. Form them in float, then solve in double
  // with the same finite-precision quarter turn as the normal basis.
  static void outlet(Velocity u, int face, int p, int q) {
    const int d = face/2, j = (d+1)%3, k = (d+2)%3;
    for (auto* v : u) v[q] = v[p];
    if ((face%2 ? -u[d][p] : u[d][p])>0.f) {
      const float cos = std::cos(1.57079632679489661923f);
      const float t = u[k][p]+cos*u[j][p];
      // The zero normal component is divided by the inward normal.
      u[d][q] = face%2 ? -0.f : 0.f;
      u[k][q] = float(double(t)-double(cos)*u[j][p]);
    }
  }

  template<class Visit>
  void faces(Visit visit) const {
    const int n[] = {box.nx,box.ny,box.nz};
    const int step[] = {1,box.nx+4,(box.nx+4)*(box.ny+4)};
    for (int f : {0,2,4,1,3,5}) {
      const int d = f/2, j = (d+1)%3, k = (d+2)%3;
      const int base = box.cell(0,0,0)+(f%2 ? n[d]-1 : 0)*step[d];
      for (int b=0; b<n[k]; ++b)
        for (int a=0; a<n[j]; ++a) {
          const int i = a+1+(b+1)*(n[j]+4);
          const int p = base+a*step[j]+b*step[k];
          visit(f,i,p,p+(f%2 ? step[d] : -step[d]),marker[f][i]);
        }
    }
  }

  void edges(float* x) const {
    const int n[] = {box.nx,box.ny,box.nz};
    const int step[] = {1,box.nx+4,(box.nx+4)*(box.ny+4)};
    for (int d : {0,2,1}) {
      const int j = (d+1)%3, k = (d+2)%3;
      for (int a=0; a<2; ++a)
        for (int b=0; b<2; ++b) {
          const int i1 = a ? n[d]+1 : 0, i2 = b ? n[j]+1 : 0;
          const int h = box.cell(-1,-1,-1)+i1*step[d]+i2*step[j];
          const int s = a ? -step[d] : step[d], r = b ? -step[j] : step[j];
          auto fill = [&](int i3, int end) {
            if (marker[2*d+a][i2+(n[j]+4)*i3]==-100 ||
                marker[2*j+b][i3+(n[k]+4)*i1]==-100) return;
            const int p = h+i3*step[k];
            auto distance = [&](int delta) {
              return MomentumState::length(MomentumState::jump(coordinate,p+delta,p));
            };
            const float l = distance(s), m = distance(r);
            if (!end) x[p] = (l*x[p+r]+m*x[p+s])/(l+m);
            else {
              const float t = distance(end);
              x[p] = .5f*((l+m)*x[p+end]+(l+t)*x[p+r]+(m+t)*x[p+s])/(l+m+t);
            }
          };
          for (int i=1; i<=n[k]; ++i) fill(i,0);
          fill(0,step[k]);
          fill(n[k]+1,-step[k]);
        }
    }
  }

  // Caller supplies the current component in x. U and V must already be
  // updated in u when finishing W, which also sets their outlet ghosts.
  // After projection the velocity mask precedes the entire boundary pass.
  // Its edge and corner values must survive into the next sweep.
  template<class Exchange>
  bool apply(int c, float* x, Velocity u, Exchange exchange, bool projected=false) const {
    if (c<0 || c>=fields || c==3 || c>4) return false;
    const bool velocity = c<3;
    std::vector<unsigned char> open;
    if (velocity) u[c] = x;
    if (velocity && (!projected || c==0)) {
      open.resize(box.cells());
      faces([&](int, int, int p, int q, int mark) {
        open[q] = fluid[p] && CorrectionGrid::open_patch(mark);
      });
    }
    auto mask = [&] {
      if (open.empty()) return;
      for (int p=0; p<box.cells(); ++p)
        if (!fluid[p] && !open[p]) {
          if (c==2 || projected) {
            for (auto* v : u) v[p] = 0.f;
          } else x[p] = 0.f;
        }
    };
    bool supported = true;
    auto update = [&](int f, int i, int p, int q, int mark) {
      if (mark==-100) return;
      if (mark==-1 || mark==-14) x[q] = data[f][i*fields+c];
      else if (mark==-5 || mark==-50) x[q] = velocity ? data[f][i*fields+c] : x[p];
      else if (mark==-2 || CorrectionGrid::outlet(mark)) {
        if (!velocity) x[q] = x[p];
        else if (c==2) outlet(u,f,p,q);
      } else supported = false;
    };
    mask();
    faces(update);
    exchange(x);
    faces(update);
    edges(x);
    if (!projected) mask();
    return supported;
  }
};

}  // namespace hundun::v04::detail
