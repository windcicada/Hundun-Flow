// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "flow_scalar_detail.hpp"
#include "io_coast_spray_detail.hpp"

namespace hundun::detail {

// Momentum uses the transport mesh and face indexing. The transpose of
// the velocity gradient uses the three centered velocities throughout
// the sweep. The wall projection uses the current trial velocities.
struct MomentumState {
  using Vector = std::array<float,3>;
  using Field = std::array<const float*,3>;

  const PdfGrid& grid;
  Field vertex, midpoint, history, wall_velocity, normal;
  const float *distance, *centered_density;
  float dt, small, epsilon;
  bool limited, wall_law;
  float target_cfl, max_multiplier;
  const CoastSprayState* liquid{};

  static float dot(Vector a, Vector b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
  }
  static Vector cross(Vector a, Vector b) {
    return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
  }
  static float length(Vector v) {
    return std::sqrt(dot(v,v));
  }
  static Vector divide(Vector v, float s) {
    return {v[0]/s,v[1]/s,v[2]/s};
  }
  static Vector jump(const Field& u, int p, int q) {
    return {u[0][p]-u[0][q],u[1][p]-u[1][q],u[2][p]-u[2][q]};
  }
  Field coordinate() const {
    return {grid.axis[0].coordinate,grid.axis[1].coordinate,grid.axis[2].coordinate};
  }

  // The outermost sample of the gradient uses a one-sided difference.
  // All three velocity derivatives are with respect to physical axis c.
  Vector derivative(int c, const int* pos, int p) const {
    const auto slope = [&](const float* u) {
      Vector v{};
      for (int d=0; d<3; ++d) {
        const int s = grid.stride(d);
        const bool low = pos[d]<0, high = pos[d]>=grid.size[d];
        v[d] = low ? u[p+s]-u[p] : high ? u[p]-u[p-s] : .5f*(u[p+s]-u[p-s]);
      }
      return v;
    };
    const auto a = slope(grid.axis[c].coordinate);
    const auto b = slope(grid.axis[(c+1)%3].coordinate);
    const auto h = slope(grid.axis[(c+2)%3].coordinate);
    auto cofactor = cross(b,h);
    float jac = dot(a,cofactor);
    cofactor = divide(cofactor,jac+std::copysign(small,jac));
    Vector result{};
    for (int k=0; k<3; ++k)
      result[k] = dot(slope(midpoint[(c+k)%3]),cofactor);
    return result;
  }

  Vector tangent(int p, int a, int b) const {
    Vector v{};
    for (int k=0; k<3; ++k) {
      const auto* x = vertex[k];
      v[k] = .5f*((x[p]-x[p-a])+(x[p-b]-x[p-a-b]));
    }
    return v;
  }

  // Keep Jacobian multiplication and division separate in FP32.
  float stress(int c, int d, int p, const Field& gradient, const float* mu) const {
    const int s = grid.stride(d);
    const int a = grid.stride((d+1)%3), b = grid.stride((d+2)%3);
    Vector basis[3];
    basis[d] = jump(coordinate(),p+s,p);
    basis[(d+1)%3] = tangent(p,a,b);
    basis[(d+2)%3] = tangent(p,b,a);
    Vector row[3], du{};
    const float w = grid.axis[d].weight[p];
    const auto mean = [&](const float* v) { return w*v[p]+(1.f-w)*v[p+s]; };
    for (int k=0; k<3; ++k) {
      for (int j=0; j<3; ++j) row[k][j] = basis[j][(c+k)%3];
      du[k] = mean(gradient[k]);
    }
    const float jac = dot(row[0],cross(row[1],row[2]));
    Vector area{};
    for (int k=0; k<3; ++k) area[k] = cross(row[(k+1)%3],row[(k+2)%3])[d];
    return jac*dot(du,divide(area,jac))*mean(mu);
  }

  // Newton solve for the friction velocity ratio in the logarithmic layer.
  static float wall_viscosity(Vector v, Vector n, float h, float mu, float rho) {
    const float vn = dot(v,n);
    const float u = std::sqrt(std::max(dot(v,v)-vn*vn,0.f));
    const float friction = std::sqrt((mu*u/h)/rho);
    if (rho*friction*h/mu <= 10.6f) return mu;
    const float re = rho*u*h/mu;
    float ratio = friction/u;
    for (int k=0; k<10; ++k) {
      const float f = ratio*(5.5f+std::log(re*ratio)/.4f);
      const float delta = .4f*(1.f-f)/(1.f+.4f*f/ratio);
      ratio += delta;
      if (!(ratio>0)) break;
      if (std::abs(delta)<ratio*1.e-5f) {
        const float speed = u*ratio;
        return rho*(speed*speed)*h/u;
      }
    }
    return std::numeric_limits<float>::quiet_NaN();
  }

  static void project(PdfRow& row, float& link, Vector n, Vector v, int c, float tip) {
    const float diagonal = tip*(1.f-n[c]*n[c]);
    row.center += diagonal;
    link += diagonal;
    const int i = c==0 ? 1 : 0, j = c==2 ? 1 : 2;
    row.rhs += tip*n[c]*(n[i]*v[i]+n[j]*v[j]);
  }

  void wall(PdfRow& row, float& link, int c, int face, int p, bool logarithmic) const {
    const int d = face/2, s = grid.stride(d), q = p+(face%2 ? s : -s);
    const int a = grid.stride((d+1)%3), b = grid.stride((d+2)%3);
    const int low = std::min(p,q);
    auto n = cross(tangent(low,a,b),tangent(low,b,a));
    const float area = length(n);
    n = divide(n,area);
    const auto delta = jump(coordinate(),p,q);
    if (dot(n,delta)<0.f) for (float& x : n) x = -x;
    const float h = dot(n,delta);
    float mu = grid.molecular[p];
    if (logarithmic)
      mu = wall_viscosity(jump(wall_velocity,p,q),n,h,mu,grid.density[p]);
    project(row,link,n,jump(grid.velocity,p,q),c,mu*area/(std::abs(grid.volume[p])*h));
  }

  void immersed(PdfRow& row, float& link, int c, int d, int p, int q) const {
    Vector n{normal[0][p],normal[1][p],normal[2][p]};
    // The geometry service and the traction operator each normalize.
    const float magnitude = length(n);
    if (magnitude<=1.e-12f) return;
    n = divide(n,magnitude);
    n = divide(n,length(n));
    const auto span = [&](int axis) {
      const int s = grid.stride(axis);
      auto v = jump(coordinate(),p+s,p-s);
      for (auto& x : v) x *= .5f;
      return v;
    };
    const float area = length(cross(span((d+1)%3),span((d+2)%3)));
    const float width = length(jump(coordinate(),p,q));
    if (area<=small || width<=small) return;
    const float h = std::clamp(distance[p]<=small ? .5f*width : distance[p],
                               .05f*width,2.f*width);
    const auto v = jump(grid.velocity,p,q);
    const float mu = wall_law ? wall_viscosity(v,n,h,grid.molecular[p],grid.density[p])
                              : std::max(grid.molecular[p],0.f);
    float tip = mu*area/(std::abs(grid.volume[p])*h);
    if (tip<=0.f) return;
    if (target_cfl>0 && dt>small) {
      const float cfl = tip*dt/std::max(grid.density[p],small);
      if (cfl>0 && cfl<target_cfl)
        tip *= std::min(target_cfl/cfl,std::max(1.f,max_multiplier));
    }
    project(row,link,n,v,c,tip);
  }

  // External faces are processed before immersed walls. A pressure outlet
  // keeps its ghost link. Inlet owners retain only the temporal equation.
  bool boundary(PdfRow& row, int c, int p, const std::array<PdfBoundary,6>& bc) const {
    float* link[] = {&row.xm,&row.xp,&row.ym,&row.yp,&row.zm,&row.zp};
    for (int face : {0,2,4,1,3,5}) {
      float& coeff = *link[face];
      switch (bc[face].marker) {
        case -100: case -6: case -60: continue;
        case -2: case -3: row.center -= coeff; break;
        case -5: case -50:
          wall(row,coeff,c,face,p,bc[face].marker==-5);
          [[fallthrough]];
        case -1: row.rhs += coeff*bc[face].value; break;
        default: return false;
      }
      coeff = 0.f;
    }

    if (!grid.open(p)) {
      row = {};
      row.center = 1.f;
    } else if (grid.inlet[p]) {
      row = {};
    } else {
      for (int face=0; face<6; ++face) {
        const int d = face/2;
        const int q = p+(face%2 ? 1 : -1)*grid.stride(d);
        if (bc[face].marker==-100 && !grid.open(q)) {
          immersed(row,*link[face],c,d,p,q);
          *link[face] = 0.f;
        }
      }
    }
    return std::isfinite(row.center) && std::isfinite(row.rhs);
  }

  // Assemble one velocity component. The caller owns field sequencing,
  // the one-layer exchanges on full mesh buffers, and all linear solves.
  template<class Boundary, class Exchange, class Emit>
  bool assemble(SolverMode mode, int c, Boundary patch, Exchange exchange, Emit emit) const {
    if (mode!=SolverMode::coast || c<0 || c>=3 || !(dt>0)) return false;
    const auto& n = grid.size;
    const PdfLayout box{n[0],n[1],n[2]};
    std::vector<float> mu(box.cells());
    for (int p=0; p<box.cells(); ++p)
      mu[p] = grid.turbulent[p]+grid.molecular[p];
    exchange(mu.data());
    std::array<std::vector<float>,3> flux;
    for (auto& face : flux) face.resize(box.cells());
    scalar_faces(grid,box,mu.data(),grid.velocity[c],
                 {flux[0].data(),flux[1].data(),flux[2].data()},
                 limited,small,epsilon,patch);
    const Field faces{flux[0].data(),flux[1].data(),flux[2].data()};

    std::array<std::vector<float>,3> grad;
    for (auto& field : grad) field.resize(box.cells());
    box.each(1,[&](const int* pos,int p,int) {
      auto du = derivative(c,pos,p);
      for (int k=0; k<3; ++k) grad[k][p] = du[k];
    });
    for (auto& field : grad) exchange(field.data());

    const Field g{grad[0].data(),grad[1].data(),grad[2].data()};
    bool valid = true;
    box.each(0,[&](const int* pos,int p,int q) {
      const auto diff = pdf_spatial(grid,mu.data(),faces,grid.velocity[c],p);
      auto row = diff;
      row.rhs -= grid.gradient[c][p];
      std::array<PdfBoundary,6> bc{};
      for (int d=0; d<3; ++d) {
        const int s = grid.stride(d);
        row.rhs += (stress(c,d,p,g,mu.data())-stress(c,d,p-s,g,mu.data()))/grid.volume[p];
        if (pos[d]==0) bc[d*2] = pdf_patch(patch,d*2,pos,c);
        if (pos[d]==n[d]-1) bc[d*2+1] = pdf_patch(patch,d*2+1,pos,c);
      }
      // FORCE and MDOT use the liquid sign and one ghost layer. DFDV
      // and the velocity about which it was linearized have two layers.
      // Include the diagonal before the centered time discretization.
      if (liquid && grid.open(p)) {
        const float dv=liquid->history.dfdv[p], v=std::abs(grid.volume[p]);
        row.rhs-=(liquid->force_n[c][q]-dv*history[c][p])/v;
        row.center+=(dv-liquid->mass_kg_s[q])/v;
      }
      const auto source = row;
      if (!boundary(row,c,p,bc)) valid = false;
      const auto wall_row = row;
      centered_time(row,history[c],p,grid.stride(1),grid.stride(2),centered_density[p],dt);
      emit(p,diff,source,wall_row,row,mu[p],Vector{g[0][p],g[1][p],g[2][p]});
    });
    return valid;
  }
};

}  // namespace hundun::detail
