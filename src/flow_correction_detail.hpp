// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "discrete_tvd_detail.hpp"
#include "linsys_bicgstab_detail.hpp"

#include <array>

namespace hundun::detail {

// Pressure correction. Cell storage includes two ghost layers.
// Faces use the low index for metrics and interpolation weights, the high
// index for mass flux and its derivative. Keep the signed volume.
struct CorrectionGrid {
  using Vector = std::array<float,3>;
  using Views = std::array<const float*,3>;
  using Marks = std::array<int,6>;  // low and high in x, y, z; -100 inside
  std::array<int,3> stride;
  int cells;
  Views weight, metric, coordinate;
  const int* flag;
  const float *volume, *time, *density, *derivative, *rate, *pressure;
  float dt, small, epsilon;
  bool limited;
  bool masked_jump{};
  Views corners{};

  static bool outlet(int mark) {
    return mark==-6 || mark==-60 || mark==-62;
  }

  float interpolate(int d, int a, const float* x) const {
    const float w = weight[d][a];
    return w*x[a]+(1.f-w)*x[a+stride[d]];
  }

  float mobility(int d, int a) const {
    return metric[d][a]*interpolate(d,a,time);
  }

  float spacing(int a, int s) const {
    const auto delta = [&](int d) { return coordinate[d][a+s]-coordinate[d][a]; };
    return pdf_distance(delta(0),delta(1),delta(2));
  }

  // The pressure limiter is applied to the incoming absolute pressure.
  // Its initial diffusivity is zero even though the projection uses dt.
  float dissipation(int d, int a, float flux, int mark, bool low) const {
    if (!limited || flux==0.f) return 0.f;
    const int s = stride[d];
    const bool edge = mark!=-100;
    const PdfFace face{weight[d][a],flux,metric[d][a],volume[a],
        edge && low ? 0.f : spacing(a-s,s),spacing(a,s),
        edge && !low ? 0.f : spacing(a+s,s),0.f,0.f,flag[a],flag[a+s],flag[a+2*s]};
    return face.metric*kTvd.face(face,1,small,epsilon,[&](int,int offset) {
      return pressure[a+offset*s];
    });
  }

  PdfRow project(int p, const Views& flux) const {
    PdfRow row{};
    float* link[] = {&row.xm,&row.xp,&row.ym,&row.yp,&row.zm,&row.zp};
    for (int d=0; d<3; ++d) {
      const int s = stride[d];
      *link[2*d] = mobility(d,p-s)/volume[p];
      *link[2*d+1] = mobility(d,p)/volume[p];
      row.rhs -= (flux[d][p+s]-flux[d][p])/volume[p];
    }
    row.center = row.xm+row.xp+row.ym+row.yp+row.zm+row.zp;
    return row;
  }

  void compress(PdfRow& row, int p, const Marks& marks, const Views& sensitivity) const {
    float* link[] = {&row.xm,&row.xp,&row.ym,&row.yp,&row.zm,&row.zp};
    for (int d=0; d<3; ++d) {
      const int s = stride[d];
      const float fm = sensitivity[d][p], fp = sensitivity[d][p+s];
      const float wm = weight[d][p-s], wp = weight[d][p];
      const float dm = dissipation(d,p-s,fm,marks[2*d],true);
      const float dp = dissipation(d,p,fp,marks[2*d+1],false);
      *link[2*d] += .5f*(dm+wm*fm)/volume[p];
      row.center += .5f*(dm-(1.f-wm)*fm)/volume[p];
      *link[2*d+1] += .5f*(dp-(1.f-wp)*fp)/volume[p];
      row.center += .5f*(dp+wp*fp)/volume[p];
    }
    if (flag[p]==1) row.center += derivative[p]/dt;
  }

  void external(PdfRow& row, int p, const Marks& marks, const Views& flux,
                bool neumann_outflow=true) const {
    if (flag[p]!=1) return;
    float* link[] = {&row.xm,&row.xp,&row.ym,&row.yp,&row.zm,&row.zp};
    for (int face=0; face<6; ++face) {
      const int mark = marks[face];
      if (mark==-100 || outlet(mark)) continue;
      if (mark==-3) {
        const int d = face/2;
        const float f = flux[d][face%2 ? p+stride[d] : p];
        row.rhs -= f/volume[p]*(face%2 ? -1.f : 1.f);
      }
      // A prescribed zero increment keeps the boundary diagonal.
      if (neumann_outflow || mark!=-2) row.center -= *link[face];
      *link[face] = 0.f;
    }
  }

  void immersed(PdfRow& row, int p, const Marks& marks) const {
    if (flag[p]!=1) {
      row = {};
      row.center = 1.f;
      return;
    }
    // External faces have already been eliminated or have a pressure ghost.
    float* link[] = {&row.xm,&row.xp,&row.ym,&row.yp,&row.zm,&row.zp};
    for (int face : {1,0,3,2,5,4}) {
      const int s = stride[face/2];
      if (marks[face]!=-100 || flag[face%2 ? p+s : p-s]==1) continue;
      row.center -= *link[face];
      *link[face] = 0.f;
    }
  }

  float jump(const float* dp, int b, int s, int mark) const {
    const int a = b-s;
    // In the immersed spray archive a physical patch may cross the STL.
    // Solid ghosts retain historical pressure, not a fluid pressure datum.
    const bool open = !masked_jump && open_patch(mark);
    if ((flag[b]==1 && flag[a]!=0) || (open && (flag[b]==1 || flag[a]==1)))
      return dp[b]-dp[a];
    if (flag[b]==1) {
      if (b+s<cells && flag[b+s]==1) return dp[b+s]-dp[b];
    } else if (flag[a]==1) {
      if (a>=s && flag[a-s]==1) return dp[a]-dp[a-s];
    } else if (b+2*s<cells && flag[b+s]==1 && flag[b+2*s]==1) {
      return dp[b+2*s]-dp[b+s];
    }
    return 0.f;
  }

  // Face-centered mass transport and pressure sensitivity use the same
  // midpoint velocity. Interpolate the density independently of velocity.
  struct Transport {
    float mass, sensitivity;
  };

  void tangents(int d,int a,const Views& vertex,Vector& u,Vector& v) const {
    const int j = stride[(d+1)%3], k = stride[(d+2)%3];
    for (int t=0; t<3; ++t) {
      const float* x = vertex[t];
      u[t] = .5f*((x[a]-x[a-j])+(x[a-k]-x[a-j-k]));
      v[t] = .5f*((x[a]-x[a-k])+(x[a-j]-x[a-j-k]));
    }
  }

  Vector face_area(int d,int a,const Views& vertex) const {
    Vector u,v;
    tangents(d,a,vertex,u,v);
    return cross(u,v);
  }

  Transport predict(int d, int a, const Views& vertex, const Views& past,
                    const Views& current, const float* centered) const {
    const int b=a+stride[d];
    const float w=weight[d][a];
    Vector velocity;
    for(int t=0;t<3;++t){
      const float left = .5f*(past[t][a]+current[t][a]);
      const float right = .5f*(past[t][b]+current[t][b]);
      velocity[t] = w*left+(1.f-w)*right;
    }
    Vector u,v;
    tangents(d,a,vertex,u,v);
    const auto area=cross(u,v);
    const auto flow = [&](const float* scalar) {
      const float value = interpolate(d,a,scalar);
      return value*velocity[0]*area[0]+value*velocity[1]*area[1]
           + value*velocity[2]*area[2];
    };
    float sensitivity = flow(derivative);
    if (d==1) {
      // The second sensitivity component uses the reversed tangents
      // and explicit minus signs. Keep its signed zero on stagnant faces.
      const auto reverse = cross(v,u);
      const float value = interpolate(d,a,derivative);
      const float normal = v[0]*u[2]-u[0]*v[2];
      sensitivity = value*velocity[1]*normal-value*velocity[0]*reverse[0]
                  - value*velocity[2]*reverse[2];
    }
    return {flow(centered),sensitivity};
  }

  static bool open_patch(int mark) {
    return outlet(mark) || mark==-1 || mark==-10 || mark==-12 ||
           mark==-14 || mark==-2;
  }

  Transport boundary(Transport face, int d, int a, int mark, float inlet) const {
    const int b = a+stride[d];
    if (flag[a]==1 && flag[b]==1) return face;
    if (!open_patch(mark)) face.mass = inlet;
    // The pressure sensitivity is defined only between fluid cells,
    // including at open patches that retain the predicted mass flux.
    face.sensitivity = 0.f;
    return face;
  }

  // A pressure smoothing stencil needs an uncut stencil at each of its
  // twelve points, including the transverse neighbors at both ends.
  bool regular(int p) const {
    if (flag[p]==0) return false;
    for (int s : stride)
      if ((p>=s && flag[p-s]==0) || (p+s<cells && flag[p+s]==0)) return false;
    return true;
  }

  static float projection(Vector i, Vector j, Vector k, Vector area) {
    const auto n = cross(j,k);
    const float det = i[0]*n[0]+j[0]*cross(k,i)[0]+k[0]*cross(i,j)[0];
    return n[0]/det*area[0]+n[1]/det*area[1]+n[2]/det*area[2];
  }

  float smooth(int d, int a, int mark, bool low, float mass,
               const unsigned char* valid, float alpha) const {
    if (alpha==0.f || (mark!=-100 && !outlet(mark))) return mass;
    const int i = stride[d], j = stride[(d+1)%3], k = stride[(d+2)%3];
    const int b = a+i;
    for (int p : {a,b,a-i,b+i,a-j,a+j,a-k,a+k,b-j,b+j,b-k,b+k})
      if (!valid[p]) return mass;
    Vector u,v,w;
    for (int t=0; t<3; ++t) {
      const auto* x = coordinate[t];
      u[t] = x[b]-x[a];
      v[t] = .25f*(x[a+j]-x[a-j]+x[b+j]-x[b-j]);
      w[t] = .25f*(x[a+k]-x[a-k]+x[b+k]-x[b-k]);
    }
    const auto area = cross(v,w);
    const float face = projection(u,v,w,area);
    auto slope = [&](int p) {
      const float g = projection(tangent(p,i),tangent(p,j),tangent(p,k),area);
      return g*(.5f*(pressure[p+i]-pressure[p-i]));
    };
    const float left = slope(outlet(mark) && low ? b : a);
    const float right = slope(outlet(mark) && !low ? a : b);
    return mass+alpha*dt*(right+left-2.f*face*(pressure[b]-pressure[a]));
  }

  // Rhie-Chow correction on the aligned runtime mesh. At a physical
  // outlet the pressure ghost is prescribed but has no fluid gradient.
  float cartesian(int d, int a, int mark, bool low, float mass, const Views& grad) const {
    const bool edge=mark!=-100;
    if (edge && mark!=-2 && !outlet(mark)) return mass;
    const int b=a+stride[d], ga=edge && low ? b : a, gb=edge && !low ? a : b;
    if (flag[ga]!=1 || flag[gb]!=1) return mass;
    const float w=weight[d][a];
    float change=0.f;
    for (int k=0;k<3;++k) {
      const float slope=w*grad[k][ga]+(1.f-w)*grad[k][gb];
      change+=slope*(coordinate[k][b]-coordinate[k][a]);
    }
    return mass+dt*metric[d][a]*(change-(pressure[b]-pressure[a]));
  }

  // Center only the face response in time. Storage uses the entire
  // end-of-step increment. Evaluate the limiter before committing p.
  float density_flux(int d, int b, int mark, bool low, float sensitivity,
                     const float* dp) const {
    if (sensitivity==0.f) return 0.f;
    const int a=b-stride[d];
    const float diff=dissipation(d,a,sensitivity,mark,low);
    return .5f*(sensitivity*interpolate(d,a,dp)-diff*(dp[b]-dp[a]));
  }

  float corrected_flux(int d, int b, int mark, float incoming, const float* dp,
                       const float* tail=nullptr) const {
    const int s = stride[d];
    const float delta=jump(dp,b,s,mark)+(tail ? jump(tail,b,s,mark) : 0.f);
    return incoming-mobility(d,b-s)*delta;
  }

  static Vector cross(Vector a, Vector b) {
    return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
  }

  Vector tangent(int p, int s) const {
    Vector result;
    for (int d=0; d<3; ++d)
      result[d] = .5f*(coordinate[d][p+s]-coordinate[d][p-s]);
    return result;
  }

  // Shared surface force, in Pa/m after dividing by the signed cell
  // volume. Pressure on an external or immersed patch equals its owner's
  // pressure. Subtract the owner first so constant fields give exact zero.
  Vector face_gradient(int p,const float* value,const Marks& mark,const float* tail) const {
    Vector out{};
    for(int d=0;d<3;++d)for(int b=0;b<2;++b){
      const int s=stride[d],q=p+(2*b-1)*s;
      if(mark[2*d+b]!=-100 || flag[q]!=1)continue;
      const int l=b?p:q;
      const auto area=face_area(d,l,corners);
      const float factor=b?1.f-weight[d][l]:-weight[d][l];
      const float delta=(value[q]-value[p])+(tail?tail[q]-tail[p]:0.f);
      for(int t=0;t<3;++t)out[t]+=factor*delta*area[t];
    }
    for(float& x:out)x/=volume[p];
    return out;
  }

  Vector gradient(int p, const float* dp, const Marks& mark,
                  const float* tail=nullptr) const {
    if(corners[0] && flag[p]==1)return face_gradient(p,dp,mark,tail);
    const auto i = tangent(p,stride[0]);
    const auto j = tangent(p,stride[1]);
    const auto k = tangent(p,stride[2]);
    const auto ci = cross(j,k), cj = cross(k,i), ck = cross(i,j);
    const float det = i[0]*ci[0]+j[0]*cj[0]+k[0]*ck[0];
    Vector df, result;
    for (int d=0; d<3; ++d) {
      const int s = stride[d];
      const auto difference=[&](int b,int m) {
        return jump(dp,b,s,m)+(tail ? jump(tail,b,s,m) : 0.f);
      };
      df[d] = .5f*(difference(p+s,mark[2*d+1])+difference(p,mark[2*d]));
    }
    for (int d=0; d<3; ++d)
      result[d] = df[0]*(ci[d]/det)+df[1]*(cj[d]/det)+df[2]*(ck[d]/det);
    return result;
  }

  struct Update {
    Vector gradient, velocity;
    float pressure, density, rate;
  };

  Update correct(int p, const float* dp, const Marks& marks, const Views& velocity,
                 float relaxation, const float* tail=nullptr,
                 const float* inertia=nullptr) const {
    Update out{gradient(p,dp,marks,tail),{},pressure[p]+dp[p],density[p],rate[p]};
    if (flag[p]==1) {
      // Match the density multiplying the endpoint increment in momentum.
      const float scale = time[p]/(inertia ? inertia[p] : density[p]);
      for (int d=0; d<3; ++d)
        out.velocity[d] = velocity[d][p]-scale*out.gradient[d];
      const float change = relaxation*derivative[p]*dp[p];
      out.density += change;
      out.rate += change/dt;
    }
    return out;
  }
};

}  // namespace hundun::detail
