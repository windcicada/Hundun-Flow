// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <utility>
#include <vector>

namespace hundun::detail {

// Integrated coefficients for the single gas outlet. Freeze them during
// the step. With gauge pressure p the lumped balance is C dp/dt = feed
// - M U - Y p and M dU/dt = K Y p. Critical damping gives K=Y/(4 C).
struct OutletMean {
  double capacity;   // C [kg/Pa]
  double area_rho;   // M [kg/m]
  double admittance; // Y [kg/(s Pa)]
  double wave;       // sum(A p/c) [kg/s], signed

  double rate() const { return admittance/(4.*capacity); }

  bool advance(double dt,double speed,double& next) const {
    if(!(capacity>0. && area_rho>0. && admittance>0. && dt>0.))return false;
    next=speed+dt*rate()*(wave/area_rho);
    return std::isfinite(next);
  }
};

#if defined(__CUDACC__)
#define HUNDUN_WAVE_FN __host__ __device__
#else
#define HUNDUN_WAVE_FN
#endif

// Linearize rho*u along an outgoing sound wave, du=dp/(rho*c).
// Remove that wave from the old interior state before matching the
// reference supply. All normals in this law point outwards.
struct RadiationFace {
  double weight,velocity,sound,area; // kg/m, m/s, m/s, m^2
  HUNDUN_WAVE_FN static RadiationFace from_owner(double area,double rho,double speed,double normal,double gauge) {
    return {area*(rho-gauge/(speed*speed)),normal-gauge/(rho*speed),speed,area};
  }
  HUNDUN_WAVE_FN double mass(double shift) const { return weight*(velocity+shift); }
  HUNDUN_WAVE_FN double gain(double shift) const { return area*(1.+(velocity+shift)/sound)/sound; }
  HUNDUN_WAVE_FN bool valid(double shift) const {
#if defined(__CUDA_ARCH__)
    using ::fabs;
    using ::isfinite;
#else
    using std::fabs;
    using std::isfinite;
#endif
    return weight>0. && fabs(velocity+shift)<sound && gain(shift)>0. &&
           isfinite(mass(shift)) && isfinite(gain(shift));
  }
};

// Frozen-composition simple wave from the accepted pressure to the
// specified back pressure. The exponent is the local ensemble tangent,
// not a constant property of the mechanism. Pressures here are in Pa.
struct OutletTangent {
  RadiationFace reference{};
  double weight{},normal{},sound{},pressure{};

  bool prepare(double area,double rho,double speed,double u,double p,double back) {
    if(!(area>0. && rho>0. && back>0. && back+p>0. && speed>std::abs(u)))return false;
    const double gamma=rho*speed*speed/(back+p);
    if(!(gamma>1. && std::isfinite(gamma)))return false;
    const double ratio=-std::log1p(p/back)/gamma;
    const double change=std::expm1(.5*(gamma-1.)*ratio);
    weight=area*rho;
    normal=u;
    sound=speed;
    pressure=p;
    reference={weight*std::exp(ratio),u+2.*speed*change/(gamma-1.),
               speed*(1.+change),area};
    return reference.weight>0. && std::isfinite(reference.mass(0.)) && reference.sound>0.;
  }

  // Apply the supply shift at both ends of the same characteristic.
  // Linearize the mass at the accepted pressure, not at the supply state.
  double mass(double shift) const { return weight*(normal+shift); }
  double gain(double shift) const { return reference.area*(1.+(normal+shift)/sound)/sound; }
  bool valid(double shift) const {
    return reference.valid(shift) && std::abs(normal+shift)<sound &&
           std::isfinite(mass(shift)) && gain(shift)>0. && std::isfinite(gain(shift));
  }
};

// Match the base only. Reducing it by a uniform velocity would create
// fictitious inflow at the slow edges. A deficit can be shared without
// division by the signed flow, even through complete flow reversal.
struct RadiationSupply {
  double addition{},scale{1.};
  HUNDUN_WAVE_FN static RadiationSupply match(double target,double weight,double positive,double negative) {
    const double deficit=target-(positive+negative);
    if(deficit<0.)return {0.,(target-negative)/positive};
    return {deficit/weight,1.};
  }
  HUNDUN_WAVE_FN double offset(double velocity) const {
    return addition+(scale-1.)*(velocity<0.?0.:velocity);
  }
};

#undef HUNDUN_WAVE_FN

// Step-local coefficients, indexed in the physical boundary traversal order.
// No velocity profile or controller state survives a step or a restart.
struct RadiationBoundary {
  struct Entry {
    int owner,ghost;
    double base;
    float slope;
    double anchor{},gauge{};
    double flux(double p) const { return anchor+double(slope)*(p-gauge); }
  };
  std::vector<Entry> faces;
  bool ready{};
};

// The area vector follows increasing grid index, just like gi, gj, gk.
// Only the characteristic law uses the outward orientation.
struct ImpedanceFace {
  int owner, ghost, axis, left, right;
  float sign;
  std::array<float,3> area;
  double size;
};

template<class Grid>
ImpedanceFace impedance_face(const Grid& g,const typename Grid::Views& vertex,int side,int p,int q) {
  const int d=side/2, l=side%2 ? p : q, b=l+g.stride[d];
  const int j=g.stride[(d+1)%3], k=g.stride[(d+2)%3];
  typename Grid::Vector u{},v{};
  for (int i=0;i<3;++i) {
    const auto* x=vertex[i]+l;
    u[i]=.5f*((x[0]-x[-j])+(x[-k]-x[-j-k]));
    v[i]=.5f*((x[0]-x[-k])+(x[-j]-x[-j-k]));
  }
  const auto area=Grid::cross(u,v);
  double square=0.;
  for (float x:area) square+=double(x)*x;
  return {p,q,d,l,b,side%2 ? 1.f : -1.f,area,std::sqrt(square)};
}

template<class View, class Boundary, class Grid, class Visit>
bool impedance_faces(View& a,const Boundary& bc,const Grid& g,Visit visit,int kind=-2) {
  const typename Grid::Views vertex{a.f("xv"),a.f("yv"),a.f("zv")};
  bool valid=true;
  bc.faces([&](int side,int,int p,int q,int mark) {
    // MPI interfaces are -100. An open physical face can have a solid ghost.
    if (mark!=kind || g.flag[p]!=1) return;
    const auto f=impedance_face(g,vertex,side,p,q);
    if (!(f.size>0. && std::isfinite(f.size)) || !visit(f)) valid=false;
  });
  return a.minimum(valid ? 1.f : 0.f)>0.f;
}

// Call once on import, before modifying the original face flux or density.
// Native continuation restores the saved reference [m/s] instead.
template<class View, class Boundary, class Grid>
bool init_impedance(View& a,const Boundary& bc,const Grid& g) {
  float* reference=a.f("acoustic_out");
  std::fill_n(reference,a.n,0.f);
  const typename Grid::Views flux{a.f("gi"),a.f("gj"),a.f("gk")};
  bool found=false;
  const bool ok=impedance_faces(a,bc,g,[&](const ImpedanceFace& f) {
    found=true;
    const double rho=g.interpolate(f.axis,f.left,g.density);
    if (!(rho>0. && std::isfinite(rho))) return false;
    reference[f.ghost]=float(f.sign*flux[f.axis][f.right]/(rho*f.size));
    return std::isfinite(reference[f.ghost]);
  });
  return ok && a.maximum(found ? 1.f : 0.f)>0.f;
}

// Replace the predicted flux in an already assembled Neumann row.
// p is the perturbation about the fixed back pressure [Pa]. Keep density
// and sound speed fixed for one linear solve; refresh on the next sweep.
template<class View, class Work, class Boundary, class Grid>
bool assemble_impedance(View& a,Work& work,const Boundary& bc,const Grid& g,
                        float* const* flux,std::vector<std::pair<int,float>>* deferred=nullptr) {
  const auto* reference=(a.mean_outlet || a.radiation_outlet) ? nullptr : a.f("acoustic_out");
  std::size_t index=0;
  const double bulk=a.mean_outlet ? *a.d("outlet_speed") : 0.;
  const auto* sound=a.f("sound");
  const auto* mid=a.f("rhobar");
  const auto* pressure=a.f("p");
  return impedance_faces(a,bc,g,[&](const ImpedanceFace& f) {
    const int p=f.owner, i=work.compact(p);
    const double rho=g.interpolate(f.axis,f.left,mid);
    if (!(rho>0. && sound[p]>0.f && std::isfinite(sound[p]) && g.volume[p]>0.f))
      return false;
    float gain=float(f.size/sound[p]);
    float& mass=flux[f.axis][f.right];
    double value=f.size*rho*(reference ? double(reference[f.ghost]) : bulk)+double(gain)*pressure[p];
    if(a.radiation_outlet) {
      if(index>=work.radiation.faces.size())return false;
      const auto& law=work.radiation.faces[index++];
      if(law.owner!=p || law.ghost!=f.ghost)return false;
      value=law.flux(pressure[p]);
      gain=law.slope;
    }
    const float next=float(f.sign*value);
    auto& row=work.rows[i];
    row.center+=gain/g.volume[p];
    // The device forms the RHS from the updated flux. Hold these faces
    // in traversal order until the storage diagonal is available.
    if(deferred)deferred->emplace_back(i,gain);
    else {
      row.rhs-=f.sign*(next-mass)/g.volume[p];
      work.conductance[i].fixed+=gain;
    }
    mass=next;
    return gain>0.f && std::isfinite(gain) && std::isfinite(row.center) &&
           (deferred || (std::isfinite(row.rhs) && std::isfinite(work.conductance[i].fixed)));
  });
}

// The general pressure correction must leave -2 faces untouched. Apply
// exactly the same outward gain as in the matrix, including signed backflow.
template<class View, class Boundary, class Grid>
bool update_impedance(View& a,const Boundary& bc,const Grid& g,
                      float* const* flux,const float* dp,const float* tail,
                      const RadiationBoundary& radiation) {
  std::size_t index=0;
  const auto* sound=a.f("sound");
  return impedance_faces(a,bc,g,[&](const ImpedanceFace& f) {
    const int p=f.owner;
    float gain=float(f.size/sound[p]);
    if(a.radiation_outlet) {
      if(index>=radiation.faces.size())return false;
      const auto& law=radiation.faces[index++];
      if(law.owner!=p || law.ghost!=f.ghost)return false;
      gain=law.slope;
    }
    const double delta=double(dp[p])+(tail ? tail[p] : 0.f);
    float& mass=flux[f.axis][f.right];
    mass=float(mass+f.sign*gain*delta);
    return std::isfinite(mass);
  });
}

// Reconstruct only the normal component on the exterior ghost after the
// velocity patch pass. The pressure-corrected face flux remains authoritative.
template<class View, class Boundary, class Grid>
bool commit_impedance(View& a,const Boundary& bc,const Grid& g,
                      float* const* flux,bool trace) {
  auto* u=a.f("f");
  const typename Grid::Views velocity{u,u+a.n,u+2*a.n};
  const typename Grid::Views vertex{a.f("xv"),a.f("yv"),a.f("zv")};
  const auto* mid=a.f("rhobar");
  const auto* sound=a.radiation_outlet?a.f("sound"):nullptr;
  double net=0.,reverse=0.,error=0.,area=0.,back_area=0.;
  std::size_t index=0;
  const bool ok=impedance_faces(a,bc,g,[&](const ImpedanceFace& f) {
    const int d=f.axis, l=f.left;
    const double w=f.ghost==l ? g.weight[d][l] : 1.-g.weight[d][l];
    const double rho=g.interpolate(d,l,mid);
    const double den=w*rho*f.size*f.size;
    if (!(den>0. && std::isfinite(den))) return false;
    const double target=flux[d][f.right];
    // This boundary assumes one incoming acoustic characteristic.
    // Reject an unsupported face on every rank, never clip its flux.
    if(sound) {
      double c=sound[f.owner];
      if(a.isentropic_outlet){
        if(index>=a.outlet_sound.size() || a.outlet_sound[index].first!=f.owner)return false;
        c=a.outlet_sound[index++].second;
      }
      if(!(std::abs(target)<rho*f.size*c))return false;
    }
    auto mass=[&] { return g.predict(d,l,vertex,velocity,velocity,mid).mass; };
    const double scale=(target-mass())/den;
    for (int i=0;i<3;++i) {
      float& value=u[f.ghost+i*a.n];
      value=float(value+scale*f.area[i]);
    }
    const double rebuilt=mass();
    net+=f.sign*target;
    reverse+=std::min(0.,f.sign*target);
    if(trace && (a.mean_outlet || a.radiation_outlet)) {
      area+=f.size;
      if(f.sign*target<0.)back_area+=f.size;
    }
    error+=std::abs(rebuilt-target);
    return std::isfinite(rebuilt);
  });
  if (!ok) return false;
  if (trace) {
    const float sum=a.sum(float(net)), back=a.sum(float(reverse)), l1=a.sum(float(error));
    if(a.mean_outlet || a.radiation_outlet) {
      const float open=a.sum(float(area)), reversed=a.sum(float(back_area));
      if(!a.rank)std::printf("IMPEDANCE mass_kg_s=%.12g reverse_kg_s=%.12g L1=%.12g "
                             "area_m2=%.12g reverse_area_m2=%.12g\n",
                             double(sum),double(back),double(l1),double(open),double(reversed));
    } else if(!a.rank) {
      std::printf("IMPEDANCE mass_kg_s=%.12g reverse_kg_s=%.12g L1=%.12g\n",
                  double(sum),double(back),double(l1));
    }
  }
  return true;
}

}  // namespace hundun::detail
