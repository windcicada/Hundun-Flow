// SPDX-License-Identifier: Apache-2.0
#include "supersonic_sweep_detail.hpp"
#include "supersonic_face_detail.hpp"
#include "mpi_supersonic_detail.hpp"

#include <algorithm>
#include <cmath>

namespace hundun::detail {
namespace {

bool smooth_normal(const GasFace* const* q,std::size_t ns) noexcept {
  for(int i:{0,1}) {
    TenoSensor v;
    auto add=[&](auto field,double scale) {
      double f[5];
      for(int j=0;j<5;++j) f[j]=field(*q[i+j]);
      v.add(f,scale);
    };
    add([](const GasFace& s){return s.density;},q[i+2]->density);
    add([](const GasFace& s){return s.pressure_pa;},q[i+2]->pressure_pa);
    for(unsigned d=0;d<3;++d)
      add([&](const GasFace& s){return component(s.velocity,d);},q[i+2]->sound_speed);
    for(std::size_t k=0;k<ns;++k)
      add([&](const GasFace& s){return s.fractions.data[k];},1.);
    if(v.mask()!=7) return false;
  }
  return true;
}

// Faces are indexed by their left cell. Store the central sixth-order
// face average W and F(W). For a paired record of width 2w, slot w is a
// positive sound-speed scale or zero for invalid stencils. Mass flux
// is linear and needs no transverse correction.
bool central(const GasFace* const* q,std::size_t ns,double* u) noexcept {
  const auto trace=[&](auto field) {
    const double b=field(*q[2]);
    return b+((field(*q[0])-b)+(field(*q[5])-b)
                -8.*((field(*q[1])-b)+(field(*q[4])-b))
                +37.*(field(*q[3])-b))/60.;
  };
  if(!smooth_normal(q,ns)) return false;
  u[0]=trace([](const GasFace& v){return v.density;});
  for(unsigned k=0;k<3;++k)
    u[k+1]=trace([&](const GasFace& v){return v.density*component(v.velocity,k);});
  u[4]=trace([](const GasFace& v){return v.energy_density;});
  for(std::size_t k=0;k<ns;++k)
    u[k+5]=trace([&](const GasFace& v){return v.density*v.fractions.data[k];});
  return true;
}

bool physical(const SupersonicGas& gas,double* u,unsigned d,Span<double> scratch,
              double hint,double* out) noexcept {
  GasConserved state{u[0],{u[1],u[2],u[3]},u[4],{u+5,scratch.size}};
  GasRecovery recovered;
  recovered.primitive.fractions=scratch;
  if(!gas.recover(state,recovered,hint)) return false;
  const auto p=recovered.primitive.pressure_pa;
  const auto un=u[1+d]/u[0];
  for(std::size_t k=1;k<5+scratch.size;++k) out[k]=un*u[k];
  out[1+d]+=p;
  out[4]+=un*p;
  return true;
}

}  // namespace

// Tensor product of sixth-order conversions on a Cartesian mesh.
// P = I - D2/24 + 3 D4/640, A = I + D2/24 - 17 D4/5760.
// D2 and D4 are centered, unscaled second and fourth differences.
// Copy a complete row before replacing it, including for local wraps.
Status GasSweep::convert_faces(unsigned d,bool to_point) noexcept {
  const auto n=grid.cells;
  const auto base=line_at(d,0);
  if(base.count==1) return {};
  const auto rows=std::size_t(n.x)*n.y*n.z/base.count;
  const auto w=5+flux.species.size;
  const auto width=to_point?2*w:w;
  const auto flag=to_point?w:0;
  if(base.lower || base.upper) {
    auto status=grid.exchange->planes(d,rows,width,quadrature);
    if(!status) return status;
  }
  for(std::size_t row=0;row<rows;++row) {
    auto line=line_at(d,row);
    for(int i=0;i<line.count;++i) {
      auto* b=line_work+width*i;
      b[flag]=0.;
      if(!line.periodic && ((!line.lower && i<2) || (!line.upper && i+2>=line.count))) continue;
      const double* a[5]{};
      bool valid=true;
      for(int j=0;j<5;++j) {
        a[j]=quadrature+width*line.at(i+j-2);
        if(!a[j][flag]) { valid=false; break; }
      }
      if(!valid) continue;
      TenoSensor sensor;
      for(std::size_t k=0;k<width;++k) {
        if(k==flag) continue;
        const double f[]{a[0][k],a[1][k],a[2][k],a[3][k],a[4][k]};
        if(to_point && k<w) {
          const auto speed=a[2][flag];
          sensor.add(f,a[2][0]*(k==4?speed*speed:k>=1 && k<=3?speed:1.));
        }
        const double d2=(f[1]-f[2])+(f[3]-f[2]);
        const double d4=(f[0]-f[2])+(f[4]-f[2])-4.*d2;
        b[k]=to_point ? f[2]-d2/24.+3.*d4/640. : f[2]+d2/24.-17.*d4/5760.;
      }
      b[flag]=(!to_point || sensor.mask()==7)?a[2][flag]:0.;
    }
    for(int i=0;i<line.count;++i)
      std::copy_n(line_work+i*width,width,quadrature+width*line.at(i));
  }
  return {};
}

Status GasSweep::integrate_faces(unsigned d) noexcept {
  const auto n=grid.cells;
  const auto count=std::size_t(n.x)*n.y*n.z;
  const auto rows=count/line_at(d,0).count;
  const auto w=5+flux.species.size;
  for(std::size_t row=0;row<rows;++row) {
    const auto line=line_at(d,row);
    for(int i=0;i<line.count;++i) {
      double* u=quadrature+2*w*line.at(i);
      u[w]=0.;
      if(!line.full(i)) continue;
      const GasFace* q[6];
      for(int j=0;j<6;++j) q[j]=cells+line.at(i+j-2);
      if(central(q,w-5,u) && physical(gas,u,d,yl,q[2]->temperature_k,u+w)) u[w]=q[2]->sound_speed;
    }
  }
  for(unsigned t=0;t<3;++t) if(t!=d) {
    const auto s=convert_faces(t,true);
    if(!s) return s;
  }
  // Add A[F(P W) - P F(W)] to the normal TENO flux. Subtracting the
  // transformed flux inside A annihilates any linear component exactly
  // (up to rounding) and leaves the normal LF dissipation unchanged.
  auto* point=stencil_work.data;
  for(std::size_t i=0;i<count;++i) {
    auto* u=quadrature+2*w*i;
    auto* delta=quadrature+w*i;
    const bool valid=u[w] && physical(gas,u,d,yl,cells[i].temperature_k,point);
    delta[0]=valid?1.:0.;
    if(valid) for(std::size_t k=1;k<w;++k) delta[k]=point[k]-u[w+k];
  }
  for(unsigned t=0;t<3;++t) if(t!=d) {
    const auto s=convert_faces(t,false);
    if(!s) return s;
  }
  return {};
}

}  // namespace hundun::detail
