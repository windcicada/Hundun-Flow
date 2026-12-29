// SPDX-License-Identifier: Apache-2.0
#include "io_combustor_detail.hpp"
#include "io_case_json_detail.hpp"
#include "app_identity_detail.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <stdexcept>

namespace hundun::detail::combustor {
namespace {
using namespace case_input;

GasProfile settings(yyjson_val* v,const Setup& s) {
  GasProfile p;
  const auto stream=string_value(v,"stream"),blend=string_value(v,"blend");
  if(!object_has_exact_keys(v,{"stream","blend","temperature_k","center_m","axis",
                               "radius_m","width_m"}) ||
     !stream || !s.streams.count(std::string(*stream)) ||
     !blend || (*blend!="mass_fraction" && *blend!="equivalence_ratio") ||
     !parse_real3(yyjson_obj_get(v,"center_m"),p.center) ||
     !parse_real3(yyjson_obj_get(v,"axis"),p.axis) ||
     !finite_real(yyjson_obj_get(v,"temperature_k"),p.temperature) ||
     p.temperature<s.thermo.minimum_temperature || p.temperature>s.thermo.maximum_temperature ||
     !finite_real(yyjson_obj_get(v,"radius_m"),p.radius) || p.radius<0. ||
     !finite_real(yyjson_obj_get(v,"width_m"),p.width) || p.width<=0.)
    throw std::invalid_argument("invalid initial_profile geometry, stream, blend or temperature");
  const double norm=std::hypot(p.axis.x,p.axis.y,p.axis.z);
  if(!(norm>0.) || !std::isfinite(norm))
    throw std::invalid_argument("initial_profile requires a nonzero axis");
  p.axis={p.axis.x/norm,p.axis.y/norm,p.axis.z/norm};
  p.stream=std::string(*stream);
  p.equivalence=*blend=="equivalence_ratio";
  if(p.equivalence && (!s.premixes.count(p.stream) ||
                       s.premixes.at(p.stream).oxidizer!=s.initial.stream))
    throw std::invalid_argument("initial_profile needs a premix with the initial oxidizer");
  return p;
}

// Distance to the central circle. Radius zero gives a spherical kernel.
double weight(const GasProfile& p,Real3 point) {
  const Real3 r{point.x-p.center.x,point.y-p.center.y,point.z-p.center.z};
  const auto& a=p.axis;
  const double h=r.x*a.x+r.y*a.y+r.z*a.z;
  const double radial=std::hypot(r.x-h*a.x,r.y-h*a.y,r.z-h*a.z);
  const double x=h/p.width, y=(radial-p.radius)/p.width;
  const double t=std::max(0.,1.-.25*(x*x+y*y));
  return t*t*t*t;
}

struct Axis {
  std::vector<double> center,width;
  Axis(const CartesianMeshSpec& m,unsigned d) {
    const auto n=d==0?m.exact_cells.x:d==1?m.exact_cells.y:m.exact_cells.z;
    auto coord=[d](Real3 p) {return d==0?p.x:d==1?p.y:p.z;};
    const double lo=coord(m.lower),hi=coord(m.upper);
    double last=lo;
    for(int i=1;i<=n;++i) {
      const double next=m.kind==GeometryKind::runtime_axes_v1 ?
          double(m.runtime_faces[d][i]) : i==n ? hi : lo+(hi-lo)*(double(i)/n);
      center.push_back(.5*(next+last));
      width.push_back(next-last);
      last=next;
    }
  }
};

void write_row(std::ofstream& out,std::vector<double>& row) {
  static_assert(sizeof(double)==8 && std::numeric_limits<double>::is_iec559);
  const std::uint16_t one=1;
  if(*reinterpret_cast<const unsigned char*>(&one)!=1) {
    for(auto& v:row) {
      auto* data=reinterpret_cast<unsigned char*>(&v);
      std::reverse(data,data+8);
    }
  }
  out.write(reinterpret_cast<const char*>(row.data()),std::streamsize(row.size()*8));
}

}  // namespace

// Create the same x-fast SI records accepted by both native field readers.
// No solver-specific species indices, reaction models or time history enter.
void prepare_profile(yyjson_val* spec,const Path& stage,const CartesianMeshSpec& mesh,
                     Setup& s,GasMechanism& gas) {
  if(s.spray || s.hierarchy.block_cells || !s.regions.empty() || !s.field.digest.empty())
    throw std::invalid_argument("use initial_profile alone with fixed-grid gas");
  auto& profile=s.profile.emplace(settings(spec,s));
  const auto* mix=profile.equivalence?&s.premixes.at(profile.stream):nullptr;
  const auto& initial=s.initial;
  const auto& y0=s.streams.at(initial.stream).mass;
  const auto& y1=s.streams.at(mix?mix->fuel:profile.stream).mass;
  const auto ns=s.names.size()-1;
  const auto n=mesh.exact_cells;
  const Axis x(mesh,0),y(mesh,1),z(mesh,2);
  const auto u=initial.velocity;
  const double kinetic=.5*(u.x*u.x+u.y*u.y+u.z*u.z);
  const std::size_t width=7+ns;
  std::vector<double> row(std::size_t(n.x)*width);
  std::vector<char> wet(n.x,1);
  std::ifstream mask;
  if(!s.marker_digest.empty()) {
    mask.exceptions(std::ios::badbit|std::ios::failbit);
    mask.open(stage/"fluid.d",std::ios::binary);
  }
  const auto file=stage/"initial.gas";
  std::ofstream out;
  out.exceptions(std::ios::badbit|std::ios::failbit);
  out.open(file,std::ios::binary);
  long double mass=0.,energy=0.;
  std::array<long double,6> outward{};
  for(int k=0;k<n.z;++k) for(int j=0;j<n.y;++j) {
    if(mask.is_open()) mask.read(wet.data(),n.x);
    std::fill(row.begin(),row.end(),0.);
    const double yz=y.width[j]*z.width[k];
    for(int i=0;i<n.x;++i) {
      if(!wet[i]) continue;
      auto* a=row.data()+std::size_t(i)*width;
      const double w=weight(profile,{x.center[i],y.center[j],z.center[k]});
      a[0]=initial.pressure;
      a[1]=initial.temperature+w*(profile.temperature-initial.temperature);
      a[2]=u.x; a[3]=u.y; a[4]=u.z;
      double h=s.startup.enthalpy;
      a[5]=s.startup.density;
      if(w>0.) {
        ++profile.active;
        profile.peak=std::max(profile.peak,w);
        const double fraction=mix?w*mix->phi/(mix->stoich_ratio+w*mix->phi):w;
        for(std::size_t l=0;l<ns;++l) a[l+7]=(1.-fraction)*y0[l]+fraction*y1[l];
        portable::GasSample q;
        if(!gas.sample(a[0],a[1],{a+7,ns},q))
          throw std::invalid_argument("initial_profile outside the gas model");
        a[5]=q.density_kg_per_m3;
        h=q.enthalpy_j_per_kg;
      } else std::copy_n(y0.data(),ns,a+7);
      a[6]=a[5]*(h+kinetic)-a[0];
      const double dv=x.width[i]*yz;
      mass+=a[5]*dv;
      energy+=a[6]*dv;
      if(i==0) outward[0]-=a[5]*u.x*yz;
      if(i==n.x-1) outward[1]+=a[5]*u.x*yz;
      if(j==0) outward[2]-=a[5]*u.y*x.width[i]*z.width[k];
      if(j==n.y-1) outward[3]+=a[5]*u.y*x.width[i]*z.width[k];
      if(k==0) outward[4]-=a[5]*u.z*x.width[i]*y.width[j];
      if(k==n.z-1) outward[5]+=a[5]*u.z*x.width[i]*y.width[j];
    }
    write_row(out,row);
  }
  out.close();
  if(!profile.active || !(mass>0.) || !std::isfinite(double(mass)) || !std::isfinite(double(energy)))
    throw std::invalid_argument("no resolved initial_profile or invalid gas inventory");
  s.startup.mass_kg=double(mass);
  s.startup.outward_kg_s=0.;
  for(unsigned f=0;f<6;++f) if(s.faces[f].kind==Port::pressure_outlet) {
    s.faces[f].reference_kg_s=double(outward[f]);
    s.startup.outward_kg_s+=s.faces[f].reference_kg_s;
  }
  RuntimeSha256Digest digest{};
  if(!runtime_sha256_file(file,digest)) throw std::runtime_error("cannot identify initial gas");
  s.field.digest=digest.data();
  s.field.energy=double(energy);
}

}  // namespace hundun::detail::combustor
