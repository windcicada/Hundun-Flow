// SPDX-License-Identifier: Apache-2.0
#include "discrete_material_detail.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <utility>

namespace hundun::detail {
namespace {
using Position=std::array<double,3>;
constexpr double tol=256.*std::numeric_limits<double>::epsilon();

Position delta(Position a,Position b) {
  return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};
}
double dot(Position a,Position b) {
  return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
Position cross(Position a,Position b) {
  return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
bool unit(Position& a) {
  const double length=std::sqrt(dot(a,a));
  if(length<=tol) return false;
  for(auto& x:a) x/=length;
  return true;
}

// Add an outside point to a convex polygon or polyhedron. In a plane
// the horizon consists of vertices, in 3D it consists of edges.
struct Facet {
  std::size_t a,b,c;
  Position normal;
};
std::vector<Facet> supports(const std::vector<Position>& v) {
  std::vector<Facet> faces;
  if(v.size()<3) return faces; // two feeds already have a common scalar slope
  auto farthest=[&](auto distance) {
    std::size_t k{};
    for(std::size_t i=1;i<v.size();++i) if(distance(v[i])>distance(v[k])) k=i;
    return k;
  };
  const auto b=farthest([&](Position x) {auto d=delta(x,v[0]);return dot(d,d);});
  Position axis=delta(v[b],v[0]);
  if(!unit(axis)) return faces;
  const auto c=farthest([&](Position x) {auto n=cross(axis,delta(x,v[0]));return dot(n,n);});
  Position normal=cross(axis,delta(v[c],v[0]));
  if(!unit(normal)) return faces;
  auto height=[&](Position x) {return std::abs(dot(normal,delta(x,v[0])));};
  const auto d=farthest(height);
  const bool flat=height(v[d])<=tol;
  Position inside{};
  for(int i=0;i<3;++i) inside[i]=(v[0][i]+v[b][i]+v[c][i]+v[d][i])*.25;
  auto add=[&](std::size_t i,std::size_t j,std::size_t k) {
    auto n=cross(delta(v[j],v[i]),flat?normal:delta(v[k],v[i]));
    if(!unit(n)) return;
    if(dot(n,delta(inside,v[i]))<0.) for(auto& x:n) x=-x;
    faces.push_back({i,j,k,n});
  };
  if(flat) {
    add(0,b,0); add(b,c,0); add(c,0,0);
  } else {
    add(0,b,c); add(0,b,d); add(0,c,d); add(b,c,d);
  }
  for(std::size_t i=1;i<v.size();++i) {
    if(i==b || i==c || (!flat && i==d)) continue;
    std::map<std::pair<std::size_t,std::size_t>,unsigned> edges;
    auto visible=[&](const Facet& f) {
      if(dot(f.normal,delta(v[i],v[f.a]))>=-tol) return false;
      if(flat) {
        ++edges[{f.a,f.a}]; ++edges[{f.b,f.b}];
      } else {
        ++edges[std::minmax(f.a,f.b)]; ++edges[std::minmax(f.b,f.c)];
        ++edges[std::minmax(f.c,f.a)];
      }
      return true;
    };
    faces.erase(std::remove_if(faces.begin(),faces.end(),visible),faces.end());
    for(const auto& [e,n]:edges) if(n==1) {
      if(flat) add(e.first,i,0);
      else add(e.first,e.second,i);
    }
  }
  if(flat) {
    faces.push_back({0,b,c,normal});
    for(auto& x:normal) x=-x;
    faces.push_back({0,b,c,normal});
  }
  return faces;
}
}  // namespace

void MaterialBounds::prepare(const std::vector<MaterialPoint>& feeds) {
  planes.clear();
  Position scale{1.,1.,1.};
  std::vector<Position> points;
  for(auto q:feeds) {
    points.push_back({q.gas,q.thermal,q.sensible});
    for(int k=0;k<3;++k) scale[k]=std::max(scale[k],std::abs(points.back()[k]));
  }
  for(auto& p:points) for(int k=0;k<3;++k) p[k]/=scale[k];
  std::sort(points.begin(),points.end());
  points.erase(std::unique(points.begin(),points.end()),points.end());
  for(const auto& f:supports(points)) {
    auto n=f.normal;
    if(std::abs(n[2])<=tol) n[2]=0.;
    double offset=-dot(n,points[f.a]);
    for(auto p:points) offset=std::max(offset,-dot(n,p));
    planes.push_back({offset,n[0]/scale[0],n[1]/scale[1],n[2]/scale[2]});
  }
  low.reserve(2+planes.size());
  high.reserve(2+planes.size());
  heat.reserve(planes.size());
}

double MaterialBounds::allowance(Plane p,const MaterialCell& back,
                                 const MaterialCell& center,const MaterialCell& ahead) {
  auto slack=[&](const MaterialCell& state) {
    const auto z=state.point;
    return state.rho*(p.mass+p.gas*z.gas+p.thermal*z.thermal+p.energy*z.sensible);
  };
  const double value=slack(center);
  return value-std::min({0.,slack(back),value,slack(ahead)})+tol*center.rho;
}

// Keep the largest feasible fraction t of the reconstructed species
// increments. Only the contact part x of d(rho) may change. Pressure,
// velocity, and the associated acoustic density increment stay intact.
// Each support gives |a*x + b*t + d*j| <= radius for a symmetric pair
// of traces. j is the material part of rho_f * (s_f - s_center).
bool MaterialBounds::limit(const MaterialCell& back,const MaterialCell& center,
                           const MaterialCell& ahead,double wave,double density,
                           double extent,double composition,MaterialSlope& out) {
  const double rho=center.rho,original=rho+wave+density;
  const auto q=center.point;
  double t=1.;
  low.clear(); high.clear(); heat.clear();
  low.push_back({std::min(0.,extent),0.});
  high.push_back({std::max(0.,extent),0.});
  // Do not amplify a mass-fraction slope on either side of this donor.
  low.push_back({-rho-wave,original});
  high.push_back({rho-wave,original-2.*rho});
  auto impose=[&](double a,double b,double radius) {
    if(std::abs(a)*rho<=tol*radius) {
      if(b) t=std::min(t,radius/std::abs(b));
    } else {
      low.push_back({-radius/std::abs(a),-b/a});
      high.push_back({radius/std::abs(a),-b/a});
    }
  };
  for(auto p:planes) {
    const double room=allowance(p,back,center,ahead);
    const double a=p.mass+p.gas*q.gas+p.energy*q.sensible;
    const double b=p.gas*composition;
    if(!p.energy) impose(a,b,room);
    else heat.push_back({a/p.energy,b/p.energy,room/std::abs(p.energy)});
  }
  // Eliminate j by adding just the pairs of conflicting bounds met
  // along the way. At t=0, x=j=0 is feasible for every donor.
  auto value=[&](Line f) {return f.base+f.slope*t;};
  auto less=[&](Line a,Line b) {return value(a)<value(b);};
  const auto n=heat.size();
  for(std::size_t attempt=0;attempt<=(n?n*(n-1)/2:0);++attempt) {
    double x{};
    for(std::size_t step=0;;++step) {
      const auto l=*std::max_element(low.begin(),low.end(),less);
      const auto h=*std::min_element(high.begin(),high.end(),less);
      if(value(l)<=value(h)+tol*rho) {
        x=std::max(value(l),std::min(density,value(h)));
        break;
      }
      if(step>low.size()+high.size() || !(l.slope>h.slope)) return false;
      t=std::max(0.,(h.base-l.base)/(l.slope-h.slope));
    }
    double lo=-std::numeric_limits<double>::infinity(),hi=-lo;
    Slab lower{},upper{};
    for(const auto& s:heat) {
      const double at=-s.density*x-s.fraction*t;
      if(at-s.radius>lo) {lo=at-s.radius;lower=s;}
      if(at+s.radius<hi) {hi=at+s.radius;upper=s;}
    }
    if(lo<=hi+tol*rho*std::max(q.thermal,std::abs(q.sensible))) {
      out={x,t,lo,std::max(lo,hi)};
      return true;
    }
    impose(upper.density-lower.density,upper.fraction-lower.fraction,
           lower.radius+upper.radius);
  }
  return false;
}

// The admissible weights form a convex polygon including (0,0).
// Cut by one bound a*x+b*y<=c, retaining the segments on its interior.
void MaterialBounds::bound(double a,double b,double c) {
  if(polygon.empty()) return;
  vertices.clear();
  auto distance=[&](ContactPair p) {return a*p.back+b*p.ahead-c;};
  auto prev=polygon.back();
  double u=distance(prev);
  for(auto curr:polygon) {
    const double v=distance(curr);
    if((u>0. && v<0.) || (u<0. && v>0.)) {
      const double t=u/(u-v);
      vertices.push_back({prev.back+t*(curr.back-prev.back),prev.ahead+t*(curr.ahead-prev.ahead)});
    }
    if(v<=0.) vertices.push_back(curr);
    prev=curr; u=v;
  }
  polygon.swap(vertices);
}

void MaterialBounds::start_pair(ContactPair density,double wave,double rho,double extent) {
  polygon={{0.,0.},{1.,0.},{1.,1.},{0.,1.}};
  bound(density.back,density.ahead,std::max(0.,extent));
  bound(-density.back,-density.ahead,std::max(0.,-extent));
  slopes=density;
  plus=rho+wave;
  minus=rho-wave;
}

void MaterialBounds::species(ContactPair partial,double low,double high) {
  // Bound both traces in the specified composition interval. Account
  // for the new density on each side, also for the dependent species.
  const auto [x,y]=slopes;
  const auto [a,b]=partial;
  bound(a-high*x,b-high*y,high*plus);
  bound(-a-low*x,-b-low*y,low*plus);
  bound(-a+high*x,-b+high*y,high*minus);
  bound(a+low*x,b+low*y,low*minus);
}

ContactPair MaterialBounds::finish_pair(const MaterialCell& back,const MaterialCell& center,
                                        const MaterialCell& ahead,ContactJump l,ContactJump r) {
  for(auto p:planes) {
    const double room=allowance(p,back,center,ahead);
    const double a=p.mass+p.gas*center.point.gas+p.energy*center.point.sensible;
    auto difference=[&](ContactJump q) {return a*q.density+p.gas*q.gas+p.energy*q.energy;};
    const double x=difference(l),y=difference(r);
    bound(x,y,room);
    bound(-x,-y,room);
  }
  // Orthogonal projection of the centered MUSCL coefficients.
  ContactPair target{.25,.25},best{};
  if(polygon.empty()) return best;
  double distance=.125;
  auto p=polygon.back();
  bool inside=polygon.size()>=3;
  double area{};
  for(auto q:polygon) {
    const double dx=q.back-p.back,dy=q.ahead-p.ahead;
    const double x=target.back-p.back,y=target.ahead-p.ahead;
    if(dx*y-dy*x<0.) inside=false;
    area+=p.back*q.ahead-p.ahead*q.back;
    const double norm=dx*dx+dy*dy;
    const double t=norm?std::clamp((x*dx+y*dy)/norm,0.,1.):0.;
    const double d=(x-t*dx)*(x-t*dx)+(y-t*dy)*(y-t*dy);
    if(d<distance) {distance=d;best={p.back+t*dx,p.ahead+t*dy};}
    p=q;
  }
  return inside && area>tol?target:best;
}
}  // namespace hundun::detail
