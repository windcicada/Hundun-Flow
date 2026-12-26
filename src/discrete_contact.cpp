// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn
#include "supersonic_face_detail.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace hundun {
namespace {

// Numerical agreement, not a pressure limiter. Lack of a common pair of
// equilibrium end states leaves the face to the ordinary Riemann solver.
constexpr double kAgreement = 2.e-10;

double partial(const GasFace& q, std::size_t i) noexcept {
  return i == q.fractions.size ? q.density : q.density*q.fractions.data[i];
}

double blend(double l, double r, double w) noexcept {
  if (w <= 0.) return l;
  if (w >= 1.) return r;
  return (1.-w)*l + w*r;
}

bool equilibrium(const GasFace& l, const GasFace& r,unsigned axis) noexcept {
  if (axis>=3 || !(l.pressure_pa>0. && r.pressure_pa>0. && l.density>0. && r.density>0.) ||
      l.fractions.size!=r.fractions.size ||
      (l.fractions.size && (!l.fractions.data || !r.fractions.data))) return false;
  const double p = std::max(l.pressure_pa,r.pressure_pa);
  const double a = std::max(l.sound_speed,r.sound_speed);
  if (!(std::abs(l.pressure_pa-r.pressure_pa) <= kAgreement*p)) return false;
  const double du=detail::component(l.velocity,axis)-detail::component(r.velocity,axis);
  return std::abs(du)<=kAgreement*a;
}

}  // namespace

bool resolve_contact(const GasFace& l, const GasFace& q, const GasFace& r,
                     unsigned axis, GasContact& split) noexcept {
  split = {};
  if (!equilibrium(l,r,axis) || !(q.density>0.) || q.fractions.size!=l.fractions.size ||
      (q.fractions.size && !q.fractions.data)) return false;
  const std::size_t n=l.fractions.size;
  const double mass=std::max(l.density,r.density);
  // Use the best-conditioned density jump. The SAME volume fraction must
  // reproduce all partial densities, the three momenta and total energy.
  double jump{};
  std::size_t index{};
  for(std::size_t k=0;k<=n;++k) {
    const double delta=partial(r,k)-partial(l,k);
    if(std::abs(delta)>std::abs(jump)) { jump=delta; index=k; }
  }
  double w{};
  if (std::abs(jump)>std::sqrt(kAgreement)*mass) {
    w=(partial(q,index)-partial(l,index))/jump;
  } else {
    // A slip line may have identical partial densities. In the frame
    // of the left state the tangential momentum is f*rho_R*(v_R-v_L).
    double shear{};
    unsigned tangent{};
    for(unsigned d=0;d<3;++d) if(d!=axis) {
      const double dv=detail::component(r.velocity,d)-detail::component(l.velocity,d);
      if(std::abs(dv)>std::abs(shear)) { shear=dv;tangent=d; }
    }
    if(!(std::abs(shear)>std::sqrt(kAgreement)*std::max(l.sound_speed,r.sound_speed))) return false;
    const double dv=detail::component(q.velocity,tangent)-detail::component(l.velocity,tangent);
    w=(q.density*dv)/(r.density*shear);
  }
  if (!(w>=-kAgreement && w<=1.+kAgreement)) return false;
  const double f=std::clamp(w,0.,1.);
  double defect{};
  auto matches=[&](double x,double y,double z,double scale) {
    const double e=std::abs(z-blend(x,y,f))/scale;
    defect=std::max(defect,e);
    return e<=kAgreement;
  };
  for(std::size_t k=0;k<=n;++k)
    if(!matches(partial(l,k),partial(r,k),partial(q,k),mass)) return false;
  for(unsigned d=0;d<3;++d)
    if(!matches(l.density*detail::component(l.velocity,d),
                r.density*detail::component(r.velocity,d),
                q.density*detail::component(q.velocity,d),
                mass*std::max(l.sound_speed,r.sound_speed))) return false;
  if(!matches(l.energy_density,r.energy_density,q.energy_density,
              std::max({std::abs(l.energy_density),std::abs(r.energy_density),
                        l.pressure_pa,r.pressure_pa}))) return false;
  split={f,blend(l.pressure_pa,r.pressure_pa,f),
           blend(l.temperature_k,r.temperature_k,f),defect};
  return true;
}

bool detail::sweep_contact(const GasStencil& line,double dt,GasFlux& flux,
                           double& pressure) noexcept {
  if(line.cells.size!=6 || line.left!=2 || !(dt>0.)) return false;
  const auto* q=line.cells.data;
  const auto& l=q[0];
  const auto& r=q[5];
  if (!equilibrium(l,r,line.axis)) return false;
  // A single jump and two plateaux. A smooth ramp, a shock or interacting
  // fronts cannot use the exact space-time flux. Use the step-start stencil
  // even at intermediate RK stages, since the flux already integrates dt.
  double right[6]{0.,0.,0.,0.,0.,1.};
  unsigned mixed{};
  for(unsigned j=1;j<5;++j) {
    GasContact split;
    if(!resolve_contact(l,q[j],r,line.axis,split)) return false;
    right[j]=split.right_volume;
    if(right[j]+kAgreement<right[j-1]) return false;
    if(right[j]>kAgreement && right[j]<1.-kAgreement && ++mixed>1) return false;
  }
  const auto axis=line.axis;
  const auto interior=[&](int i) {
    return right[i]>kAgreement && right[i]<1.-kAgreement;
  };
  const int il=interior(2)?1:2, ir=interior(3)?4:3;
  const auto& lo=q[il];
  const auto& hi=q[ir];
  // Even a plateau has acoustic characteristics in both directions. Use
  // their common contact speed and traction on both sides of a cut cell.
  const double zl=lo.density*lo.sound_speed, zr=hi.density*hi.sound_speed;
  const double ul=component(lo.velocity,axis), ur=component(hi.velocity,axis);
  const double u=ul+((lo.pressure_pa-hi.pressure_pa)+zr*(ur-ul))/(zl+zr);
  const double star=lo.pressure_pa+zl*(ul-u);
  if(!(star>0. && std::isfinite(star)))return false;
  const bool forward=u>=0.;
  const int donor=forward?2:3;
  const int sign=forward?1:-1;
  const auto& cell=q[donor];
  const auto& behind=forward?lo:hi;
  const auto& ahead=forward?hi:lo;
  const double distance=std::abs(u)*dt/line.spacing;
  if(!(distance<1.)) return false;
  const double leading=forward?right[donor]:1.-right[donor];
  // An uncut donor sends its own state. Otherwise the leading subcell exits
  // first. If the contact crosses this face, integrate both residence times.
  const bool cut=leading>kAgreement && leading<1.-kAgreement;
  const auto& a=cut?behind:cell;
  const auto& b=cut?ahead:cell;
  double w=cut && distance>0.?std::min(1.,leading/distance):0.;
  if(cut && distance>0.) {
    // Do not remove more of any constituent than the donor contains.
    // Leave roundoff in the donor by limiting the common transit fraction,
    // never by clipping a species or changing the recipient's energy.
    const double safety=1.-64.*std::numeric_limits<double>::epsilon();
    // Use the same contact speed as in the advective flux, including
    // its acoustic contribution.
    auto limit=[&](double c,double ac,double bc) {
      const double spend=distance*(bc-ac);
      if(spend>0.)w=std::min(w,std::max(0.,safety*c/spend));
    };
    double rest=cell.density,ra=a.density,rb=b.density;
    for(std::size_t k=0;k<flux.species.size;++k) {
      const double c=partial(cell,k),ac=partial(a,k),bc=partial(b,k);
      limit(c,ac,bc);
      rest-=c;ra-=ac;rb-=bc;
    }
    limit(rest,ra,rb);
  }
  const double ma=u*a.density, mb=u*b.density;
  flux.mass=blend(ma,mb,w);
  auto momentum=[&](unsigned d) {
    return blend(ma*component(a.velocity,d),mb*component(b.velocity,d),w)+(d==axis?star:0.);
  };
  flux.momentum={momentum(0),momentum(1),momentum(2)};
  flux.energy=blend(u*a.energy_density,u*b.energy_density,w)+u*star;
  for(std::size_t k=0;k<flux.species.size;++k)
    flux.species.data[k]=blend(ma*a.fractions.data[k],mb*b.fractions.data[k],w);
  flux.left_speed=std::min(ul-lo.sound_speed,ur-hi.sound_speed);
  flux.right_speed=std::max(ul+lo.sound_speed,ur+hi.sound_speed);
  flux.fallback=GasFallback::none;
  pressure=star;
  return true;
}
}  // namespace hundun
