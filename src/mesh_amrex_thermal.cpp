// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_pdf_detail.hpp"
#include "discrete_trace_detail.hpp"
#include "supersonic_sweep_detail.hpp"

#include <AMReX_MultiFabUtil.H>
#include <AMReX_ParallelDescriptor.H>
#include <algorithm>
#include <cmath>
#include <limits>

namespace hundun::detail {
namespace {
double internal(const GasFace& q) {
  return q.energy_density-q.density*point::kinetic_energy(q.velocity);
}
// Specific internal energy minus its tangent in (Y, p/rho) at the donor.
// This removes every linear species offset and the leading acoustic term.
// On a two-feed contact the remaining specific energy and each Y are
// affine in the same feed mass fraction, even for variable heat capacity.
double departure(const ThermodynamicsPlan& plan,const GasFace& donor,const GasFace& q) {
  const double dt=q.temperature_k-donor.temperature_k;
  if(!dt) return 0.;
  double h{},cp{},r{};
  if(!plan.mixture_enthalpy(donor.temperature_k,q.fractions,h,cp,r))
    return std::numeric_limits<double>::quiet_NaN();
  return internal(q)/q.density-(h-r*donor.temperature_k)-r*dt/(donor.gamma-1.);
}
}  // namespace

// The linear coordinate removes species energy offsets before limiting.
// The stored and transported total energy still includes them all.
bool GasHierarchy::material_state(const GasFace& q,double extra,MaterialCell& state) const {
  const double w=q.pressure_pa/q.density;
  const double h=(internal(q)+extra)/q.density+w;
  double shifted{};
  if(!input.gas.thermo().transport_enthalpy_coordinate_from_h(h,q.fractions,shifted)) return false;
  state={q.density,{w/q.temperature_k,w,shifted-w}};
  return true;
}

bool GasHierarchy::prepare_thermal() {
  if(!input.amr.thermal_moment) return true;
  const auto ns=std::size_t(width-5);
  std::vector<MaterialPoint> feeds;
  std::vector<double> compositions;
  auto add=[&](const GasFace& face) {
    MaterialCell state{};
    if(!material_state(face,0.,state)) return false;
    feeds.push_back(state.point);
    if(ns) compositions.insert(compositions.end(),face.fractions.data,face.fractions.data+ns);
    return true;
  };
  for(const auto& region:input.regions) {
    GasRecovery q{};
    if(ns) q.primitive.fractions={scratch.data(),ns};
    if(!input.gas.recover(region.state,q) || !add(gas_face(region.state,q))) return false;
  }
  // Include prescribed streams and possible reservoir backflow.
  // Their subsequent physical expansion is handled on the local stencil.
  for(const auto& port:input.grid.ports)
    if(port.reference.density>0. && !add(port.reference)) return false;
  for(const auto& patch:input.patches) if(!add(patch.port.reference)) return false;
  if(feeds.size()<3) return true;
  bounds.prepare(feeds);
  // Test whether all prescribed Y_k are affine functions of R. If
  // not, one gas constant cannot identify the composition increments.
  auto fraction=[&](std::size_t i,int k) {return compositions[ns*i+k];};
  const auto ends=std::minmax_element(feeds.begin(),feeds.end(),
    [](auto a,auto b){return a.gas<b.gas;});
  const auto lo=ends.first-feeds.begin(),hi=ends.second-feeds.begin();
  const double span=feeds[hi].gas-feeds[lo].gas;
  for(std::size_t i=0;i<feeds.size();++i) {
    const double f=span>1.e-12*feeds[hi].gas?(feeds[i].gas-feeds[lo].gas)/span:0.;
    for(int k=0;k<width-5;++k) {
      const auto y=fraction(lo,k)+f*(fraction(hi,k)-fraction(lo,k));
      if(std::abs(y-fraction(i,k))>1.e-11) multi_material=true;
    }
  }
  return true;
}

// Correct only the material slope. Velocity, pressure and dp/c^2 keep
// their characteristic reconstruction. Work per unit mass along the
// acoustic displacement is p/rho * d(rho)/rho.
bool GasHierarchy::material_trace(const MeshBlock& view,const ax::IntVect& cell,
                                  int d,int sign,GasFace& face,Span<double> y,
                                  HeatRange& range) {
  const auto id=view.offset(tuple(cell)),stride=view.stride(d);
  const auto& q=traces[id];
  const auto& here=material[id];
  const auto& front=material[sign>0?id+stride:id-stride];
  const int lo=d==0?view.lower.x:d==1?view.lower.y:view.lower.z;
  const int n=d==0?view.extent.x:d==1?view.extent.y:view.extent.z;
  const bool edge=cell[d]==(sign>0?lo:lo+n-1);
  const auto& back=edge?here:material[sign>0?id-stride:id+stride];
  const double c2=q.sound_speed*q.sound_speed;
  auto contact=[&](const MaterialCell& v) {
    return v.rho-here.rho-(v.rho*v.point.thermal-q.pressure_pa)/c2;
  };
  const double left=-contact(back),right=contact(front);
  const double extent=left*right<=0.?0.:std::copysign(std::min(std::abs(left),std::abs(right)),left);
  const double wave=(face.pressure_pa-q.pressure_pa)/c2;
  const double density=face.density-here.rho-wave;
  const double mix=face.pressure_pa/face.temperature_k-face.density*here.point.gas;
  MaterialSlope slope{};
  bool flat=false;
  const auto& behind=traces[edge?id:sign>0?id-stride:id+stride];
  const auto& next=traces[sign>0?id+stride:id-stride];
  auto jump=[&](double l,double m,double r) {
    return ContactPair{back.rho*(m-l),front.rho*(r-m)};
  };
  auto species=[&](std::size_t k) {
    return jump(behind.fractions.data[k],q.fractions.data[k],next.fractions.data[k]);
  };
  ContactPair weights{};
  if(multi_material) {
    // Scalar MC slopes selected independently can invent a fourth feed
    // at the junction of three gases. Use the same linear combination
    // for all material increments, including the balance species.
    bounds.start_pair({left,right},wave,here.rho,extent);
    // A local extremum of one trace species need not be a material
    // extremum. Bound each fraction in the simplex. Apply the local
    // maximum principle along the common composition gradient.
    double low{},high{};
    auto constrain=[&](double b,double m,double f) {
      bounds.species(jump(b,m,f),m,1.-m);
      low+=(f-b)*(b-m);
      high+=(f-b)*(f-m);
    };
    double b=1.,m=1.,f=1.;
    for(std::size_t k=0;k<y.size;++k) {
      constrain(behind.fractions.data[k],q.fractions.data[k],next.fractions.data[k]);
      b-=behind.fractions.data[k];m-=q.fractions.data[k];f-=next.fractions.data[k];
    }
    constrain(b,m,f);
    bounds.species(jump(low,0.,high),-std::min({low,0.,high}),std::max({low,0.,high}));
    auto r=jump(back.point.gas,here.point.gas,front.point.gas);
    auto s=jump(back.point.sensible,here.point.sensible,front.point.sensible);
    s.back-=(q.pressure_pa-behind.pressure_pa)/q.gamma;
    s.ahead-=(next.pressure_pa-q.pressure_pa)/q.gamma;
    weights=bounds.finish_pair(back,here,front,{left,r.back,s.back},{right,r.ahead,s.ahead});
    slope.density=weights.back*left+weights.ahead*right;
    slope.lower=slope.upper=weights.back*s.back+weights.ahead*s.ahead;
  } else if(!bounds.limit(back,here,front,wave,density,extent,mix,slope)) {
    // The zero contact increment fits every material slab if both
    // acoustic trace densities remain positive. Only this side loses
    // its contact slope. Rebuild its complete EOS state below and let
    // the fan decide which materials cross the face.
    if(!input.amr.hybrid || !(std::abs(wave)<here.rho)) return false;
    slope={};
    flat=true;
  }
  const double rho=here.rho+wave+slope.density;
  if(!(rho>0.) || (multi_material && !(rho<2.*here.rho))) return false;
  if(multi_material || rho!=face.density || slope.fraction!=1.) {
    const double ratio=std::min(1.,slope.fraction*face.density/rho);
    for(std::size_t k=0;k<y.size;++k) {
      const double center=q.fractions.data[k];
      if(multi_material) {
        // Re-evaluate the same two-sided constraints in the original
        // partial densities. Near a vanishing species, cancellation of
        // the two weighted jumps can dwarf the entire donor inventory.
        const auto v=species(k);
        const double trace=center+(weights.back*v.back+weights.ahead*v.ahead)/rho;
        const double pair_mass=2.*here.rho/rho;
        const double lo=std::max(0.,center-(1.-center)*(pair_mass-1.));
        const double hi=std::min(1.,center*pair_mass);
        constexpr double roundoff=32.*std::numeric_limits<double>::epsilon();
        if(trace<lo-roundoff || trace>hi+roundoff) return false;
        y.data[k]=std::clamp(trace,lo,hi);
      } else y.data[k]=center+ratio*(face.fractions.data[k]-center);
    }
    const auto& plan=input.gas.thermo();
    const Span<const double> fractions{y.data,y.size};
    double h{},cp{},r{};
    if(!plan.mixture_enthalpy(q.temperature_k,fractions,h,cp,r) &&
       (!point::close_remainder(y) ||
        !plan.mixture_enthalpy(q.temperature_k,fractions,h,cp,r))) return false;
    const double t=face.pressure_pa/(rho*r);
    if(!plan.mixture_enthalpy(t,fractions,h,cp,r)) return false;
    const double gamma=cp/(cp-r);
    const double energy=rho*(h-r*t+point::kinetic_energy(face.velocity));
    face={rho,face.pressure_pa,t,face.velocity,energy,
          std::sqrt(gamma*face.pressure_pa/rho),gamma,fractions};
  }
  MaterialCell trace{};
  if(!material_state(face,0.,trace)) return false;
  const double shift=here.point.sensible-trace.point.sensible+wave*here.point.thermal/rho;
  range={shift+slope.lower/rho,shift+slope.upper/rho,flat};
  return true;
}

// For partial densities q and thermal moment P=sum(q_k R_k T), let
// H(q,P)=sum(q_k e_k(P/sum(q_k R_k))). The signed difference I-H
// is in J/m^3 and contains no species formation-energy contribution.
// P is a remap coordinate. The final pressure still follows from E-K-C.
bool GasHierarchy::thermal_difference(double rho,Span<double> y,double p,double internal_j_m3,
                                      double& difference,Span<const double> shift) const {
  if(!(rho>0. && p>0.)) return false;
  const auto& plan=input.gas.thermo();
  const Span<const double> composition{y.data,y.size};
  double h{},cp{},r{};
  auto sample=[&](double t) {return plan.mixture_enthalpy(t,composition,h,cp,r);};
  if(!sample(plan.minimum_temperature()) &&
     (!point::close_remainder(y) || !sample(plan.minimum_temperature()))) return false;
  // With implicit diffusion, an initially absent species can arrive
  // diffusively and leave by advection within the same stage. Evaluate
  // only the physical mixture. The signed advective-minus-total offsets
  // are extensive differences, never input mass fractions. At fixed T both
  // rho*R and rho*h are linear in partial densities, including closure.
  double capacity=rho*r;
  for(std::size_t k=0;k<shift.size;++k) if(shift.data[k]!=0.) {
    double dr{};
    if(!plan.independent_species_gas_constant_difference(k,dr)) return false;
    capacity+=shift.data[k]*dr;
  }
  if(!(capacity>0.)) return false;
  const double t=p/capacity;
  if(!sample(t)) return false;
  difference=internal_j_m3-rho*(h-r*t);
  for(std::size_t k=0;k<shift.size;++k) if(shift.data[k]!=0.) {
    double dh{},dr{};
    if(!plan.independent_species_enthalpy_difference(k,t,dh) ||
       !plan.independent_species_gas_constant_difference(k,dr)) return false;
    difference-=shift.data[k]*(dh-t*dr);
  }
  return std::isfinite(difference);
}

// All advected quantities use the final Riemann fan. Pressure work and
// resolved kinetic energy are not passive scalars. Diffusion is added by
// the caller after the inviscid species fluxes have been captured.
bool GasHierarchy::thermal_flux(const MeshBlock& view,const ax::Array4<const double>& state,
                               const ax::Array4<double>& dst,const ax::IntVect& i,
                               int d,int side,bool wall,FaceWeights w,
                               PortMaterial origin,const GasTraces& pair,const HeatRange* range,
                               GasFlux& flux,const GasFace* adjacent) {
  const int remap=remap_begin();
  const auto& left=pair.left;
  const auto& right=pair.right;
  if(wall) {
    for(int k=0;k<thermal_flux_slots;++k) dst(i,remap+k)=0.;
  } else {
    const auto j=i-ax::IntVect::TheDimensionVector(d);
    const double l=w.mass_left,r=w.mass_right;
    // A prescribed exterior state is homogeneous. Interior gas carries
    // its specific unresolved energy through an outgoing characteristic.
    auto carry=[&](const ax::IntVect& cell,const GasFace& face,int sign,unsigned cuts) {
      const auto stored=[&](const ax::IntVect& k){return state(k,width)/state(k,0);};
      const double center=stored(cell);
      if(pair.first_order) return center;
      const auto& allowed=range[sign<0];
      if(allowed.lower==allowed.upper) return allowed.lower;
      const auto offset=view.offset(tuple(cell)),stride=view.stride(d);
      const auto& donor=traces[offset];
      const auto& plan=input.gas.thermo();
      const auto e=ax::IntVect::TheDimensionVector(d);
      const int lo=d==0?view.lower.x:d==1?view.lower.y:view.lower.z;
      const int n=d==0?view.extent.x:d==1?view.extent.y:view.extent.z;
      // A physical exterior has the reflected or copied thermal state.
      const double back=cell[d]==lo?0.:
        center-stored(cell-e)-departure(plan,donor,traces[offset-stride]);
      const double ahead=cell[d]==lo+n-1?0.:
        stored(cell+e)-center+departure(plan,donor,traces[offset+stride]);
      if(!std::isfinite(back+ahead)) return std::numeric_limits<double>::quiet_NaN();
      const double dr=sign*(face.density-donor.density);
      const double delta=(.5/(1u<<cuts))*point::limited(
        back?traces[offset-stride].density*back:0.,
        ahead?traces[offset+stride].density*ahead:0.,1.);
      const double step=std::min({std::abs(delta),(donor.density-dr)*std::abs(back),
                                 (donor.density+dr)*std::abs(ahead)});
      const double trace=center+sign*std::copysign(step,delta)/face.density-departure(plan,donor,face);
      return std::clamp(trace,allowed.lower,allowed.upper);
    };
    double cl{},cr{};
    if(!side) {
      if(l) cl=carry(j,left,1,pair.left_cuts);
      if(r) cr=carry(i,right,-1,pair.cuts-pair.left_cuts);
    } else if(origin!=PortMaterial::prescribed) {
      // Even a supersonic solver can locally replay with a subsonic
      // two-sided HLLE fan. A copied trace carries the same specific
      // energy on both sides, irrespective of the net mass-flux sign.
      const auto cell=side<0?i:j;
      const double value=state(cell,width)/state(cell,0);
      if(side>0 || origin==PortMaterial::interior) cl=value;
      if(side<0 || origin==PortMaterial::interior) cr=value;
    }
    // A coupled opening has its own stage trace before the interior
    // sweep fills the reconstruction cache. Compare with the actual cell.
    const auto& a=side<0?left:adjacent?*adjacent:traces[view.offset(tuple(j))];
    const auto& b=side>0?right:adjacent?*adjacent:traces[view.offset(tuple(i))];
    ThermalJump jump;
    jump.add(a.pressure_pa,a.temperature_k,b.pressure_pa,b.temperature_k);
    // Use the accepted fan for both contributions. At a physical port
    // cl and cr already distinguish reservoir gas from interior gas.
    const double dl=side?cl:state(j,width)/state(j,0);
    const double dr=side?cr:state(i,width)/state(i,0);
    const double passive=l*left.density*dl+r*right.density*dr;
    const double high=l*left.density*cl+r*right.density*cr;
    const double carried=ThermalJump::blend(jump.share(),passive,high);
    if(!std::isfinite(carried)) return false;
    flux.energy+=carried;
    dst(i,remap+carried_internal)=l*internal(left)+r*internal(right)+carried;
    dst(i,remap+carried_pressure)=l*left.pressure_pa+r*right.pressure_pa;
    dst(i,remap+carried_extra)=carried;
    // Nonnegative signals are averaged by area at coarse/fine interfaces.
    const double speed=std::abs(l)+std::abs(r);
    dst(i,remap+material_jump)=speed*jump.material;
    dst(i,remap+pressure_jump)=speed*jump.pressure;
    // The complementary species obeys the same two-sided positivity
    // bound as the independent ones. The two trace masses sum to twice
    // the cell mass. In particular a zero donor has two zero traces,
    // even if division and summation leave a positive ulp at the face.
    auto balance=[&](const GasFace& face,const ax::IntVect& donor) {
      if(side) return last_density(face);
      const auto id=view.offset(tuple(donor));
      if(pair.first_order) return balance_mass[id];
      return last_trace(face,balance_mass[id],traces[id].density);
    };
    dst(i,remap+carried_last)=l*balance(left,j)+r*balance(right,i);
  }
  if(remap!=width) dst(i,width)=dst(i,remap+carried_extra);
  if(input.grid.transport)
    for(int k=0;k<width-5;++k) dst(i,remap+thermal_flux_slots+k)=flux.species.data[k];
  return true;
}

// Restrict extensive quantities first. Averaging the signed differences
// directly would lose the thermal variation between the child cells.
// The kinetic energy of unresolved velocity differences stays resolved
// as heat, as in the original conservative restriction.
bool GasHierarchy::restrict_thermal(unsigned s,bool final_samples) {
  const auto ns=std::size_t(width-5);
  auto& fine=levels[1];
  auto& base=levels[0];
  const auto& child=fine.stage(s);
  auto& parent=base.stage(s);
  int failure{};
  for(ax::MFIter m(child);m.isValid();++m) {
    const auto a=child.const_array(m);
    const auto raw=fine.thermal.array(m);
    for(ax::BoxIterator it(m.validbox());it.ok();++it) {
      const auto i=it();
      GasRecovery q{};
      q.primitive.fractions={scratch.data()+ns,ns};
      const auto u=cell(a,i,{scratch.data(),ns},true);
      if(!input.gas.recover(u,q)) {failure=1;break;}
      // The base pressure of this RK step lives in slot 0 until acceptance.
      raw(i,current_pressure)=q.primitive.pressure_pa;
      raw(i,internal_average)=internal_density(a,i);
      raw(i,restriction_share)=q.primitive.temperature_k;
    }
    if(failure) break;
    const auto ratio=refRatio(0);
    for(ax::BoxIterator group(ax::coarsen(m.validbox(),ratio));group.ok();++group) {
      const auto siblings=ax::refine(ax::Box(group(),group()),ratio);
      ThermalJump jump;
      for(ax::BoxIterator it(siblings);it.ok();++it) {
        const auto i=it();
        for(int axis=0;axis<3;++axis) if(i[axis]<siblings.bigEnd(axis)) {
          const auto j=i+ax::IntVect::TheDimensionVector(axis);
          jump.add(raw(i,current_pressure),raw(i,restriction_share),
                   raw(j,current_pressure),raw(j,restriction_share));
        }
      }
      // The scratch temperature has no further readers in this family.
      const double share=jump.share();
      for(ax::BoxIterator it(siblings);it.ok();++it) raw(it(),restriction_share)=share;
    }
  }
  ax::ParallelDescriptor::ReduceIntMax(failure);
  if(failure) return false;
  ax::average_down(fine.thermal,base.thermal,current_pressure,3,refRatio(0));
  for(ax::MFIter m(parent);m.isValid();++m) {
    const auto a=parent.array(m);
    const auto raw=base.thermal.const_array(m);
    const auto active=leaf.const_array(m);
    for(ax::BoxIterator it(m.validbox());it.ok();++it) {
      const auto i=it();
      if(active(i)) continue;
      for(int k=5;k<width;++k) scratch[k-5]=a(i,k)/a(i,0);
      double mixed{};
      if(!thermal_difference(a(i,0),{scratch.data(),ns},raw(i,current_pressure),raw(i,internal_average),mixed)) {
        failure=1;
        break;
      }
      a(i,width)=ThermalJump::blend(raw(i,restriction_share),a(i,width),mixed);
      // Checkpoint readers also recover the covered parents. Valid children
      // alone do not imply a common energy interval after averaging.
      if(final_samples && input.amr.pdf.fields) {
        double reserve{};
        if(!sample_reserve(input,a,i,{scratch.data(),ns},{scratch.data()+ns,ns},reserve)) {
          failure=1;
          break;
        }
      }
    }
  }
  ax::ParallelDescriptor::ReduceIntMax(failure);
  return !failure;
}
}  // namespace hundun::detail
