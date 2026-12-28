// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_detail.hpp"
#include "discrete_trace_detail.hpp"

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

// For partial densities q and thermal moment P=sum(q_k R_k T), let
// H(q,P)=sum(q_k e_k(P/sum(q_k R_k))). The signed difference I-H
// is in J/m^3 and contains no species formation-energy contribution.
// P is a remap coordinate. The final pressure still follows from E-K-C.
bool GasHierarchy::thermal_difference(double rho,Span<double> y,double p,double internal_j_m3,
                                       double& difference) const {
  if(!(rho>0. && p>0.)) return false;
  const auto& plan=input.gas.thermo();
  const Span<const double> composition{y.data,y.size};
  double h{},cp{},r{};
  auto sample=[&](double t) {return plan.mixture_enthalpy(t,composition,h,cp,r);};
  if(!sample(plan.minimum_temperature()) &&
     (!point::close_remainder(y) || !sample(plan.minimum_temperature()))) return false;
  const double t=p/(rho*r);
  if(!sample(t)) return false;
  difference=internal_j_m3-rho*(h-r*t);
  return std::isfinite(difference);
}

// All advected quantities use the final Riemann fan. Pressure work and
// resolved kinetic energy are not passive scalars. Diffusion is added by
// the caller after the inviscid species fluxes have been captured.
bool GasHierarchy::thermal_flux(const MeshBlock& view,const ax::Array4<const double>& state,
                               const ax::Array4<double>& dst,const ax::IntVect& i,
                               int d,int side,bool wall,GasWave wave,
                               const GasTraces& pair,GasFlux& flux) {
  const auto& left=pair.left;
  const auto& right=pair.right;
  if(wall) {
    dst(i,width)=dst(i,width+1)=0.;
  } else {
    const auto j=i-ax::IntVect::TheDimensionVector(d);
    const auto w=face_weights(left,right,d,wave,flux);
    const double l=w.mass_left,r=w.mass_right;
    // A prescribed exterior state is homogeneous. Interior gas carries
    // its specific unresolved energy through an outgoing characteristic.
    auto carry=[&](const ax::IntVect& cell,const GasFace& face,int sign,unsigned cuts) {
      const auto stored=[&](const ax::IntVect& k){return state(k,width)/state(k,0);};
      const double center=stored(cell);
      if(pair.first_order) return center;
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
      return center+sign*std::copysign(step,delta)/face.density-departure(plan,donor,face);
    };
    const double cl=side<0 || !l?0.:carry(j,left,1,pair.left_cuts);
    const double cr=side>0 || !r?0.:carry(i,right,-1,pair.cuts-pair.left_cuts);
    const double carried=l*left.density*cl+r*right.density*cr;
    if(!std::isfinite(carried)) return false;
    flux.energy+=carried;
    dst(i,width)=l*internal(left)+r*internal(right)+carried;
    dst(i,width+1)=l*left.pressure_pa+r*right.pressure_pa;
  }
  if(input.grid.transport)
    for(int k=0;k<width-5;++k) dst(i,width+2+k)=flux.species.data[k];
  return true;
}

// Restrict extensive quantities first. Averaging the signed differences
// directly would lose the thermal variation between the child cells.
// The kinetic energy of unresolved velocity differences stays resolved
// as heat, as in the original conservative restriction.
bool GasHierarchy::restrict_thermal(unsigned s) {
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
      raw(i,1)=q.primitive.pressure_pa;
      raw(i,2)=internal_density(a,i);
    }
  }
  ax::ParallelDescriptor::ReduceIntMax(failure);
  if(failure) return false;
  ax::average_down(fine.thermal,base.thermal,1,2,refRatio(0));
  for(ax::MFIter m(parent);m.isValid();++m) {
    const auto a=parent.array(m);
    const auto raw=base.thermal.const_array(m);
    const auto active=leaf.const_array(m);
    for(ax::BoxIterator it(m.validbox());it.ok();++it) {
      const auto i=it();
      if(active(i)) continue;
      for(int k=5;k<width;++k) scratch[k-5]=a(i,k)/a(i,0);
      if(!thermal_difference(a(i,0),{scratch.data(),ns},raw(i,1),raw(i,2),a(i,width))) {
        failure=1;
        break;
      }
    }
  }
  ax::ParallelDescriptor::ReduceIntMax(failure);
  return !failure;
}
}  // namespace hundun::detail
