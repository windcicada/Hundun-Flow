// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_pdf_detail.hpp"
#include "supersonic_recover_detail.hpp"

#include <AMReX_ParallelDescriptor.H>
#include <algorithm>
#include <cmath>
#include <limits>

namespace hundun::detail {
namespace {
// The fields have equal density, velocity and volume. Each CV pressure
// participates in the mechanical pressure with weight 1/N.
bool field_pressure(const GasCase& c,const PdfArray& a,const PdfIndex& i,double reserve,
                    Span<double> mass,Span<double> y,double& pressure,double& slope) {
  const int width=5+int(mass.size),n=c.amr.pdf.fields;
  pressure=slope=0.;
  for(int f=0;f<n;++f) {
    const int first=c.amr.sample_begin(width)+f*(width-4);
    const auto u=pdf_sample(a,i,first,mass,reserve);
    GasRecovery field{};
    field.primitive.fractions=y;
    if(!c.gas.recover(u,field)) return false;
    pressure+=field.primitive.pressure_pa/n;
    slope+=(field.gamma-1.)/n;
  }
  return std::isfinite(pressure) && std::isfinite(slope) && slope>0.;
}
} // namespace

// I = E-K, H(q,p) = single-temperature internal energy density.
// C = I-H(q,p) contains BOTH the part resolved by the PDF and the
// signed remainder B. Only B is excluded from a sample's E+delta I.
// B has no independent history: recover it from mean(p_f) = p.
bool sample_reserve(const GasCase& c,const PdfArray& a,const PdfIndex& i,
                    Span<double> mass,Span<double> y,double& reserve) {
  reserve=0.;
  if(!c.amr.thermal_moment || !c.amr.pdf.fields) return true;
  const int ns=int(mass.size),width=ns+5;
  GasRecovery carrier{};
  carrier.primitive.fractions=y;
  if(!c.gas.recover(cell(a,i,mass,true),carrier)) return false;
  const double target=carrier.primitive.pressure_pa;
  const double rho=a(i,0),energy=internal_density(a,i);
  const auto& plan=c.gas.thermo();
  double lo=-std::numeric_limits<double>::infinity(),hi=-lo;
  bool uniform=true;
  for(int f=0;f<c.amr.pdf.fields;++f) {
    const int first=c.amr.sample_begin(width)+f*(ns+1);
    for(int k=0;k<ns;++k) {
      uniform=uniform && a(i,first+k)==0.;
      y.data[k]=(a(i,k+5)+a(i,first+k))/rho;
    }
    uniform=uniform && a(i,first+ns)==0.;
    const double total=energy+a(i,first+ns);
    double h{},cp{},r{};
    auto sample=[&](double t) {
      return plan.mixture_enthalpy(t,{y.data,y.size},h,cp,r);
    };
    const double cold=plan.minimum_temperature(),hot=plan.maximum_temperature();
    if(!sample(cold) && (!point::close_remainder(y) || !sample(cold))) return false;
    hi=std::min(hi,total-rho*(h-r*cold));
    if(!sample(hot)) return false;
    lo=std::max(lo,total-rho*(h-r*hot));
  }
  reserve=a(i,width);
  if(uniform) return true;
  if(!(lo<=hi)) return false;
  // Each field must stay inside the *same* thermochemical table.
  // Newton's derivative w.r.t. B is -mean(R/cv). Safeguard the iterate,
  // never clip a pressure, temperature, or the conserved energy.
  if(reserve<lo || reserve>hi) reserve=.5*(lo+hi);
  for(int it=0;it<60;++it) {
    double p{},slope{};
    if(!field_pressure(c,a,i,reserve,mass,y,p,slope)) return false;
    const double residual=p-target;
    if(std::abs(residual)<=2.e-12*target) return true;
    if(residual>0.) lo=reserve; else hi=reserve;
    const double next=reserve+residual/slope;
    reserve=next>lo && next<hi?next:.5*(lo+hi);
  }
  return false;
}

// The local CV reaction and PDF operators preserve I and B. Reconstruct
// C after they change the composition or the sampled energy distribution.
bool GasHierarchy::pdf_moment(const ax::Array4<double>& a,const PdfIndex& i,double reserve) {
  const auto ns=std::size_t(width-5);
  const Span<double> mass{pdf.sample.data(),ns},y{pdf.sample.data()+ns,ns};
  double p{},slope{};
  if(!field_pressure(input,a,i,reserve,mass,y,p,slope)) return false;
  for(int k=5;k<width;++k) y.data[k-5]=a(i,k)/a(i,0);
  return thermal_difference(a(i,0),y,p,internal_density(a,i),a(i,width));
}

// Pair spreading starts isothermal. Use the formation energies and
// temperature dependence of the actual table; the equal and opposite
// energy deviations preserve the specified pressure and total energy.
bool GasHierarchy::pdf_seed(const ax::Array4<double>& a,const PdfIndex& i,double delta) {
  if(!delta) return true;
  const auto ns=std::size_t(width-5);
  GasRecovery q{};
  q.primitive.fractions={pdf.sample.data()+ns,ns};
  if(!input.gas.recover(cell(a,i,{pdf.sample.data(),ns}),q)) return false;
  const auto& thermo=input.gas.thermo();
  const double t=q.primitive.temperature_k;
  const auto& plan=input.amr.pdf;
  auto difference=[&](int k,double& e) {
    if(std::size_t(k)==ns) {e=0.;return true;}
    double h{},r{};
    if(!thermo.independent_species_enthalpy_difference(k,t,h) ||
       !thermo.independent_species_gas_constant_difference(k,r)) return false;
    e=h-r*t;
    return std::isfinite(e);
  };
  double fuel{},oxygen{};
  if(!difference(plan.fuel,fuel) || !difference(plan.oxidizer,oxygen)) return false;
  for(int f=0;f<plan.fields;++f)
    a(i,sample_begin()+f*(width-4)+width-5)=(f%2?-delta:delta)*(fuel-oxygen);
  return true;
}

// On entry the private gradient copy holds C. Replace that slot with
// B only in this snapshot; the real stage keeps C until its source update.
// At a coarse/fine face prolong the resolved specific part (C-B)/rho.
// The virtual carrier already has its own pressure-preserving value of C.
bool GasHierarchy::pdf_reserves() {
  const auto ns=std::size_t(width-5);
  int bad{};
  for(int l=0;l<=finestLevel();++l) {
    auto& snapshot=levels[l].work[1];
    for(ax::MFIter m(snapshot);m.isValid();++m) {
      const auto a=snapshot.array(m);
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        double reserve{};
        if(!sample_reserve(input,a,it(),{pdf.sample.data(),ns},
                           {pdf.sample.data()+ns,ns},reserve)) {bad=1;break;}
        a(it(),width)=reserve;
      }
    }
  }
  ax::ParallelDescriptor::ReduceIntMax(bad);
  if(bad || !input.transport.vreman()) return !bad;
  for(int l=0;l<=finestLevel();++l)
    levels[l].work[1].FillBoundary(width,1,Geom(l).periodicity());
  if(!finestLevel()) return true;
  auto& fine=levels[1];
  const auto ratio=refRatio(0);
  // The derivative offsets are already complete. Reuse one temporary
  // parent sample column, never a transported or checkpointed quantity.
  fine.parents.ParallelCopy(levels[0].work[1],width,sample_begin(),1,0,1,Geom(0).periodicity());
  for(ax::MFIter m(fine.work[1]);m.isValid();++m) {
    const auto mask=fine.support.const_array(m);
    const auto b=fine.work[1].array(m);
    const auto parent=fine.parents.const_array(m);
    for(ax::BoxIterator it(ax::grow(m.validbox(),1));it.ok();++it) {
      const auto j=it();
      if(mask(j)!=0) continue;
      const auto p=ax::coarsen(j,ratio);
      b(j,width)-=b(j,0)*(parent(p,width)-parent(p,sample_begin()))/parent(p,0);
    }
  }
  return true;
}
} // namespace hundun::detail
