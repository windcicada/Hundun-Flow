// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "mesh_amrex_detail.hpp"

namespace hundun::detail {
using PdfArray=ax::Array4<const double>;
using PdfIndex=ax::IntVect;

inline double pdf_component(const PdfArray& a,const PdfIndex& i,int start,int count,
                            int k,double sum) {
  if(k<count) return a(i,start+k);
  for(int j=0;j<count;++j) sum-=a(i,start+j);
  return sum; // omitted species, also for zero-sum deviations
}

// AMR blocks contain complete sibling groups. The lost second moment is
// the mass-weighted variance across children at each fixed sample index.
struct FuelMoment {
  double density_sum{},loss_density{};
};
FuelMoment fuel_moment(const PdfArray&,const ax::Box& children,int width,const GasMeshPlan&);

inline GasConserved pdf_sample(const PdfArray& a,const PdfIndex& i,int offset,Span<double> y,
                               double reserve=0.) {
  auto u=cell(a,i,y);
  u.energy_density+=a(i,offset+int(y.size))-reserve;
  for(int k=0;k<int(y.size);++k) y.data[k]+=a(i,offset+k);
  return u;
}
// Independent caller-owned scratch for partial densities and mass fractions.
bool sample_reserve(const GasCase&,const PdfArray&,const PdfIndex&,Span<double> mass,
                    Span<double> y,double& reserve);
}  // namespace hundun::detail
