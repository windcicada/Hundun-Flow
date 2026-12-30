// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_pdf_detail.hpp"

namespace hundun::detail {

// B is the common reserve found from the transported ensemble; recalculate
// the carrier moment after modifying its samples, not after each realization.
bool GasHierarchy::pdf_mix(const ax::Array4<double>& a,const PdfIndex& i,double volume,
                           double eddy,double viscosity,double cd,double dt,double reserve) {
  const SamplePhysics model{input,input.amr.pdf,pdf,width,input.amr.thermal_moment,revision};
  double alpha{};
  if(!model.relax(a,i,volume,eddy,viscosity,cd,dt,reserve,alpha)) return false;
  return !input.amr.thermal_moment || (eddy<=0. && alpha==1.) || pdf_moment(a,i,reserve);
}

}  // namespace hundun::detail
