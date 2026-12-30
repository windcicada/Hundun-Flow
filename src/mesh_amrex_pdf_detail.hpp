// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "mesh_amrex_detail.hpp"
#include "pdf_material_detail.hpp"

namespace hundun::detail {
using PdfArray=ax::Array4<const double>;
using PdfIndex=ax::IntVect;

// AMR blocks contain complete sibling groups. The lost second moment is
// the mass-weighted variance across children at each fixed sample index.
struct FuelMoment {
  double density_sum{},loss_density{};
};
FuelMoment fuel_moment(const PdfArray&,const ax::Box& children,int width,const GasMeshPlan&);

// Independent caller-owned scratch for partial densities and mass fractions.
bool sample_reserve(const GasCase&,const PdfArray&,const PdfIndex&,Span<double> mass,
                    Span<double> y,double& reserve);
}  // namespace hundun::detail
