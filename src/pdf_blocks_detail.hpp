// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "supersonic_blocks_detail.hpp"
#include "pdf_work_detail.hpp"

#include <cmath>
#include <cstddef>
#include <limits>

namespace hundun::detail {

enum class EnergyCenter { mean, last };

// The carrier is fixed. Only cancellation at the scale of the stored
// energy offsets may exceed the usual mean check near zero total energy.
inline void center_energy_offsets(double* sample,std::size_t ns,int fields,double ref,
                                  EnergyCenter method) noexcept {
  if(fields<2 || !(ref>0. && std::isfinite(ref))) return;
  const auto stride=ns+1;
  double prefix{},magnitude{};
  for(int f=0;f<fields-1;++f) {
    const double value=sample[f*stride+ns];
    prefix+=value;
    magnitude+=std::abs(value);
  }
  auto& last=sample[(fields-1)*stride+ns];
  magnitude+=std::abs(last);
  const double sum=prefix+last;
  const double budget=std::numeric_limits<double>::epsilon()*magnitude;
  if(!(std::isfinite(magnitude) && std::abs(sum)>2.e-12*ref*fields &&
       std::abs(sum)<=budget)) return;
  if(method==EnergyCenter::mean) {
    // Preserve the equal shift of newly imported physical fields.
    const double shift=sum/fields;
    for(int f=0;f<fields;++f) sample[f*stride+ns]-=shift;
  } else {
    // Close in exactly the summation order used by BlockSamples::check.
    const double target=-prefix;
    if(std::abs(target-last)<=budget) last=target;
  }
}

// Deviations remain separate from the one authoritative conserved gas.
// In a previous-state view only the deviation columns are queried.
struct BlockView {
  GasConserved* cells;
  double* samples;
  int width,stride;
  double& operator()(std::size_t i,int k) const noexcept {
    if(k>=width) return samples[i*stride+(k-width)];
    auto& u=cells[i];
    switch(k) {
    case 0:return u.density;
    case 1:return u.momentum_density.x;
    case 2:return u.momentum_density.y;
    case 3:return u.momentum_density.z;
    case 4:return u.energy_density;
    default:return u.species_density.data[k-5];
    }
  }
};

struct BlockSamples {
  // Integrated over area, per second. A two-way wave or a stage reversal
  // can transport deviations even when its net mass flux vanishes.
  struct Flow { double left{},right{}; };
  std::vector<Flow> stage,weighted;
  std::vector<double> trial,specific,volume,outgoing;
  std::vector<Real3> gradients;
  GasBuffer batch;
  PdfWork work;
  metric::Workspace halo;
  int width{},stride{},material{};
  double deposits{};
  std::array<double,6> phase{}; // wet-cell integral of deposited mass, impulse, energy, vapor
  double minimum{},maximum{},spread{},defect{},two_way{},through{};

  void allocate(GasRun&);
  Status initialize(GasRun&,bool restart);
  void reset(const GasRun&);
  void clear_flux();
  bool record(int cell,int side,double area,double mass,double left,double right);
  void integrate(double weight);
  void expand(std::size_t i,const GasConserved& from,GasConserved* fields) const;
  void collect(std::size_t i,const GasConserved& from,GasConserved& dst,const double* species);
  Status react(GasRun&,const GasConserved*,GasBuffer&,double,unsigned);
  Status transport(GasRun&,double,bool transport_eddy=false);
  bool deposit(GasRun&,std::size_t,const GasConserved&,double old_vapor);
  Status mix(GasRun&,double);
  Status check(GasRun&,GasConserved*,double*,bool importing=false);
  bool fields(GasRun&,std::size_t,double& variance,double& energy,double& rate);
};

Status write_block_pdf(const GasRun&,const ApplicationRunOptions&,ApplicationRunReport&);
}  // namespace hundun::detail
