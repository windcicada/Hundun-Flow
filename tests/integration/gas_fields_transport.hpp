// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "mpi_block_detail.hpp"
#include "pdf_transport_detail.hpp"
#include "pdf_mix_registry_detail.hpp"
#include "chem_source_detail.hpp"
#include <stdexcept>

namespace hundun::detail {
// A quiescent, insulated 1 mm Cartesian stencil. One real x-neighbor
// exchange in a two-rank run. No imported flow, wall flux or random forcing.
inline void gas_fields_transport(const MeshPatch& patch,const ValidatedModel& model,
                                 ProductReactionSources& provider,
                                 std::vector<double>& y,std::vector<double>& h,
                                 const std::vector<portable::GasSample>& samples) {
  const auto& gas=provider.gas_identity();
  const auto& weights=gas.molecular_weights_kg_per_kmol;
  std::vector<std::string> order;
  for (const auto& v:model.transported_scalars)
    if (v.role==TransportedScalarRole::species) order.push_back(v.stable_name);
  const auto closure=provider.dependent_index();
  order.push_back(gas.species_names.at(closure));
  PdfPlan plan;
  plan.bind(gas.species_names,model.reaction.esf->fields,order);
  const int ns=plan.species, nf=plan.fields, width=plan.components;
  const int nx=patch.cells.x,ny=patch.cells.y,nz=patch.cells.z;
  const PdfLayout box{nx,ny,nz};
  const int size=box.cells();
  BlockExchange comm{MPI_COMM_WORLD,patch.process_coord.x,patch.process_grid.x,1,nx,ny,nz};
  const float dx=.001f;
  using Column=std::vector<float>;
  Column zero(size),fluid(size,1),volume(size,dx*dx*dx),rho(size),mu(size),metric(size,dx);
  Column coords[3]={Column(size),Column(size),Column(size)},half(size,.5f);
  std::vector<int> marker(size);
  std::vector<unsigned char> inlet(size);
  PdfGrid grid{{nx,ny,nz},{},volume.data(),rho.data(),mu.data(),zero.data(),fluid.data(),
    marker.data(),inlet.data(),zero.data(),{zero.data(),zero.data(),zero.data()},
    {zero.data(),zero.data(),zero.data()}};
  for (int d=0;d<3;++d) {
    grid.axis[d]={half.data(),zero.data(),coords[d].data(),{zero.data(),zero.data(),zero.data()}};
    grid.axis[d].metric[d]=metric.data();
  }
  const auto slots=plan.scalars;
  Column value(std::size_t(slots)*size);
  auto column=[&](int slot) {return value.data()+std::size_t(slot)*size;};
  box.each(2,[&](const int* pos,int p,int) {
    for (int d=0;d<3;++d) coords[d][p]=dx*pos[d];
    const auto cell=std::clamp(pos[0],0,nx-1)+nx*(std::clamp(pos[1],0,ny-1)+ny*std::clamp(pos[2],0,nz-1));
    for (int f=0;f<nf;++f) {
      const auto i=cell*nf+f;
      rho[p]+=float(samples[i].density_kg_per_m3/nf);
      mu[p]+=float(samples[i].viscosity_pa_s/nf);
      for (int j=0;j<width;++j) {
        const auto v=float(j==ns ? h[i] : y[i*ns+j]/weights[j]);
        column((1+f)*width+j)[p]=v;
        column(j)[p]+=v/nf;
      }
    }
  });
  std::vector<float*> group{rho.data(),mu.data()};
  for (int s=0;s<slots;++s) group.push_back(column(s));
  comm.exchange(group.data(),int(group.size()),2,2);
  PdfPatches patches{{ny+4,nz+4,nx+4},{},{},plan.patch_width()};
  std::array<std::vector<int>,6> marks;
  for (int d=0;d<6;++d) {
    const bool partition=(d==0 && comm.rank>0) || (d==1 && comm.rank+1<comm.blocks_x);
    marks[d].assign(size,partition ? -100 : -5);
    patches.marker[d]=marks[d].data();
  }
  const auto iem=comb::kIem.bind(model.reaction);
  if (!iem) throw std::runtime_error("expected IEM");
  const PdfTime time{float(model.time.initial_dt),1.e-30f,std::numeric_limits<float>::epsilon(),iem->transport()};
  Column history=value,noise(value.size()),scale(slots),tol(slots,1.e-6f);
  std::vector<int> limit(slots,30),tvd(slots,kTvd.flag);
  for (int j=0;j<width;++j) {
    PdfScale local{};
    box.each(0,[&](const int*,int p,int){local.add(rho[p],column(j)[p]);});
    const auto s=std::max(1.f,comm.maximum(local.finish(time.dt)));
    for (int f=0;f<=nf;++f) scale[f*width+j]=s;
  }
  const PdfColumns data{value.data(),history.data(),noise.data(),scale.data(),tol.data(),
                        limit.data(),tvd.data(),size};
  long long solves=0,iterations=0;
  const double start=MPI_Wtime();
  if (!transport_fields(plan,grid,time,data,patches,comm,solves,iterations) ||
      solves!=plan.equations || iterations==0) throw std::runtime_error("PDF transport");
  const double elapsed=MPI_Wtime()-start;
  double defect=0.,change=0.;
  int index=0;
  box.each(0,[&](const int*,int p,int) {
    for (int f=1;f<=nf;++f,++index) {
      double sum=0.;
      for (int j=0;j<ns;++j) {
        const double mass=weights[j]*column(f*width+j)[p];
        if (!(mass>=0.)) throw std::runtime_error("negative transported species");
        change=std::max(change,std::abs(mass-y[index*ns+j]));
        y[index*ns+j]=mass;
        sum+=mass;
      }
      defect=std::max(defect,std::abs(1.-sum));
      y[index*ns+closure]+=1.-sum;
      h[index]=column(f*width+ns)[p];
    }
  });
  if (!(defect<1.e-5 && change>1.e-7)) throw std::runtime_error("transport closure");
  std::printf("GAS_TRANSPORT rank=%d solves=%lld iterations=%lld mass_defect=%g max_change=%g local_s=%g\n",
              comm.rank,solves,iterations,defect,change,elapsed);
}
} // namespace hundun::detail
