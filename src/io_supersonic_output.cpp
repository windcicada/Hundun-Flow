// SPDX-License-Identifier: Apache-2.0
#include "supersonic_blocks_detail.hpp"
#include "pdf_blocks_detail.hpp"
#include "io_output_detail.hpp"
#include "io_visit_detail.hpp"

#include <algorithm>

namespace hundun::detail {
namespace {

struct Output {
  std::vector<std::string> names;
  std::vector<double> data, fractions;
  std::vector<SnapshotFieldView> fields;
  std::vector<GasFace> traces;
  std::vector<unsigned char> marked;
  IoServicePlan plan;
  std::filesystem::path dir;
  std::size_t cells{},split{};
  double& at(std::size_t component,std::size_t i) noexcept { return data[component*cells+i]; }

  Status prepare(GasRun& a,std::uint64_t step) {
    const auto& c=a.input;
    const auto local=a.patch.cells;
    cells=a.states.size();
    const auto ns=c.names.size()-1;
    const bool sharp=c.control.scheme==GasScheme::sharp;
    names={"Density","Velocity","Pressure","Temperature","Mach","TotalEnergyDensity"};
    for(const auto& species:c.names) names.push_back(gas_species_field(species));
    if(!c.areas.empty()) names.push_back("Area");
    if(!c.solids.empty()) names.push_back("FluidMask");
    if(c.block_pdf.fields) {
      names.insert(names.end(),{"PdfFuelVariance","PdfEnergyVariance"});
      if(c.block_pdf.root)
        names.insert(names.end(),{"PdfRootValid","PdfBranch","PdfSignedRoot","PdfKappa"});
      if(c.grid.reaction) names.push_back("MeanStateHeatReleaseRate");
    }
    if(c.reaction.pasr()) names.insert(names.end(),{"FiniteRateHeatReleaseRate","PaSRFraction"});
    if(c.grid.reaction) names.push_back("HeatReleaseRate");
    if(c.thermal_moment) names.push_back("UnresolvedInternalEnergy");
    split=names.size()+2;
    if(sharp) {
      names.insert(names.end(),{"PressureSubcell","TemperatureSubcell","ContactRightVolume"});
      const auto count=c.grid.exchange?c.grid.exchange->storage():cells;
      traces.resize(count);
      marked.resize(count);
      fractions.resize(count*ns);
    } else fractions.resize(ns);
    const auto columns=names.size()+2;
    data.resize(columns*cells);
    Status status;
    if(!a.blocks) {
      std::vector<SnapshotFieldSpec> specs;
      std::size_t offset{};
      const auto nx=std::size_t(local.x),ny=std::size_t(local.y),nz=std::size_t(local.z);
      for(std::size_t i=0;i<names.size();++i) {
        const auto id=static_cast<FieldId>(i+1);
        const auto components=std::uint8_t(i==1?3:1);
        specs.push_back({id,components});
        const ConstFieldView view{data.data()+offset,local,{},components,nx,nx*ny,cells,0,id,step,id,1};
        fields.push_back({names[i],view,step});
        offset+=cells*components;
      }
      RuntimeServiceCapacity capacity[5];
      const auto stage_bytes=1024*1024+5*(nx+2)*(ny+2)*(nz+2)*(columns+6)*sizeof(double);
      for(unsigned i=0;i<5;++i)
        capacity[i]={static_cast<RuntimeServiceKind>(i),static_cast<StageId>(i+1),
                     data.size()*sizeof(double),stage_bytes,64};
      status=IoServicePlan::compile({specs.data(),specs.size()},{capacity,5},cells,plan);
      if(!status) return status;
    }
    GasRecovery q;
    for(std::size_t i=0;i<cells;++i) {
      if(c.grid.solid(i)) continue; // fields remain zero in the solid
      q.primitive.fractions={ns?fractions.data()+(sharp?i*ns:0):nullptr,ns};
      status=c.gas.recover(a.resolved(i),q);
      if(!status) return status;
      const auto& state=a.states[i];
      const auto v=q.primitive.velocity;
      at(0,i)=state.density;
      at(1,i)=v.x;
      at(2,i)=v.y;
      at(3,i)=v.z;
      at(4,i)=q.primitive.pressure_pa;
      at(5,i)=q.primitive.temperature_k;
      at(6,i)=q.mach;
      at(7,i)=state.energy_density;
      if(c.thermal_moment) at(split-1,i)=a.moments[i];
      double sum{};
      for(std::size_t k=0;k<ns;++k) {
        at(8+k,i)=q.primitive.fractions.data[k];
        sum+=at(8+k,i);
      }
      at(8+ns,i)=1.-sum;
      if(const auto* area=c.grid.area_m2.data) at(9+ns,i)=0.5*(area[i]+area[i+1]);
      if(!c.solids.empty()) at(9+ns,i)=1.;
      if(c.grid.reaction) {
        ReactionRate raw;
        const auto site=c.reaction.pasr()?block_reaction_site(a,i):ReactionSite{};
        status=c.reaction.heat_rate(c.gas,q.primitive,at(split-1,i),{},site,&raw);
        if(c.reaction.pasr()) {
          at(split-3,i)=raw.finite_rate;
          at(split-2,i)=raw.fraction;
        }
        if(!status) return status;
      }
      if(c.block_pdf.fields) {
        auto& pdf=*a.blocks->pdf;
        const auto j=9+ns;
        double heat{};
        if(!pdf.fields(a,i,at(j,i),at(j+1,i),heat)) return {StatusCode::numerical_failure,894U};
        if(c.block_pdf.root)
          for(int k=0;k<4;++k)
            at(j+2+k,i)=a.samples[i*pdf.stride+pdf.material+k]/state.density;
        if(c.grid.reaction) {
          at(split-2,i)=at(split-1,i);
          at(split-1,i)=heat;
        }
      }
      if(sharp) traces[i]=gas_face(state,q);
    }
    return {};
  }

  Status contacts(const GasGrid& grid) {
    if(traces.empty()) return {};
    auto* peer=grid.exchange;
    if(peer) {
      auto status=peer->start(4,traces.data(),marked.data());
      if(status) status=peer->finish(traces.data(),marked.data(),fractions.data());
      if(!status) return status;
    }
    const unsigned d=grid.cells.x>1?0:grid.cells.y>1?1:2;
    const bool wrap=grid.boundary[d]==GasBoundary::periodic;
    const bool lo=peer && peer->peer(2*d),hi=peer && peer->peer(2*d+1);
    for(std::size_t i=0;i<cells;++i) {
      const auto left=i?i-1:lo?peer->ghost(2*d,0,0):cells-1;
      const auto right=i+1<cells?i+1:hi?peer->ghost(2*d+1,0,0):0;
      GasContact pair;
      const bool mixed=(i || lo || wrap) && (i+1<cells || hi || wrap) &&
          resolve_contact(traces[left],traces[i],traces[right],d,pair) &&
          pair.right_volume>0. && pair.right_volume<1.;
      at(split,i)=mixed?pair.mean_pressure_pa:at(4,i);
      at(split+1,i)=mixed?pair.mean_temperature_k:at(5,i);
      at(split+2,i)=mixed?pair.right_volume:0.;
    }
    return {};
  }
};
}  // namespace

Status write_gas_fields(GasRun& a,const ApplicationRunOptions& options,ApplicationRunReport& report) {
  // A snapshot before the first half-step has no accepted viscosity
  // cache. The final reaction leaves density and velocity unchanged.
  if(a.input.reaction.pasr() && !a.step.dt &&
     !a.blocks->slopes.mixing(a.comm,*a.blocks,*a.input.grid.transport,a.states.data()))
    return {StatusCode::numerical_failure,873U};
  Output output;
  auto status=output_collective_stage(a.comm,[&]() {
    output.dir=options.run_directory/"Visit";
    return output.prepare(a,report.accepted_steps);
  },&report.io_failure);
  if(!status) return status;
  if(a.blocks) return write_block_fields(a,options,report,output.names,output.data);
  status=output.contacts(a.input.grid);
  if(!status) return status;
  CommittedOutputSnapshot snapshot{&a.geometry,a.patch,a.input.identity,output.plan.fingerprint(),
    report.final_time,report.accepted_steps,{output.fields.data(),output.fields.size()},true};
  if(a.input.grid.columns.data) snapshot.coordinates=&a.input.channel;
  snapshot.standalone_piece=true;
  const auto writer=options.visit_format==VisitFormat::xml?VisitWriter::write:VisitWriter::write_legacy;
  return writer(a.comm,output.dir,output.plan,snapshot,&report.io_failure);
}
}  // namespace hundun::detail
