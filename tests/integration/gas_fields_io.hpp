// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "chem_source_detail.hpp"
#include "io.hpp"
#include <algorithm>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace hundun::detail {

// Test-only current-state image of a stationary reacting block. The writer
// requires U, p, h and a certified face flux. Use zero U/flux, the batch's
// pressure, and its ensemble means. No previous flow step, time derivatives,
// pressure solve, user checkpoint, or integrated-flow continuation is implied.
inline void gas_fields_io(std::filesystem::path path,const MeshPatch& patch,
    Int3 global,const ValidatedModel& model,ProductReactionSources& provider,
    std::vector<RestartImageField>& image,double pressure,double dt) {
  using Role=RestartFieldRole;
  const auto require=[](bool valid,const char* stage) {
    if (!valid) throw std::runtime_error(std::string("material restart: ")+stage);
  };
  const auto check=[](Status status,const char* stage) {
    if (!status) throw std::runtime_error(std::string("material restart: ")+stage+
        " code="+std::to_string(int(status.code))+" detail="+std::to_string(status.detail));
  };
  const auto same=[](Int3 a,Int3 b) { return a.x==b.x && a.y==b.y && a.z==b.z; };
  const auto dims=patch.cells;
  require(same(dims,{3,3,3}) && global.x>0 && global.x<=65535 &&
          global.y==3 && global.z==3 && model.reaction.esf,"test block size");
  const std::size_t cells=std::size_t(dims.x)*dims.y*dims.z;
  const auto nf=model.reaction.esf->fields;
  const auto ns=provider.gas_identity().species_names.size();
  const auto species=provider.species_indices();
  require(species.size+1==ns && nf>0 && image.size()==nf+2 &&
          image.size()+species.size+3<=64,"restart directory size");
  std::vector<RestartImageField> mean(3+species.size);
  mean[0]={Role::velocity,0,3,std::vector<double>(3*cells,0.)};
  mean[1]={Role::pressure_absolute,0,1,std::vector<double>(cells,pressure)};
  mean[2]={Role::enthalpy,0,1,std::vector<double>(cells)};
  for (std::size_t s=0;s<species.size;++s) {
    require(species.data[s]<ns,"species mapping");
    mean[3+s]={Role::independent_species,0,1,std::vector<double>(cells)};
  }
  for (std::size_t f=0;f<nf;++f) {
    const auto& field=image[f];
    require(field.role==Role::stochastic_field && field.components==ns+1 &&
            field.values.size()==cells*(ns+1),"stochastic tuple");
    for (std::size_t i=0;i<cells;++i) {
      const auto* row=field.values.data()+i*(ns+1);
      mean[2].values[i]+=row[ns]/nf;
      for (std::size_t s=0;s<species.size;++s)
        mean[3+s].values[i]+=row[species.data[s]]/nf;
    }
  }

  // Pack cell-major image tuples into native component-major field views.
  FieldRegistry registry;
  FieldSchema schema;
  std::vector<ArenaFieldRequest> requests;
  std::vector<RestartExpectedField> catalog;
  const auto count=mean.size()+image.size();
  const auto field_at=[&](std::size_t k)->RestartImageField& {
    return k<mean.size() ? mean[k] : image[k-mean.size()];
  };
  for (std::size_t k=0;k<count;++k) {
    auto& field=field_at(k);
    require(field.components && field.values.size()==cells*field.components,"field extent");
    const auto name="block_"+std::to_string(int(field.role))+"_"+std::to_string(k);
    check(registry.declare_field(name,field.components,0U,field.field),"field registration");
    requests.push_back({field.field,dims,{0U},FieldLifetime::persistent_workspace});
    catalog.push_back({field.role,field.field,field.components});
  }
  check(registry.bind_plan(schema),"schema");
  ArenaLayout layout;
  FieldStorage storage;
  RevisionSet revisions;
  check(ArenaLayout::compile(schema,{requests.data(),requests.size()},layout),"layout");
  check(FieldStorage::allocate(layout,storage),"storage");
  check(RevisionSet::create(schema,revisions),"revisions");
  std::vector<RestartFieldView> views(count);
  for (std::size_t k=0;k<count;++k) {
    const auto& src=field_at(k);
    FieldView view;
    check(storage.view(src.field,0U,revisions,view),"field view");
    std::size_t off=0;
    for (int z=0;z<dims.z;++z) for (int y=0;y<dims.y;++y) for (int x=0;x<dims.x;++x)
      for (std::uint8_t c=0;c<src.components;++c)
        view.unchecked({x,y,z},c)=src.values[off++];
    views[k]={src.role,as_const(view)};
  }

  FaceFluxStorage work,storage_flux;
  FaceFluxView zero;
  ConstFaceFluxView committed;
  FinalFaceFluxAuthority authority;
  FinalFaceFluxWriter writer;
  AttemptTransaction transaction;
  check(FaceFluxStorage::allocate_workspace(dims,1U,work),"flux workspace");
  check(work.workspace_view(0U,1U,zero),"flux view");
  for (auto face:{zero.x,zero.y,zero.z})
    for (int z=0;z<face.extents.z;++z) for (int y=0;y<face.extents.y;++y)
      for (int x=0;x<face.extents.x;++x) face.unchecked({x,y,z})=0.;
  check(AttemptTransaction::create(count,1U,count,transaction),"flux transaction");
  check(authority.claim(1U,0U,transaction,writer),"flux authority");
  check(FaceFluxStorage::allocate_final(dims,storage_flux),"flux storage");
  check(writer.initialize_committed(storage_flux,as_const(zero)),"flux initialization");
  check(writer.committed(storage_flux,committed),"flux certificate");

  // The tag identifies these test dimensions only, never a GTMC flow grid.
  const PlanFingerprint geometry=UINT64_C(0x4742000000000000) |
      (std::uint64_t(global.x)<<32) | (std::uint64_t(global.y)<<16) | std::uint64_t(global.z);
  const auto plan=provider.fingerprint();
  const auto fields=registry.fingerprint();
  RestartSnapshot state{global,patch,plan,fields,geometry,dt,dt,pressure,1U,0U,
                        {views.data(),views.size()},committed};
  RestartExpected expected{global,patch,plan,fields,geometry,{catalog.data(),catalog.size()}};
  RestartWriteReport written;
  check(RestartWriter::write(MPI_COMM_WORLD,path,state,{1U,&written}),"write");
  require(written.publication==RestartPublicationState::durable,"durability");
  RestartImage restored;
  RestartReadReport read;
  check(RestartReader::load(MPI_COMM_WORLD,path,expected,restored,&read),"load");
  require(restored.source_format_version==1 && restored.backward_euler_recovery &&
          restored.step==1 && restored.time==dt && restored.dt==dt &&
          restored.pressure_reference==pressure && restored.plan==plan &&
          restored.schema==fields && restored.geometry==geometry &&
          same(restored.global_cells,global) && same(restored.patch.begin,patch.begin) &&
          same(restored.patch.cells,dims) && restored.fields.size()==count,"metadata");
  std::size_t values=0;
  for (std::size_t k=0;k<count;++k) {
    const auto& a=field_at(k);
    const auto& b=restored.fields[k];
    require(a.role==b.role && a.field==b.field && a.components==b.components &&
            a.values.size()==b.values.size() &&
            !std::memcmp(a.values.data(),b.values.data(),a.values.size()*sizeof(double)),
            "bitwise field comparison");
    values+=b.values.size();
  }
  for (const auto& flux:restored.final_mass_flux)
    require(flux.size()==36 &&
            std::all_of(flux.begin(),flux.end(),[](double x){return x==0.;}),"zero face flux");
  for (std::size_t k=0;k<image.size();++k)
    image[k]=std::move(restored.fields[mean.size()+k]);
  std::fprintf(stdout,"GAS_FIELDS_IO x_begin=%d cells=%zu fields=%zu values=%zu "
      "bitwise=1 bytes=%zu format=current_state flow=stationary history=absent path=%s\n",
      patch.begin.x,cells,count,values,written.rank_payload_bytes,path.string().c_str());
}

} // namespace hundun::detail
