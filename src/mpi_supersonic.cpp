// SPDX-License-Identifier: Apache-2.0
#include "mpi_supersonic_detail.hpp"
#include "mesh_block_detail.hpp"

#include <algorithm>
#include <climits>
#include <limits>

namespace hundun::detail {
namespace {
constexpr Status kInvalid{StatusCode::invalid_plan,855U};
constexpr Status kComm{StatusCode::mpi_failure,856U};
}  // namespace

Status GasExchange::agree(Status local) const noexcept {
  const auto word=(std::uint64_t(local.code)<<32)|local.detail;
  std::uint64_t worst{};
  if (MPI_Allreduce(&word,&worst,1,MPI_UINT64_T,MPI_MAX,comm_)!=MPI_SUCCESS) return kComm;
  return {static_cast<StatusCode>(worst>>32),static_cast<std::uint32_t>(worst)};
}

Status GasExchange::maximum(double& value) const noexcept {
  return MPI_Allreduce(MPI_IN_PLACE,&value,1,MPI_DOUBLE,MPI_MAX,comm_)==MPI_SUCCESS
           ? Status{} : kComm;
}

Status GasExchange::maximum(double& first,double& second) const noexcept {
  double pair[]{first,second};
  if(MPI_Allreduce(MPI_IN_PLACE,pair,2,MPI_DOUBLE,MPI_MAX,comm_)!=MPI_SUCCESS) return kComm;
  first=pair[0];
  second=pair[1];
  return {};
}

Status GasExchange::sum(double& value) const noexcept {
  return MPI_Allreduce(MPI_IN_PLACE,&value,1,MPI_DOUBLE,MPI_SUM,comm_)==MPI_SUCCESS
           ? Status{} : kComm;
}

Status GasExchange::prepare(MPI_Comm comm,const MeshPatch& patch,const GasGrid& grid,
                            GasScheme scheme,std::size_t species) {
  comm_=comm;
  const auto g=patch.process_grid, p=patch.process_coord, n=patch.cells;
  const int count[]{g.x,g.y,g.z}, coord[]{p.x,p.y,p.z}, size[]{n.x,n.y,n.z};
  int rank{};
  if(MPI_Comm_rank(comm_,&rank)!=MPI_SUCCESS) return kComm;
  species_=species;
  depth_=gas_halo(scheme);
  Status local;
  bool wrap[3]{};
  int padding[3]{};
  if(species>245 || engine_.ready()) local=kInvalid;
  for(unsigned d=0;d<3;++d) {
    wrap[d]=count[d]>1 && grid.boundary[d]==GasBoundary::periodic;
    padding[d]=count[d]>1?int(depth_):0;
    if(size[d]<1 || (count[d]>1 && size[d]<std::max(2,padding[d]))) local=kInvalid;
  }
  auto status=agree(local);
  if(!status) return status;
  const HaloFieldSpec field{1,static_cast<std::uint8_t>(depth_),
                             static_cast<std::uint8_t>(10+species)};
  status=engine_.reserve(comm_,patch,{&field,1},{wrap[0],wrap[1],wrap[2],true});
  if(!status) return status;
  const auto nx=std::size_t(n.x), ny=std::size_t(n.y);
  const auto owned=nx*ny*n.z;
  total_=owned;
  peers_.fill(MPI_PROC_NULL);
  try {
    std::size_t stride=1;
    int rank_stride=1;
    for(unsigned d=0;d<3;++d) {
      const std::size_t lines=owned/size[d];
      const auto payload=scheme==GasScheme::teno?6*(5+species):
          grid.columns.data && grid.transport?std::max(6+species,2*depth_*(species+2)):6+species;
      if(count[d]>1 && lines>INT_MAX/payload) local=kInvalid;
      for(unsigned side=2*d;side<=2*d+1 && count[d]>1;++side) {
        const int sign=(side%2)?1:-1;
        int other=coord[d]+sign;
        if(other<0 || other>=count[d]) {
          if(!wrap[d]) continue;
          other=other<0?count[d]-1:0;
        }
        peers_[side]=rank+rank_stride*(other-coord[d]);
        offsets_[side]=total_;
        for(std::size_t j=0;j<lines;++j) {
          const auto first=(j/stride)*stride*size[d]+(j%stride);
          for(int k=0;k<int(depth_);++k) {
            const int pos=sign<0?k:size[d]-1-k;
            const auto cell=first+stride*pos;
            const Int3 inner{int(cell%nx),int(cell/nx%ny),int(cell/(nx*ny))};
            Int3 outer=inner;
            (d==0?outer.x:d==1?outer.y:outer.z)=sign<0?-1-k:size[d]+k;
            slots_.push_back({inner,outer,cell,total_++});
          }
        }
      }
      stride*=size[d];
      rank_stride*=count[d];
    }
    const auto sy=nx+2*padding[0], sz=sy*(ny+2*padding[1]);
    const auto sc=sz*(n.z+2*std::size_t(padding[2]));
    data_.resize(sc*field.components);
    auto* first=data_.data()+padding[0]+sy*padding[1]+sz*padding[2];
    view_={first,n,{padding[0],padding[1],padding[2]},field.components,
           sy,sz,sc,0,field.field,0,1,1};
  } catch(...) { local={StatusCode::allocation_failure,855U}; }
  return agree(local);
}

Status GasExchange::start(unsigned stage,const GasFace* faces,const unsigned char* marked) noexcept {
  ++view_.revision;
  for(const auto& slot:slots_) {
    const auto& q=faces[slot.cell];
    const auto v=q.velocity;
    const double values[]{q.density,q.pressure_pa,q.temperature_k,v.x,v.y,v.z,
                          q.energy_density,q.sound_speed,q.gamma,double(marked[slot.cell])};
    for(std::uint8_t k=0;k<10;++k) view_.unchecked(slot.inner,k)=values[k];
    for(std::size_t k=0;k<species_;++k)
      view_.unchecked(slot.inner,static_cast<std::uint8_t>(k+10))=q.fractions.data[k];
  }
  return engine_.begin(static_cast<StageId>(stage),{&view_,1},ticket_);
}

Status GasExchange::finish(GasFace* faces,unsigned char* marked,double* fractions) noexcept {
  const auto status=engine_.finish(ticket_,{&view_,1});
  if(!status) return status;
  for(const auto& slot:slots_) {
    auto read=[&](std::size_t k){ return view_.unchecked(slot.outer,static_cast<std::uint8_t>(k)); };
    auto* y=species_?fractions+slot.ghost*species_:nullptr;
    for(std::size_t k=0;k<species_;++k) y[k]=read(10+k);
    faces[slot.ghost]={read(0),read(1),read(2),{read(3),read(4),read(5)},
                       read(6),read(7),read(8),{y,species_}};
    marked[slot.ghost]=read(9)!=0.;
  }
  return {};
}

Status GasExchange::labels(std::uint16_t* tags) noexcept {
  // One exchange at setup. Use the exact slots reserved for the RK stages.
  ++view_.revision;
  for(const auto& slot:slots_) view_.unchecked(slot.inner,0)=double(tags[slot.cell]);
  auto status=engine_.begin(1,{&view_,1},ticket_);
  if(status) status=engine_.finish(ticket_,{&view_,1});
  if(!status) return status;
  for(const auto& slot:slots_) tags[slot.ghost]=std::uint16_t(view_.unchecked(slot.outer,0));
  return {};
}

Status GasExchange::widths(Real3* spacing) noexcept {
  ++view_.revision;
  for(const auto& slot:slots_) {
    const auto h=spacing[slot.cell];
    view_.unchecked(slot.inner,0)=h.x;
    view_.unchecked(slot.inner,1)=h.y;
    view_.unchecked(slot.inner,2)=h.z;
  }
  auto status=engine_.begin(1,{&view_,1},ticket_);
  if(status) status=engine_.finish(ticket_,{&view_,1});
  if(!status) return status;
  for(const auto& slot:slots_)
    spacing[slot.ghost]={view_.unchecked(slot.outer,0),view_.unchecked(slot.outer,1),
                         view_.unchecked(slot.outer,2)};
  return {};
}

Status GasExchange::gradients(unsigned stage,std::array<double,9>* values) noexcept {
  // Complete primitive halos first. Exchanging the owned gradients next
  // also supplies tangential differences across a corner of four patches.
  ++view_.revision;
  for(const auto& slot:slots_)
    for(std::uint8_t k=0;k<9;++k) view_.unchecked(slot.inner,k)=values[slot.cell][k];
  auto status=engine_.begin(static_cast<StageId>(stage),{&view_,1},ticket_);
  if(status) status=engine_.finish(ticket_,{&view_,1});
  if(!status) return status;
  for(const auto& slot:slots_)
    for(std::uint8_t k=0;k<9;++k) values[slot.ghost][k]=view_.unchecked(slot.outer,k);
  return {};
}

// Reuse the established three-layer maps and the idle halo buffer. Only
// transverse neighbors along the current pass need the previous result.
// A subsequent pass thus has corner data without diagonal messages.
Status GasExchange::planes(unsigned d,std::size_t rows,std::size_t width,double* fields) noexcept {
  const auto owned=total_-slots_.size();
  const auto n=rows*depth_;
  if(n*width>data_.size() || n*width>INT_MAX) return kInvalid;
  for(unsigned side=2*d;side<=2*d+1;++side) {
    const auto other=side^1U;
    if(peer(side)) {
      const auto* first=slots_.data()+(offsets_[side]-owned);
      for(std::size_t i=0;i<n;++i)
        std::copy_n(fields+width*first[i].cell,width,data_.data()+i*width);
    }
    const int tag=310+int(side);
    const auto status=MPI_Sendrecv(data_.data(),int(n*width),MPI_DOUBLE,peers_[side],tag,
        fields+width*offsets_[other],int(n*width),MPI_DOUBLE,peers_[other],tag,comm_,MPI_STATUS_IGNORE);
    if(status!=MPI_SUCCESS) return kComm;
  }
  return {};
}

Status GasExchange::transfer(unsigned d,std::size_t count,double* send,double* receive) const noexcept {
  const int tag=301+int(d);
  const int error=MPI_Sendrecv(send,int(count),MPI_DOUBLE,peers_[2*d+1],tag,
                               receive,int(count),MPI_DOUBLE,peers_[2*d],tag,comm_,MPI_STATUS_IGNORE);
  return error==MPI_SUCCESS?Status{}:kComm;
}
}  // namespace hundun::detail
