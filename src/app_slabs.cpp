// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12


#if defined(HUNDUN_COAST_RUNTIME) && defined(HUNDUN_CUDA)
#include "app_resident_detail.hpp"

#include <algorithm>
#include <climits>
#include <cstdio>
#include <cstring>
#include <type_traits>

namespace hundun::detail {
namespace {

// Both ranks keep their original reader, boundary labels and checkpoint
// ownership. Only rank zero opens the GPU. Static arrays are transferred
// once at setup. During a step the host exchanges diagnostic records only.
template<class T>
bool share(T* dst,std::size_t n,int root,MPI_Comm comm) {
  static_assert(std::is_trivially_copyable_v<T>);
  if(n>std::size_t(INT_MAX)/sizeof(T))return false;
  return !n || MPI_Bcast(dst,int(n*sizeof(T)),MPI_BYTE,root,comm)==MPI_SUCCESS;
}

template<class Op>
bool together(CoastBlock& a,const char* phase,Op op) {
  bool ok=false;
  try {ok=op();}
  catch(const std::exception& e) {
    std::fprintf(stderr,"CUDA slab %d %s: %s\n",a.rank,phase,e.what());
  }
  return a.minimum(ok ? 1.f : 0.f)>0.f;
}

struct Entry {
  char name[64]{};
  std::array<int,8> shape;
  int type,count;
  bool saved;
};

bool exchange(BlockArray& b,int sender,MPI_Comm comm) {
  return std::visit([&](auto& v){return share(v.data(),v.size(),sender,comm);},b.values);
}

bool describe(CoastBlock& a,std::vector<Entry>& tables) {
  for(const auto& item:a.arrays) {
    const auto& key=item.first;
    const auto& src=item.second;
    Entry e{};
    const auto bytes=std::visit([](auto& v){return v.size()*sizeof(v[0]);},src.values);
    if(!bytes)continue;
    if(key.size()>=sizeof(e.name) || bytes>INT_MAX)return false;
    std::copy(key.begin(),key.end(),e.name);
    e.shape=src.shape;
    e.saved=key!="dtim" && key!="istep" && key!="niter" && key!="fstat" &&
      key!="random" && key!="tcr_map" &&
      std::find(a.saved.begin(),a.saved.end(),key)!=a.saved.end();
    e.type=int(src.values.index());
    e.count=int(std::visit([](auto& v){return v.size();},src.values));
    tables.push_back(e);
  }
  return !tables.empty() && tables.size()<INT_MAX/sizeof(Entry);
}

void configure(CoastBlock& b,const CoastBlock& a,int nx,const std::vector<Entry>& list) {
  b.rank=1;
  b.blocks_x=2; b.blocks_z=1;
  b.nx=nx; b.ny=a.ny; b.nz=a.nz;
  b.sy=b.nx+4; b.sz=b.sy*(b.ny+4); b.n=b.sz*(b.nz+4);
  b.dt=a.dt; b.small=a.small;
  b.pdf=a.pdf;
  b.smagorinsky=a.smagorinsky;
  b.archive_absolute=a.archive_absolute;
  b.acoustic=a.acoustic;
  b.mean_outlet=a.mean_outlet;
  b.back_pressure=a.back_pressure;
  b.scheme_d=a.scheme_d;
  b.use_ij=a.use_ij;
  for(const auto& e:list) {
    auto& arr=b.arrays[e.name];
    if(e.type==0)arr.allocate<int>(e.count);
    else if(e.type==1)arr.allocate<float>(e.count);
    else if(e.type==2)arr.allocate<double>(e.count);
    else throw std::runtime_error("incompatible block array");
    arr.shape=e.shape;
  }
}

bool clone_peer(CoastBlock& a,std::unique_ptr<CoastBlock>& mirror,std::vector<std::string>& state) {
  char processor[MPI_MAX_PROCESSOR_NAME+1]{},leader[MPI_MAX_PROCESSOR_NAME+1]{};
  int len=0;
  if(MPI_Get_processor_name(processor,&len)!=MPI_SUCCESS)return false;
  if(!a.rank)std::copy_n(processor,len,leader);
  int dims[]={a.nx,a.ny,a.nz};
  if(!share(leader,sizeof(leader),0,a.comm) || !share(dims,3,1,a.comm))return false;
  std::vector<Entry> tables;
  if(!together(a,"shape",[&]{
    return !std::strcmp(processor,leader) && a.nx>=2 && a.ny==dims[1] && a.nz==dims[2] &&
           a.use_ij && !a.reuse_amg && !a.shared && !a.variable_gas && !a.liquid &&
           a.acoustic && a.mean_outlet && !a.radiation_outlet && !a.has("sample_clock") &&
           a.n==device::Shape{a.nx,a.ny,a.nz}.full() && (!a.rank || describe(a,tables));
  }))return false;
  int count=int(tables.size());
  if(!share(&count,1,1,a.comm) || !together(a,"entries",[&]{
    tables.resize(count);
    return true;
  }) || !share(tables.data(),tables.size(),1,a.comm))return false;
  if(!together(a,"mirror",[&]{
    // Use one manifest from the original owner, including on recovery
    // when record order can differ between native checkpoint files.
    for(const auto& e:tables)if(e.saved)state.emplace_back(e.name);
    if(!a.rank) {
      mirror=std::make_unique<CoastBlock>(a.comm);
      configure(*mirror,a,dims[0],tables);
    }
    return true;
  }))return false;
  auto& peer=a.rank ? a : *mirror;
  std::size_t fields=0;
  for(const auto& e:tables) {
    if(!exchange(peer.arrays.at(e.name),1,a.comm))return false;
    fields+=std::size_t(e.count)*(e.type==2 ? sizeof(double) : sizeof(float));
  }
  if(!a.rank)std::printf("CUDA_DOMAIN peer_setup_arrays_B=%llu output_fields=%zu\n",
                         (unsigned long long)fields,state.size());
  return true;
}

}  // namespace

bool GasRun::bind_pair(CoastBlock& a,const CaseConfig& c,const ReactingModel& m) {
  peer_state.clear();
  if(!clone_peer(a,mirror,peer_state))return false;
  return together(a,"connect",[&]{
    data.motion.sweep.resize(c.sweeps);
    if(a.rank)return true;
    if(!bind(a,c,m) || !adjacent.bind(*mirror,c,m))return false;
    device::Slab slabs[]={{run.get(),&gas},{adjacent.run.get(),&adjacent.gas}};
    domain.reset(device::connect(slabs,2));
    if(domain)std::printf("CUDA_DOMAIN ranks=2 cards=1 root=0 x=%d+%d y=%d z=%d\n",
                          a.nx,mirror->nx,a.ny,a.nz);
    return bool(domain);
  });
}

bool GasRun::advance_pair(CoastBlock& a,int step) {
  if(!together(a,"advance",[&]{
    if(a.rank)return true;
    return domain && device::committed(*run)==step && a.dt==gas.input.dt &&
           device::advance_gas(*domain,data,partial) && device::committed(*run)==step+1;
  }))return false;
  // The original per-rank screen still reduces the physical observations.
  // No field, active set, linear vector or matrix is gathered here.
  return share(&data.control,1,0,a.comm) && share(data.pdf,10,0,a.comm) &&
         share(data.motion.sweep.data(),data.motion.sweep.size(),0,a.comm) &&
         share(&data.times,1,0,a.comm) && share(&partial[1],1,0,a.comm);
}

bool GasRun::output_pair(CoastBlock& a,bool visit) {
  // Both native ranks own the same schema except for rank zero's RNG.
  // The caller has already updated each rank's clock, so no peer clock
  // or immutable wall statistics are sent back from the device owner.
  if(!together(a,"publish",[&]{
    if(a.rank)return true;
    *mirror->i("istep")=*a.i("istep");
    return device::publish_image(a,*run,gas,visit) &&
           device::publish_image(*mirror,*adjacent.run,adjacent.gas,visit);
  }))return false;
  auto& target=a.rank ? a : *mirror;
  for(const auto& key:peer_state)
    if(!exchange(target.arrays.at(key),0,a.comm))return false;
  if((visit || a.archive_absolute) && !exchange(target.arrays.at("absolute_p"),0,a.comm))return false;
  if(visit && a.scheme_d)for(const auto* key:{"tcr_kappa","tcr_eta","tcr_status"})
    if(!exchange(target.arrays.at(key),0,a.comm))return false;
  return true;
}

}  // namespace hundun::detail
#endif
