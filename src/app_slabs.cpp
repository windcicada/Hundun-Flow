// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12


#if defined(HUNDUN_COAST_RUNTIME) && defined(HUNDUN_CUDA)
#include "app_resident_detail.hpp"

#include <algorithm>
#include <climits>
#include <cstdio>
#include <cstring>
#include "app_collective_detail.hpp"

namespace hundun::detail {
using slab::share;
using slab::together;
namespace {

// All ranks keep their original reader, boundary labels and checkpoint
// ownership. Only rank zero opens the GPU. Static arrays are transferred
// once at setup. During a step the host exchanges diagnostic records only.
struct Entry {
  char name[64]{};
  std::array<int,8> shape;
  int type,count;
  bool saved;
};

bool exchange(CoastBlock& a,BlockArray& b,int owner,bool publish) {
  return std::visit([&](auto& v){return slab::transfer(a,v.data(),v.size(),owner,publish);},b.values);
}

bool describe(CoastBlock& a,std::vector<Entry>& tables) {
  for(const auto& item:a.arrays) {
    const auto& key=item.first;
    // Statistics and probe clocks have a separate, rank-local commit.
    if(key.compare(0,7,"sample_")==0)continue;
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

void configure(CoastBlock& b,const CoastBlock& a,int rank,int nx,int nz,const std::vector<Entry>& list) {
  b.rank=rank;
  b.blocks_x=a.blocks_x; b.blocks_z=a.blocks_z;
  b.nx=nx; b.ny=a.ny; b.nz=nz;
  b.sy=b.nx+4; b.sz=b.sy*(b.ny+4); b.n=b.sz*(b.nz+4);
  b.dt=a.dt; b.small=a.small;
  b.pdf=a.pdf;
  b.smagorinsky=a.smagorinsky;
  b.archive_absolute=a.archive_absolute;
  b.acoustic=a.acoustic;
  b.mean_outlet=a.mean_outlet;
  b.radiation_outlet=a.radiation_outlet;
  b.feed_rate=a.feed_rate;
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

bool clone_readers(CoastBlock& a,GasRun& g) {
  const int ranks=a.blocks_x*a.blocks_z;
  char processor[MPI_MAX_PROCESSOR_NAME+1]{},leader[MPI_MAX_PROCESSOR_NAME+1]{};
  int len=0;
  if(MPI_Get_processor_name(processor,&len)!=MPI_SUCCESS)return false;
  if(!a.rank)std::copy_n(processor,len,leader);
  if(!share(leader,sizeof(leader),0,a.comm))return false;

  std::vector<Entry> local;
  std::vector<std::array<int,4>> metadata;
  std::vector<std::vector<Entry>> tables;
  if(!together(a,"shape",[&]{
    if(a.rank) {
      if(!describe(a,local))return false;
      for(const auto& e:local)if(e.saved)g.output_keys.emplace_back(e.name);
    } else {
      metadata.resize(ranks);
      tables.resize(ranks-1);
      g.peers.resize(ranks-1);
      g.partial.resize(ranks);
    }
    return !std::strcmp(processor,leader) && a.nx>=2 && a.nz>=2 &&
           a.use_ij && !a.reuse_amg && !a.shared && !a.variable_gas && !a.liquid &&
           a.acoustic && (a.mean_outlet!=a.radiation_outlet) &&
           a.n==device::Shape{a.nx,a.ny,a.nz}.full();
  }))return false;
  std::array<int,4> shape{a.nx,a.ny,a.nz,int(local.size())};
  if(MPI_Gather(shape.data(),4,MPI_INT,metadata.data(),4,MPI_INT,0,a.comm)!=MPI_SUCCESS)return false;

  if(!together(a,"shape compatibility",[&]{
    if(!a.rank)for(int r=1;r<ranks;++r) {
      const auto& e=metadata[r];
      if(e[0]!=metadata[r%a.blocks_x][0] || e[1]!=a.ny ||
         e[2]!=metadata[(r/a.blocks_x)*a.blocks_x][2] || e[3]<1)return false;
      tables[r-1].resize(e[3]);
    }
    return true;
  }))return false;

  // Recover each owner's actual record order, including a restart with
  // different native ordering or rank-zero-only RNG records.
  if(a.rank) {
    if(!slab::transfer(a,local.data(),local.size(),a.rank,false))return false;
  } else for(int r=1;r<ranks;++r) {
    auto& t=tables[r-1];
    if(!slab::transfer(a,t.data(),t.size(),r,false))return false;
  }
  if(!together(a,"mirror",[&]{
    if(!a.rank)for(int r=1;r<ranks;++r) {
      auto& b=g.peers[r-1];
      for(const auto& e:tables[r-1])if(e.saved)b.keys.emplace_back(e.name);
      b.mesh=std::make_unique<CoastBlock>(a.comm);
      configure(*b.mesh,a,r,metadata[r][0],metadata[r][2],tables[r-1]);
    }
    return true;
  }))return false;
  if(a.rank) {
    for(const auto& e:local)if(!exchange(a,a.arrays.at(e.name),a.rank,false))return false;
  } else for(int r=1;r<ranks;++r) {
    auto& b=g.peers[r-1];
    std::size_t fields=0;
    for(const auto& e:tables[r-1]) {
      if(!exchange(a,b.mesh->arrays.at(e.name),r,false))return false;
      fields+=std::size_t(e.count)*(e.type==2 ? sizeof(double) : sizeof(float));
    }
    std::printf("CUDA_DOMAIN peer_setup_arrays_B=%llu output_fields=%zu rank=%d shape=%dx%dx%d\n",
                (unsigned long long)fields,b.keys.size(),r,b.mesh->nx,b.mesh->ny,b.mesh->nz);
  }
  return true;
}

}  // namespace

bool GasRun::bind_grid(CoastBlock& a,const CaseConfig& c,const ReactingModel& m) {
  if(!clone_readers(a,*this))return false;
  return together(a,"connect",[&]{
    data.motion.sweep.resize(c.sweeps);
    if(a.rank)return true;
    if(!bind(a,c,m))return false;
    std::vector<device::Slab> slabs{{run.get(),&gas}};
    for(auto& p:peers) {
      if(!p.bind(*p.mesh,c,m))return false;
      slabs.push_back({p.run.get(),&p.gas});
    }
    domain.reset(device::connect(slabs.data(),int(slabs.size()),a.blocks_x));
    if(domain)std::printf("CUDA_DOMAIN ranks=%zu cards=1 root=0 blocks_x=%d blocks_z=%d\n",
                          slabs.size(),a.blocks_x,a.blocks_z);
    return bool(domain);
  });
}

bool GasRun::advance_grid(CoastBlock& a,int step) {
  if(!together(a,"advance",[&]{
    if(a.rank)return true;
    return domain && device::committed(*run)==step && a.dt==gas.input.dt &&
           device::advance_gas(*domain,data,partial.data()) && device::committed(*run)==step+1;
  }))return false;
  // Preserve the original rank-local screen reductions. No field, active
  // set, linear vector or matrix is gathered between consecutive steps.
  const int n=int(sizeof(device::Observation));
  return share(&data.control,1,0,a.comm) && share(data.pdf,10,0,a.comm) &&
         share(data.motion.sweep.data(),data.motion.sweep.size(),0,a.comm) &&
         share(&data.times,1,0,a.comm) &&
         MPI_Scatter(partial.data(),n,MPI_BYTE,&local,n,MPI_BYTE,0,a.comm)==MPI_SUCCESS;
}

bool GasRun::output_grid(CoastBlock& a,bool visit) {
  if(!together(a,"publish",[&]{
    if(a.rank)return true;
    if(!device::publish_image(a,*run,gas,visit))return false;
    for(auto& p:peers) {
      *p.mesh->i("istep")=*a.i("istep");
      if(!device::publish_image(*p.mesh,*p.run,p.gas,visit))return false;
    }
    return true;
  }))return false;
  auto publish=[&](CoastBlock& b,const std::vector<std::string>& keys){
    for(const auto& key:keys)if(!exchange(a,b.arrays.at(key),b.rank,true))return false;
    if((visit || a.archive_absolute) && !exchange(a,b.arrays.at("absolute_p"),b.rank,true))return false;
    if(visit && a.scheme_d)for(const auto* key:{"tcr_kappa","tcr_eta","tcr_status"})
      if(!exchange(a,b.arrays.at(key),b.rank,true))return false;
    return true;
  };
  if(a.rank)return publish(a,output_keys);
  for(auto& p:peers)if(!publish(*p.mesh,p.keys))return false;
  return true;
}

}  // namespace hundun::detail
#endif
