// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12


#pragma once
#if defined(HUNDUN_COAST_RUNTIME) && defined(HUNDUN_CUDA)

#include "app_step_detail.hpp"

#include <climits>
#include <cstdio>
#include <exception>
#include <type_traits>

namespace hundun::detail::slab {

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

// Blocking transfers are only used at setup and explicit output, after
// the reader or step has finished its own communication. Only the owner
// and the device leader participate. Unrelated ranks never see a field.
template<class T>
bool transfer(CoastBlock& a,T* data,std::size_t n,int peer,bool publish) {
  static_assert(std::is_trivially_copyable_v<T>);
  if(!n)return true;
  if(peer<=0 || (a.rank && a.rank!=peer) || n>std::size_t(INT_MAX)/sizeof(T))return false;
  const int bytes=int(n*sizeof(T)),tag=24005;
  if(a.rank==(publish ? 0 : peer))
    return MPI_Send(data,bytes,MPI_BYTE,publish ? peer : 0,tag,a.comm)==MPI_SUCCESS;
  return MPI_Recv(data,bytes,MPI_BYTE,publish ? 0 : peer,tag,a.comm,MPI_STATUS_IGNORE)==MPI_SUCCESS;
}

}  // namespace hundun::detail::slab
#endif
