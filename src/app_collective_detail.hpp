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

}  // namespace hundun::detail::slab
#endif
