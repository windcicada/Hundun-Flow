// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12


#pragma once
#include <mpi.h>

#if defined(_WIN32) && MPI_VERSION < 3
// MPI 2 Microsoft SDK declarations lack const on non-modified send
// buffers. Only adapt the three legacy C prototypes used by this target.
#include <cstdint>
#ifndef MPI_UINT8_T
static_assert(sizeof(unsigned char)==sizeof(std::uint8_t));
#define MPI_UINT8_T MPI_UNSIGNED_CHAR
#endif
#ifndef MPI_UINT64_T
static_assert(sizeof(unsigned long long)==sizeof(std::uint64_t));
#define MPI_UINT64_T MPI_UNSIGNED_LONG_LONG
#endif
template<class T> inline int hf_legacy_allreduce(const T* p,void* q,int n,MPI_Datatype t,MPI_Op op,MPI_Comm comm) {
  return MPI_Allreduce(const_cast<T*>(p),q,n,t,op,comm);
}
template<class T> inline int hf_legacy_gather(const T* p,int n,MPI_Datatype t,void* q,int m,MPI_Datatype u,int root,MPI_Comm comm) {
  return MPI_Gather(const_cast<T*>(p),n,t,q,m,u,root,comm);
}
template<class T> inline int hf_legacy_reduce(const T* p,void* q,int n,MPI_Datatype t,MPI_Op op,int root,MPI_Comm comm) {
  return MPI_Reduce(const_cast<T*>(p),q,n,t,op,root,comm);
}
#define MPI_Allreduce hf_legacy_allreduce
#define MPI_Gather hf_legacy_gather
#define MPI_Reduce hf_legacy_reduce

#endif
