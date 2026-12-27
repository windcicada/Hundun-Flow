// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12


#pragma once

#include "device_step_detail.hpp"
#include <limits>
#include <new>
#include <type_traits>
#include <vector>

namespace hundun::detail {
struct CoastBlock;
struct CaseConfig;
struct ReactingModel;
namespace device {

// Bind immutable inputs and work buffers once per resident partition.
// Initialization is synchronous. No host pointer survives this call.
struct Arena {
  Resident& run;

  template<class T>
  T* make(std::size_t count) const {
    static_assert(std::is_trivially_copyable_v<T>);
    if(!count || count>std::numeric_limits<std::size_t>::max()/sizeof(T))
      throw std::bad_alloc();
    auto* p=static_cast<T*>(reserve(run,count*sizeof(T)));
    if(!p)throw std::bad_alloc();
    return p;
  }

  template<class T>
  T* init(const T* src,std::size_t count) const {
    auto* p=make<T>(count);
    if(!initialize(run,p,src,sizeof(T)*count))throw std::bad_alloc();
    return p;
  }

  template<class T>
  T* init(const std::vector<T>& src) const {return init(src.data(),src.size());}

  template<class T>
  T* zero(std::size_t count) const {return init(std::vector<T>(count));}
};

// Call in this order after layout validation. Material and momentum share
// the transport geometry, density history and viscosity arrays.
bool bind_transport(Arena&,CoastBlock&,const CaseConfig&,const ReactingModel&,GasStep&);
bool bind_material(Arena&,CoastBlock&,const CaseConfig&,const ReactingModel&,GasStep&);
bool bind_motion(Arena&,CoastBlock&,const CaseConfig&,const ReactingModel&,GasStep&);
bool pack_image(CoastBlock&,Layout,std::vector<unsigned long long>&);
bool publish_image(CoastBlock&,Resident&,const GasStep&,bool visit);

}  // namespace device
}  // namespace hundun::detail
