// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "io_block_files_detail.hpp"
#include "io_case_json_detail.hpp"

namespace hundun::detail::pressure_io {

inline constexpr char nonlinear[]="nonlinear_tolerance";
inline constexpr char relative[]="linear_relative_tolerance";
inline constexpr char absolute[]="linear_absolute_tolerance";
inline constexpr char policy[]="linear_policy";

// An explicit default still requests these controls on the selected solver.
inline bool specified(yyjson_val* obj) noexcept {
  return yyjson_obj_get(obj,nonlinear) || yyjson_obj_get(obj,relative) ||
         yyjson_obj_get(obj,absolute) || yyjson_obj_get(obj,policy);
}

inline bool engineering_keys(yyjson_val* obj) {
  return case_input::only_keys(obj,{"time_integrator","resolve_frequency_hz","flux","coupling",
                                    "local_opening_step","wall_trace","imex_table",nonlinear,relative,absolute,policy});
}

inline bool native_keys(yyjson_val* obj) {
  return case_input::only_keys(obj,{nonlinear,relative,absolute,policy});
}

inline bool read(yyjson_val* obj,PressureTolerances& out) {
  using namespace case_input;
  PressureTolerances t;
  if(auto* value=yyjson_obj_get(obj,nonlinear))
    if(!finite_real(value,t.nonlinear) || t.nonlinear<=0. || t.nonlinear>=1.) return false;
  if(auto* value=yyjson_obj_get(obj,relative))
    if(!finite_real(value,t.relative) || t.relative<=0. || t.relative>=1.) return false;
  if(auto* value=yyjson_obj_get(obj,absolute))
    if(!finite_real(value,t.absolute) || t.absolute<0.) return false;
  if(yyjson_obj_get(obj,policy)) {
    const auto choice=string_value(obj,policy);
    if(choice!="fixed" && choice!="inexact") return false;
    t.inexact=choice=="inexact";
  }
  out=t;
  return true;
}

}  // namespace hundun::detail::pressure_io
