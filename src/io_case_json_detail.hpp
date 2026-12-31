// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#pragma once

#include "io_case_detail.hpp"
#include "yyjson.h"
#include <algorithm>
#include <initializer_list>
#include <optional>

namespace hundun::detail { struct AxisSwirl; }

namespace hundun::case_input {

bool has_duplicate_keys(yyjson_val* value, std::size_t depth);

bool object_has_exact_keys(yyjson_val* object,
                           std::initializer_list<std::string_view> required);

inline bool only_keys(yyjson_val* obj,std::initializer_list<std::string_view> allowed) {
  if(!yyjson_is_obj(obj)) return false;
  std::size_t i{},size{};
  yyjson_val* key{};
  yyjson_val* value{};
  yyjson_obj_foreach(obj,i,size,key,value) {
    const std::string_view name(yyjson_get_str(key),yyjson_get_len(key));
    if(std::find(allowed.begin(),allowed.end(),name)==allowed.end()) return false;
  }
  return true;
}

bool root_has_case_keys(yyjson_val* root);

bool parse_immersed_fluid_side(std::string_view value,
                               ImmersedFluidSide& out) noexcept;

bool parse_ibm_reconstruction_policy(
    std::string_view value, IbmReconstructionPolicy& out) noexcept;

std::optional<std::string_view> string_value(yyjson_val* object,
                                             std::string_view key);

bool equals(std::optional<std::string_view> value,
            std::string_view expected) noexcept;

bool parse_geometry(std::string_view value, GeometryKind& out) noexcept;

bool parse_turbulence(std::string_view value, TurbulenceKind& out) noexcept;
bool turbulence_options(yyjson_val* obj, TurbulenceKind kind,
                        double& smagorinsky, bool allow_wall) noexcept;

bool parse_pressure_reference(std::string_view value,
                              PressureReferenceKind& out) noexcept;

bool parse_transported_scalar_role(std::string_view value,
                                   TransportedScalarRole& out) noexcept;

bool parse_boundary_face(yyjson_val* value, BoundaryFaceSpec& out);

bool parse_solver_controls(yyjson_val* value, SolverSpec& out) noexcept;

bool parse_schemes_object(yyjson_val* value, SchemeSpec& out) noexcept;

bool parse_time_object(yyjson_val* value, TimeControlSpec& out) noexcept;

bool parse_uint32(yyjson_val* value,std::uint32_t& out) noexcept;
bool parse_reversible(yyjson_val *value, bool blocks, SpraySpec &s) noexcept;
bool parse_spray(yyjson_val *value, SpraySpec &s, bool blocks = false);
bool parse_injectors(yyjson_val* injectors, std::vector<SprayInjectionSpec>& out);

bool parse_reaction(yyjson_val* value, ReactionSpec& out);

bool finite_real(yyjson_val* value, double& out) noexcept;

bool parse_real3(yyjson_val* value, Real3& out) noexcept;

bool parse_positive_real3(yyjson_val* value, Real3& out) noexcept;

bool parse_optional_positive_real3(yyjson_val* value, bool& present,
                                   Real3& out) noexcept;

bool parse_optional_cells(yyjson_val* value, bool& present,
                          Int3& out) noexcept;

bool parse_swirl(yyjson_val* value, InletSwirl& out);
bool parse_swirl(yyjson_val* value, detail::AxisSwirl& out);

bool parse_inlet_rows(yyjson_val* value, InletRows& rows);
bool parse_patch_inlets(yyjson_val* value, PatchInletsSpec& out);

}  // namespace hundun::case_input
