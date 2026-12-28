// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "physics.hpp"
#include "data_case_ids.hpp"

#include <string_view>

namespace hundun::detail {

// Keep the wall model distinct from the interior eddy viscosity.
// Stable on-disk IDs remain in the case serializer, not the order here.
struct TurbulenceModel {
  const char* name;
  TurbulenceKind kind;
  SubgridKind interior;
  WallTreatmentKind wall;
  double TurbulencePlanSpec::* factor;

  double coefficient(const TurbulencePlanSpec& s) const noexcept {
    return factor ? s.*factor : 0.;
  }
};

inline constexpr TurbulenceModel turbulence_models[] = {
    {"none", TurbulenceKind::none, SubgridKind::none,
     WallTreatmentKind::resolved, nullptr},
    {"vreman", TurbulenceKind::vreman, SubgridKind::vreman,
     WallTreatmentKind::resolved, &TurbulencePlanSpec::vreman_coefficient},
    {"vreman_wall_function", TurbulenceKind::vreman_wall_function, SubgridKind::vreman,
     WallTreatmentKind::equilibrium_wall_function, &TurbulencePlanSpec::vreman_coefficient},
    {"wale", TurbulenceKind::wale, SubgridKind::wale,
     WallTreatmentKind::resolved, &TurbulencePlanSpec::wale_coefficient},
    {"smagorinsky", TurbulenceKind::smagorinsky, SubgridKind::smagorinsky,
     WallTreatmentKind::resolved, &TurbulencePlanSpec::smagorinsky_coefficient}};

inline constexpr const TurbulenceModel* turbulence_model(TurbulenceKind kind) noexcept {
  for (const auto& row : turbulence_models) if (row.kind == kind) return &row;
  return nullptr;
}

inline constexpr const TurbulenceModel* turbulence_model(std::string_view name) noexcept {
  for (const auto& row : turbulence_models) if (row.name == name) return &row;
  return nullptr;
}

static_assert([] {
  for (const auto& row : turbulence_models)
    if (!case_id::known(row.kind) || turbulence_model(row.kind) != &row ||
        turbulence_model(row.name) != &row) return false;
  for (const auto& code : case_id::Table<TurbulenceKind>::entries)
    if (!turbulence_model(code.value)) return false;
  return true;
}(), "Turbulence names and stable IDs must be one-to-one");

inline const char* turbulence_name(TurbulenceKind kind) noexcept {
  const auto* row = turbulence_model(kind);
  return row ? row->name : "unknown";
}

// The schemes supply a physical velocity gradient (1/s), filter widths
// in metres and their own wall gradients. No state updates or allocations.
inline Status eddy_viscosity(SubgridKind closure, const VelocityGradient& gradient,
                             Real3 widths, double isotropic_m, double coefficient,
                             double& kinematic_m2_s) noexcept {
  switch (closure) {
    case SubgridKind::none:
      kinematic_m2_s = 0.;
      return {};
    case SubgridKind::vreman:
      return vreman_kinematic_viscosity(gradient, widths, coefficient, kinematic_m2_s);
    case SubgridKind::wale:
      return wale_kinematic_viscosity(gradient, isotropic_m, coefficient, kinematic_m2_s);
    case SubgridKind::smagorinsky:
      return smagorinsky_kinematic_viscosity(gradient, isotropic_m, coefficient, kinematic_m2_s);
  }
  return {StatusCode::invalid_plan, 876U};
}
}  // namespace hundun::detail
