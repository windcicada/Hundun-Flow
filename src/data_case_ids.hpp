// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "case.hpp"

#include <cstdint>
#include <type_traits>

namespace hundun::case_id {

// These bytes are part of the case broadcast and continuation fingerprints.
// Keep existing codes when reordering C++ declarations. Gaps are allowed.
// Coupling is encoded by the case envelope. TCR history tags are registered
// with their model in pdf_mix_registry_detail.hpp.
template<class T> struct Entry {
  T value;
  std::uint8_t code;
};
template<class T> struct Table;

template<> struct Table<LinearAlgorithm> {
  static constexpr Entry<LinearAlgorithm> entries[] = {
      {LinearAlgorithm::pcg, 0},
      {LinearAlgorithm::fgmres, 1},
      {LinearAlgorithm::bicgstab, 2},
  };
};

template<> struct Table<CouplingKind> {
  static constexpr Entry<CouplingKind> entries[] = {
      {CouplingKind::piso, 0},
      {CouplingKind::simple, 1},
      {CouplingKind::outer_corrected, 2},
  };
};

template<> struct Table<MgCorrectionScaling> {
  static constexpr Entry<MgCorrectionScaling> entries[] = {
      {MgCorrectionScaling::residual_minimizing, 0},
      {MgCorrectionScaling::unit_linear, 1},
  };
};

template<> struct Table<GeometryKind> {
  static constexpr Entry<GeometryKind> entries[] = {
      {GeometryKind::uniform, 0},
      {GeometryKind::tensor_stretched, 1},
      {GeometryKind::runtime_axes_v1, 2},
  };
};

template<> struct Table<TurbulenceKind> {
  static constexpr Entry<TurbulenceKind> entries[] = {
      {TurbulenceKind::none, 0},
      {TurbulenceKind::wale, 1},
      {TurbulenceKind::vreman_wall_function, 2},
      {TurbulenceKind::vreman, 3},
      {TurbulenceKind::smagorinsky, 4},
  };
};

template<> struct Table<TimeControlKind> {
  static constexpr Entry<TimeControlKind> entries[] = {
      {TimeControlKind::fixed, 0},
      {TimeControlKind::adaptive_flow, 1},
      {TimeControlKind::adaptive_acoustic, 2},
  };
};

template<> struct Table<PressureReferenceKind> {
  static constexpr Entry<PressureReferenceKind> entries[] = {
      {PressureReferenceKind::boundary_absolute, 0},
      {PressureReferenceKind::closed_mass, 1},
  };
};

template<> struct Table<BoundaryKind> {
  static constexpr Entry<BoundaryKind> entries[] = {
      {BoundaryKind::none, 0},
      {BoundaryKind::velocity_inlet, 1},
      {BoundaryKind::mass_flow_inlet, 2},
      {BoundaryKind::static_state_inlet, 3},
      {BoundaryKind::total_state_inlet, 4},
      {BoundaryKind::pressure_outlet, 5},
      {BoundaryKind::nscbc_inlet, 6},
      {BoundaryKind::nscbc_outlet, 7},
      {BoundaryKind::no_slip_wall, 8},
      {BoundaryKind::moving_wall, 9},
      {BoundaryKind::slip, 10},
      {BoundaryKind::symmetry, 11},
      {BoundaryKind::periodic, 12},
      {BoundaryKind::adiabatic_wall, 13},
      {BoundaryKind::isothermal_wall, 14},
      {BoundaryKind::heat_flux_wall, 15},
      {BoundaryKind::zero_gradient_mass_outlet, 16},
  };
};

template<> struct Table<ScalarBoundaryKind> {
  static constexpr Entry<ScalarBoundaryKind> entries[] = {
      {ScalarBoundaryKind::dirichlet, 0},
      {ScalarBoundaryKind::normal_flux, 1},
      {ScalarBoundaryKind::zero_gradient, 2},
      {ScalarBoundaryKind::convective, 3},
  };
};

template<> struct Table<TransportedScalarRole> {
  static constexpr Entry<TransportedScalarRole> entries[] = {
      {TransportedScalarRole::species, 0},
      {TransportedScalarRole::passive_scalar, 1},
  };
};

template<> struct Table<ConvectionScheme> {
  static constexpr Entry<ConvectionScheme> entries[] = {
      {ConvectionScheme::central2, 0},
      {ConvectionScheme::limited_central2, 1},
      {ConvectionScheme::tvd2, 2},
  };
};

template<> struct Table<DiffusionScheme> {
  static constexpr Entry<DiffusionScheme> entries[] = {
      {DiffusionScheme::central2, 0},
  };
};

template<> struct Table<TimeScheme> {
  static constexpr Entry<TimeScheme> entries[] = {
      {TimeScheme::backward_euler, 0},
      {TimeScheme::variable_bdf2, 1},
      {TimeScheme::cn_be, 2},
  };
};

template<> struct Table<TransportLaw> {
  static constexpr Entry<TransportLaw> entries[] = {
      {TransportLaw::constant, 0},
      {TransportLaw::sutherland, 1},
      {TransportLaw::nasa_air, 2},
      {TransportLaw::perry, 3},
      {TransportLaw::kerosene_vapor, 4},
  };
};

template<> struct Table<ImmersedFluidSide> {
  static constexpr Entry<ImmersedFluidSide> entries[] = {
      {ImmersedFluidSide::outside, 0},
      {ImmersedFluidSide::inside, 1},
  };
};

template<> struct Table<IbmReconstructionPolicy> {
  static constexpr Entry<IbmReconstructionPolicy> entries[] = {
      {IbmReconstructionPolicy::strict_quadratic, 0},
      {IbmReconstructionPolicy::adaptive_order, 1},
  };
};

template<> struct Table<ReactionMode> {
  static constexpr Entry<ReactionMode> entries[] = {
      {ReactionMode::none, 0},
      {ReactionMode::finite_rate_mean, 1},
      {ReactionMode::pasr_algebraic_v1, 2},
      {ReactionMode::esf_tpdf, 3},
  };
};

template<> struct Table<TcrMode> {
  static constexpr Entry<TcrMode> entries[] = {
      {TcrMode::off, 0},
      {TcrMode::shadow, 1},
      {TcrMode::experimental, 2},
      {TcrMode::validated, 3},
  };
};

template<> struct Table<ReactionSpec::Representation> {
  static constexpr Entry<ReactionSpec::Representation> entries[] = {
      {ReactionSpec::Representation::external_provider, 0},
      {ReactionSpec::Representation::analytic_isomer, 1},
      {ReactionSpec::Representation::direct_cantera, 2},
  };
};

template<> struct Table<SprayBreakupModel> {
  static constexpr Entry<SprayBreakupModel> entries[] = {
      {SprayBreakupModel::none, 0},
      {SprayBreakupModel::tab, 1},
      {SprayBreakupModel::stochastic_sgs, 2},
  };
};

template<> struct Table<spray::EvaporationModel> {
  static constexpr Entry<spray::EvaporationModel> entries[] = {
      {spray::EvaporationModel::abramzon_sirignano, 0},
      {spray::EvaporationModel::thick_exchange, 1},
  };
};

template<> struct Table<ConvectiveCflDefinition> {
  static constexpr Entry<ConvectiveCflDefinition> entries[] = {
      {ConvectiveCflDefinition::outgoing_sum, 0},
      {ConvectiveCflDefinition::directional_max, 1},
  };
};

inline constexpr std::uint8_t unknown = 0xff;

template<class T>
constexpr bool unique_codes() noexcept {
  for (const auto& a : Table<T>::entries) {
    if (a.code == unknown) return false;
    if constexpr (std::is_same_v<T, PressureReferenceKind>)
      if (a.code & 0x10) return false;  // fixed pressure flag
    if constexpr (std::is_same_v<T, TcrMode>)
      if (a.code & 0x30) return false;  // history tag
    for (const auto& b : Table<T>::entries)
      if (&a != &b && (a.value == b.value || a.code == b.code)) return false;
  }
  return true;
}

template<class T>
constexpr std::uint8_t encode(T value) noexcept {
  static_assert(unique_codes<T>(), "duplicate or reserved case code");
  for (const auto& entry : Table<T>::entries)
    if (entry.value == value) return entry.code;
  return unknown;
}

template<class T>
constexpr bool known(T value) noexcept {
  return encode(value) != unknown;
}

template<class T>
constexpr bool decode(std::uint8_t code, T& value) noexcept {
  static_assert(unique_codes<T>(), "duplicate or reserved case code");
  for (const auto& entry : Table<T>::entries) {
    if (entry.code == code) {
      value = entry.value;
      return true;
    }
  }
  return false;
}

template<class T>
constexpr bool round_trips() noexcept {
  T value{};
  for (const auto& entry : Table<T>::entries)
    if (!decode(entry.code, value) || value != entry.value || encode(value) != entry.code)
      return false;
  return !decode(unknown, value);
}

}  // namespace hundun::case_id
