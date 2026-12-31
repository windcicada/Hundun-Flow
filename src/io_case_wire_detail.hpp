// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#pragma once

#include "io_case_detail.hpp"

namespace hundun::case_input {

inline constexpr std::uint8_t kLegacyWireVersion = 9U;

inline constexpr std::uint8_t kLegacyPressureAlgorithmWireVersion = 10U;

inline constexpr std::uint8_t kWireVersion = 11U;

inline constexpr std::uint8_t kPressureAlgorithmWireVersion = 12U;

inline constexpr std::uint8_t kSimpleWireVersion = 13U;

inline constexpr std::uint8_t kSimplePressureAlgorithmWireVersion = 14U;

inline constexpr std::uint8_t kReferenceAxesWireVersion = 15U;

inline constexpr std::uint8_t kReferenceAxesPressureAlgorithmWireVersion = 16U;

inline constexpr std::uint8_t kReferenceAxesSimpleWireVersion = 17U;

inline constexpr std::uint8_t kReferenceAxesSimplePressureAlgorithmWireVersion = 18U;

inline constexpr std::uint8_t kReactionWireFlag = 128U;

inline constexpr std::uint8_t kSprayWireFlag = 64U;

// An envelope around an unchanged base case wire, followed by explicit import
// geometry and inlet-patch extensions. Existing case wires remain unchanged.
inline constexpr std::uint8_t kPatchInletsWireVersion = 19U;
// In the extension payload, retain 0 for absent and 1 for constant windows.
// Readers without support for spatial directions reject 2 before the payload.
inline constexpr std::uint8_t kProfiledInlets = 2U;
inline constexpr std::uint8_t kInletFaces = 4U; // sparse file follows inline states

inline constexpr std::uint8_t kCflBandWireVersion = 20U;

inline constexpr std::uint8_t kSmagorinskyWireVersion = 21U;

inline constexpr std::uint8_t kSprayEvaporationWireVersion = 22U;

inline constexpr std::uint8_t kCflDefinitionWireVersion = 23U;

inline constexpr std::uint8_t kReferenceOuterWireVersion = 24U;

inline constexpr std::uint8_t kFuelWireVersion = 25U;

// Source cp/R on both sides of a mechanism-derived NASA7 join.
inline constexpr std::uint8_t kMaterialWireVersion = 26U;
inline constexpr std::uint8_t kMixtureWireVersion = 27U;
// Optional source prefix before the NASA7 record, only for a standalone phase.
inline constexpr std::uint8_t kPhaseWireVersion = 28U;
inline constexpr std::uint8_t kDiffusionWireVersion = 29U;
inline constexpr std::uint8_t kHeatWireVersion = 30U;
inline constexpr std::uint8_t kActivationWireVersion = 31U;

}  // namespace hundun::case_input
