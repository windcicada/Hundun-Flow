// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#pragma once

#include "app_case_detail.hpp"
#include <array>
#include <filesystem>
#include <string>
#include <string_view>

namespace hundun::case_input {

namespace fs = std::filesystem;

inline constexpr std::size_t kMaxJsonDepth = 32U;

inline constexpr std::size_t kMaxScalarsPerFace = 64U;

inline constexpr std::size_t kMaxTransportedScalars = 64U;

inline constexpr std::size_t kMaxFuelStreams = 256U + 6U;

inline constexpr std::size_t kMaxStableNameBytes = 255U;

enum Detail : std::uint32_t {
  detail_none = 0,
  detail_case_root = 1,
  detail_case_json = 2,
  detail_json_too_large = 3,
  detail_json_syntax = 4,
  detail_json_duplicate_key = 5,
  detail_json_schema = 6,
  detail_json_value = 7,
  detail_reference_count = 8,
  detail_reference_path = 9,
  detail_reference_missing = 10,
  detail_reference_too_large = 11,
  detail_wire = 12,
  detail_collective = 13,
};

bool thermophysics_compatible_with_reference_axes(
    const ThermophysicalSpec& thermophysics, bool reference_axes) noexcept;

Status invalid_case(Detail detail_code) noexcept;

void notify_file_open(int rank) noexcept;

bool format_name(std::string_view value, std::string_view name) noexcept;

bool ordered_domain(const Real3& lower, const Real3& upper) noexcept;

bool componentwise_at_least(const Real3& value,
                            const Real3& minimum) noexcept;

bool componentwise_at_most(const Real3& value,
                           const Real3& maximum) noexcept;

bool focus_less(const FocusRegionSpec& left,
                const FocusRegionSpec& right) noexcept;

bool same_focus(const FocusRegionSpec& left,
                const FocusRegionSpec& right) noexcept;

bool valid_canonical_mesh(const CartesianMeshSpec& mesh) noexcept;

bool valid_name(std::string_view value) noexcept;

bool valid_boundary(const BoundaryFaceSpec& face);

bool valid_transported_scalars(
    const std::vector<TransportedScalarSpec>& scalars);

bool valid_schemes(const SchemeSpec& schemes) noexcept;

bool valid_solver(const SolverSpec& solver) noexcept;

bool valid_time(const TimeControlSpec& time) noexcept;

bool valid_direct_name(std::string_view text, std::string_view extension,
                       fs::path& out);

bool bind_fuels(ValidatedModel& model);

bool valid_fuels(const ValidatedModel& model);

bool valid_patch_inlets(const ValidatedModel& model);

bool unique_reference_paths(const ValidatedModel& model);

Status serialize_model(const ValidatedModel& model,
                       std::vector<std::uint8_t>& out);

Status deserialize_model(const std::vector<std::uint8_t>& bytes,
                         ValidatedModel& out);

Status compile_on_root(const fs::path& case_root, int rank,
                       ValidatedModel& model,
                       std::vector<std::uint8_t>& payload,
                       PlanFingerprint* transport_base = nullptr,
                       const std::array<BoundaryFaceSpec, 6U>* fingerprint_boundaries = nullptr,
                       const SolverSpec* fingerprint_solver = nullptr,
                       const ReactionSpec* fingerprint_reaction = nullptr);

}  // namespace hundun::case_input
