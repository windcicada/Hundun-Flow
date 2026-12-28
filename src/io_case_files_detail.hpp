// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#pragma once

#include "io_case_detail.hpp"
#include "data_case_hash_detail.hpp"
#include <sys/stat.h>
#include <unistd.h>
#include <utility>

namespace hundun::case_input {

class UniqueFd {
 public:
  UniqueFd() noexcept = default;
  explicit UniqueFd(int descriptor) noexcept : descriptor_(descriptor) {}
  ~UniqueFd() {
    if (descriptor_ >= 0) {
      static_cast<void>(::close(descriptor_));
    }
  }
  UniqueFd(const UniqueFd&) = delete;
  UniqueFd& operator=(const UniqueFd&) = delete;
  UniqueFd(UniqueFd&& other) noexcept
      : descriptor_(std::exchange(other.descriptor_, -1)) {}
  UniqueFd& operator=(UniqueFd&& other) noexcept {
    if (this != &other) {
      if (descriptor_ >= 0) {
        static_cast<void>(::close(descriptor_));
      }
      descriptor_ = std::exchange(other.descriptor_, -1);
    }
    return *this;
  }

  explicit operator bool() const noexcept { return descriptor_ >= 0; }
  int get() const noexcept { return descriptor_; }

 private:
  int descriptor_{-1};
};

Status open_regular_at(int root_descriptor, const fs::path& relative,
                       int rank, Detail open_failure,
                       Detail non_regular_failure, UniqueFd& out,
                       struct stat& metadata);

Status read_bounded_text(const UniqueFd& file, const struct stat& metadata,
                         std::uint64_t byte_limit, Detail read_failure,
                         Detail too_large, std::string& out);

Status hash_bounded_file(const UniqueFd& file, const struct stat& metadata,
                         std::uint64_t byte_limit, Hash64& hash);

Status open_direct_file(int root_descriptor, std::string_view name,
                        std::string_view extension, int rank,
                        fs::path& relative, UniqueFd& descriptor,
                        struct stat& metadata);

Status read_case_material(int root,const fs::path& directory,int rank,
                          const std::string& data,ValidatedModel& model);

double reference_binary32_value(double value) noexcept;

// Parse the authoritative axes before deriving any solver-specific controls.
Status read_runtime_axes(std::string_view text, const MeshLimits& limits,
                         std::array<std::vector<double>, 3U>& out);

Status parse_reference_runtime_axes(
    std::string_view text, const CartesianMeshSpec& declared,
    std::array<std::vector<double>, 3U>& out);

}  // namespace hundun::case_input
