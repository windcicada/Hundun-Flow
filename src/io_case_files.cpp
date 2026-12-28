// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "io_case_files_detail.hpp"

#include <array>
#include <cerrno>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fcntl.h>
#include <limits>
#include <locale>
#include <sstream>
#include <string>
#include <string_view>
#include <sys/stat.h>
#include <sys/types.h>
#include <unistd.h>
#include <utility>
#include <vector>

namespace hundun::case_input {

Status open_regular_at(int root_descriptor, const fs::path& relative,
                       int rank, Detail open_failure,
                       Detail non_regular_failure, UniqueFd& out,
                       struct stat& metadata) {
  notify_file_open(rank);
  const int descriptor = ::openat(
      root_descriptor, relative.c_str(),
      O_RDONLY | O_CLOEXEC | O_NOFOLLOW | O_NONBLOCK | O_NOCTTY);
  if (descriptor < 0) {
    return invalid_case(errno == ELOOP ? non_regular_failure : open_failure);
  }
  UniqueFd candidate(descriptor);
  if (::fstat(candidate.get(), &metadata) != 0) {
    return invalid_case(open_failure);
  }
  if (!S_ISREG(metadata.st_mode)) {
    return invalid_case(non_regular_failure);
  }
  out = std::move(candidate);
  return {};
}

Status read_bounded_text(const UniqueFd& file, const struct stat& metadata,
                         std::uint64_t byte_limit, Detail read_failure,
                         Detail too_large, std::string& out) {
  if (metadata.st_size < 0 ||
      static_cast<std::uint64_t>(metadata.st_size) > byte_limit) {
    return invalid_case(too_large);
  }

  std::array<char, 64U * 1024U> buffer{};
  out.clear();
  out.reserve(static_cast<std::size_t>(metadata.st_size));
  std::uint64_t total = 0U;
  for (;;) {
    const ssize_t count = ::read(file.get(), buffer.data(), buffer.size());
    if (count < 0) {
      if (errno == EINTR) {
        continue;
      }
      return invalid_case(read_failure);
    }
    if (count == 0) {
      return {};
    }
    const auto unsigned_count = static_cast<std::uint64_t>(count);
    if (unsigned_count > byte_limit - total) {
      return invalid_case(too_large);
    }
    total += unsigned_count;
    out.append(buffer.data(), static_cast<std::size_t>(count));
  }
}

Status hash_bounded_file(const UniqueFd& file, const struct stat& metadata,
                         std::uint64_t byte_limit, Hash64& hash) {
  if (metadata.st_size < 0 ||
      static_cast<std::uint64_t>(metadata.st_size) > byte_limit) {
    return invalid_case(detail_reference_too_large);
  }

  std::array<char, 64U * 1024U> buffer{};
  std::uint64_t total = 0U;
  for (;;) {
    const ssize_t count = ::read(file.get(), buffer.data(), buffer.size());
    if (count < 0) {
      if (errno == EINTR) {
        continue;
      }
      return invalid_case(detail_reference_missing);
    }
    if (count == 0) {
      hash.integer(total);
      return {};
    }
    const auto unsigned_count = static_cast<std::uint64_t>(count);
    if (unsigned_count > byte_limit - total) {
      return invalid_case(detail_reference_too_large);
    }
    total += unsigned_count;
    hash.bytes(buffer.data(), static_cast<std::size_t>(count));
  }
}

Status open_direct_file(int root_descriptor, std::string_view name,
                        std::string_view extension, int rank,
                        fs::path& relative, UniqueFd& descriptor,
                        struct stat& metadata) {
  if (!valid_direct_name(name, extension, relative)) {
    return invalid_case(detail_reference_path);
  }
  return open_regular_at(root_descriptor, relative, rank,
                         detail_reference_missing, detail_reference_path,
                         descriptor, metadata);
}

double reference_binary32_value(double value) noexcept {
  // The runtime axes are float32 authorities.  The volatile store makes the
  // narrowing observable even when LTO can see an earlier equivalent cast.
  volatile const float narrowed = static_cast<float>(value);
  return static_cast<double>(narrowed);
}

Status read_runtime_axes(
    std::string_view text, const MeshLimits& limits,
    std::array<std::vector<double>, 3U>& out) {
  std::istringstream input{std::string(text)};
  input.imbue(std::locale::classic());
  std::string token;
  std::int64_t version = 0;
  std::array<std::int64_t, 3U> cells{};
  if (!(input >> token) || !format_name(token,"RUNTIME_AXES") ||
      !(input >> version) || version != 1 || !(input >> token) ||
      token != "grid" || !(input >> cells[0] >> cells[1] >> cells[2])) {
    return invalid_case(detail_json_value);
  }
  std::uint64_t global_cells = 1U;
  std::uint64_t total_faces = 0U;
  for (std::size_t axis = 0U; axis < cells.size(); ++axis) {
    if (cells[axis] <= 0 ||
        cells[axis] >= std::numeric_limits<std::int32_t>::max()) {
      return invalid_case(detail_json_value);
    }
    const auto count = static_cast<std::uint64_t>(cells[axis]);
    if (global_cells > limits.max_global_cells / count ||
        count + 1U > std::numeric_limits<std::uint64_t>::max() - total_faces) {
      return invalid_case(detail_json_value);
    }
    global_cells *= count;
    total_faces += count + 1U;
  }
  if (total_faces > text.size() || global_cells > limits.max_global_cells ||
      total_faces >
          limits.max_memory_bytes_per_rank / sizeof(double)) {
    return invalid_case(detail_json_value);
  }

  constexpr std::array<std::string_view, 3U> names{"x", "y", "z"};
  for (std::size_t axis = 0U; axis < names.size(); ++axis) {
    std::int64_t count = 0;
    if (!(input >> token) || token != names[axis] || !(input >> count) ||
        count != cells[axis] + 1) {
      return invalid_case(detail_json_value);
    }
    out[axis].resize(static_cast<std::size_t>(count));
    double previous = 0.0;
    for (std::size_t index = 0U; index < out[axis].size(); ++index) {
      double coordinate = 0.0;
      if (!(input >> coordinate)) {
        return invalid_case(detail_json_value);
      }
      coordinate = reference_binary32_value(coordinate);
      if (!std::isfinite(coordinate) ||
          (index != 0U && !(previous < coordinate))) {
        return invalid_case(detail_json_value);
      }
      out[axis][index] = coordinate;
      previous = coordinate;
    }
  }
  if (input >> token) {
    return invalid_case(detail_json_value);
  }
  return {};
}

Status parse_reference_runtime_axes(
    std::string_view text, const CartesianMeshSpec& declared,
    std::array<std::vector<double>, 3U>& out) {
  if (!declared.has_exact_cells) return invalid_case(detail_json_value);
  const auto status = read_runtime_axes(text, declared.limits, out);
  if (!status) return status;
  const std::array<std::int32_t, 3U> declared_cells{
      declared.exact_cells.x, declared.exact_cells.y, declared.exact_cells.z};
  const std::array<double, 3U> declared_lower{
      reference_binary32_value(declared.lower.x),
      reference_binary32_value(declared.lower.y),
      reference_binary32_value(declared.lower.z)};
  const std::array<double, 3U> declared_upper{
      reference_binary32_value(declared.upper.x),
      reference_binary32_value(declared.upper.y),
      reference_binary32_value(declared.upper.z)};
  for (std::size_t axis = 0U; axis < out.size(); ++axis) {
    if (declared_cells[axis] < 1 ||
        out[axis].size() != std::size_t(declared_cells[axis]) + 1U ||
        !std::isfinite(declared_lower[axis]) ||
        !std::isfinite(declared_upper[axis]) ||
        out[axis].front() != declared_lower[axis] ||
        out[axis].back() != declared_upper[axis]) {
      return invalid_case(detail_json_value);
    }
  }
  return {};
}

}  // namespace hundun::case_input
