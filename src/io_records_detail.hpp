// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <initializer_list>
#include <stdexcept>
#include <string>

namespace hundun::detail {
// Sequential unformatted records use byte counts at both ends. The flow and
// PDF headers each contain several values in a single record.
class RecordReader {
  using Path = std::filesystem::path;
  using Word = std::int32_t;
 public:
  explicit RecordReader(const Path& path) : path_(path), file_(path, std::ios::binary) {
    if (!file_) error("cannot open restart");
  }

  void read(void* data, std::size_t bytes) {
    ++record_;
    if (bytes>std::size_t(INT32_MAX) || marker()!=static_cast<Word>(bytes))
      error("unexpected record size or byte order");
    take(data, bytes);
    if (marker() != static_cast<Word>(bytes)) error("mismatched record trailer");
  }

  // A single sequential record may interleave arrays of different kinds.
  // Do not assemble a second copy of a whole flow or chemistry state.
  struct Chunk {void* data; std::size_t bytes;};
  void read(std::initializer_list<Chunk> pieces) {
    std::size_t total=0;
    for (const auto part:pieces) {
      if (part.bytes>std::size_t(INT32_MAX)-total) error("oversize record");
      total+=part.bytes;
    }
    ++record_;
    if (marker()!=static_cast<Word>(total)) error("unexpected composite record size");
    for (const auto part:pieces) {
      if (!part.bytes) continue;
      if (part.data) take(part.data,part.bytes);
      else if (!file_.seekg(static_cast<std::streamoff>(part.bytes),std::ios::cur))
        error("truncated composite record");
    }
    if (marker()!=static_cast<Word>(total)) error("mismatched composite trailer");
  }

  void scalar(float* values, std::size_t cells) {
    read(values, cells * sizeof(float));
    if (!std::all_of(values, values+cells, [](float x) {return std::isfinite(x);}))
      error("non-finite restart value");
  }

  void skip(std::size_t bytes) {
    ++record_;
    if (bytes>std::size_t(INT32_MAX) || marker()!=static_cast<Word>(bytes))
      error("unexpected skip size");
    if (!file_.seekg(static_cast<std::streamoff>(bytes),std::ios::cur) ||
        marker()!=static_cast<Word>(bytes)) error("truncated skipped record");
  }

  void finish() {
    if (file_.peek() != std::char_traits<char>::eof() || file_.bad() || !file_.eof())
      error("unexpected trailing data or read error");
  }

 private:
  [[noreturn]] void error(const char* reason) const {
    throw std::runtime_error(path_.string() + ": record " + std::to_string(record_) + " " + reason);
  }

  void take(void* data, std::size_t bytes) {
    if (!file_.read(static_cast<char*>(data), static_cast<std::streamsize>(bytes)))
      error("truncated record");
  }

  Word marker() {
    Word bytes{};
    take(&bytes, sizeof(bytes));
    return bytes;
  }

  Path path_;
  std::ifstream file_;
  std::size_t record_{};
};
} // namespace hundun::detail
