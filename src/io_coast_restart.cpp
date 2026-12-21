// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "io_coast_restart_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <system_error>

namespace hundun::detail {
namespace {

using Path = std::filesystem::path;
using Word = std::int32_t;
using Name = std::array<char, 12>;
constexpr std::size_t kFlowSlots = 6;
constexpr std::size_t kMixtureSlot = 4;
constexpr std::size_t kRecordLimit = std::numeric_limits<Word>::max();
static_assert(sizeof(Word) == 4 && sizeof(float) == 4 &&
              std::numeric_limits<float>::is_iec559);

[[noreturn]] void fail(const Path& path, const std::string& reason) {
  throw std::runtime_error(path.string() + ": " + reason);
}

void check_clock(const Path& path, CoastRestartClock clock) {
  if (clock.step < 0 || !std::isfinite(clock.time_s) || clock.time_s < 0 ||
      !std::isfinite(clock.dt_s) || clock.dt_s <= 0)
    fail(path, "invalid restart clock");
}

void check_buffers(const CoastRestartLayout& layout, const float* f, std::size_t f_count,
                   const float* p, std::size_t p_count, CoastRestartOutput streams) {
  // This reader implements the single-block, little-endian REAL*4 layout.
  const Word one = 1;
  if (*reinterpret_cast<const unsigned char*>(&one) != 1)
    throw std::runtime_error("COAST restart requires a little-endian host");
  const auto cells = layout.cells();
  const auto slots = streams.pdf ? layout.slots() : kFlowSlots;
  if (!f || f_count / cells < slots || (streams.flow && (!p || p_count < cells)))
    throw std::invalid_argument("insufficient COAST restart buffers");
}

void check_values(const Path& path, const float* values, std::size_t cells) {
  if (!std::all_of(values, values + cells, [](float x) { return std::isfinite(x); }))
    fail(path, "non-finite restart value");
}

// Sequential unformatted records use byte counts at both ends. The flow and
// PDF headers each contain several values in a single record.
class RecordReader {
 public:
  explicit RecordReader(const Path& path) : path_(path), file_(path, std::ios::binary) {
    if (!file_) fail(path_, "cannot open restart");
  }

  void read(void* data, std::size_t bytes) {
    ++record_;
    if (marker() != static_cast<Word>(bytes)) error("unexpected record size or byte order");
    take(data, bytes);
    if (marker() != static_cast<Word>(bytes)) error("mismatched record trailer");
  }

  void scalar(float* values, std::size_t cells) {
    read(values, cells * sizeof(float));
    check_values(path_, values, cells);
  }

  void finish() {
    if (file_.peek() != std::char_traits<char>::eof() || file_.bad() || !file_.eof())
      error("unexpected trailing data or read error");
  }

 private:
  [[noreturn]] void error(const char* reason) const {
    fail(path_, "record " + std::to_string(record_) + " " + reason);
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

// Exclusive creation protects the input even if a staging path is wrong.
// On an exception remove only the rank files created by this call.
class RecordWriter {
 public:
  explicit RecordWriter(const Path& path) : path_(path) {
#ifdef _WIN32
    file_ = _wfopen(path.c_str(), L"wbx");
#else
    file_ = std::fopen(path.c_str(), "wbx");
#endif
    if (!file_) fail(path_, "cannot create a fresh restart file");
  }

  RecordWriter(const RecordWriter&) = delete;
  RecordWriter& operator=(const RecordWriter&) = delete;

  ~RecordWriter() {
    if (file_) std::fclose(file_);
    if (!keep_) {
      std::error_code error;
      std::filesystem::remove(path_, error);
    }
  }

  void write(const void* data, std::size_t bytes) {
    const auto marker = static_cast<Word>(bytes);
    if (std::fwrite(&marker, sizeof(marker), 1, file_) != 1 ||
        std::fwrite(data, bytes, 1, file_) != 1 ||
        std::fwrite(&marker, sizeof(marker), 1, file_) != 1)
      fail(path_, "cannot write restart record");
  }

  void scalar(const float* values, std::size_t cells) {
    check_values(path_, values, cells);
    write(values, cells * sizeof(float));
  }

  void close() {
    const int status = std::fclose(file_);
    file_ = nullptr;
    if (status != 0) fail(path_, "cannot close restart");
  }

  void keep() { keep_ = true; }

 private:
  Path path_;
  std::FILE* file_{};
  bool keep_{};
};

CoastRestartClock read_flow(const Path& path, std::size_t cells, float* f, float* p) {
  RecordReader in(path);
  std::array<char, 12> header{};
  in.read(header.data(), header.size());
  CoastRestartClock clock{};
  std::memcpy(&clock.step, header.data(), 4);
  std::memcpy(&clock.time_s, header.data() + 4, 4);
  std::memcpy(&clock.dt_s, header.data() + 8, 4);
  check_clock(path, clock);
  for (std::size_t slot = 0; slot < kFlowSlots; ++slot)
    in.scalar(f + cells * slot, cells);
  in.scalar(p, cells);
  // finish writes the same mixture fraction twice. Detect a torn or
  // unsupported file instead of choosing between two different values.
  std::vector<float> mixture(cells);
  in.scalar(mixture.data(), cells);
  if (std::memcmp(f + cells * kMixtureSlot, mixture.data(), cells * sizeof(float)) != 0)
    fail(path, "inconsistent mixture fraction records");
  in.finish();
  return clock;
}

void write_flow(RecordWriter& out, std::size_t cells, CoastRestartClock clock,
                const float* f, const float* p) {
  std::array<char, 12> header{};
  std::memcpy(header.data(), &clock.step, 4);
  std::memcpy(header.data() + 4, &clock.time_s, 4);
  std::memcpy(header.data() + 8, &clock.dt_s, 4);
  out.write(header.data(), header.size());
  for (std::size_t slot = 0; slot < kFlowSlots; ++slot)
    out.scalar(f + cells * slot, cells);
  out.scalar(p, cells);
  out.scalar(f + cells * kMixtureSlot, cells);
}

std::size_t field_offset(std::size_t field, std::size_t species, std::size_t cells) {
  return (kFlowSlots + (field + 1) * (species + 1)) * cells;
}

void read_pdf(const Path& path, const CoastRestartLayout& layout, std::size_t cells,
              float* f) {
  RecordReader in(path);
  std::array<Word, 2> header{};
  in.read(header.data(), 2 * sizeof(Word));
  const auto species = layout.species.size();
  if (header[0] != layout.fields || header[1] != static_cast<Word>(species))
    fail(path, "unexpected physical field or species count");
  const auto fields = static_cast<std::size_t>(layout.fields);
  for (std::size_t field = 0; field < fields; ++field)
    in.scalar(f + field_offset(field, species, cells) + species * cells, cells);
  std::vector<bool> seen(species);
  for (std::size_t field = 0; field < fields; ++field) {
    auto* q = f + field_offset(field, species, cells);
    std::fill(seen.begin(), seen.end(), false);
    for (std::size_t row = 0; row < species; ++row) {
      Name name{};
      in.read(name.data(), name.size());
      const auto end = std::find_if(name.rbegin(), name.rend(), [](char c) { return c != ' '; });
      const std::string key(name.begin(), end.base());
      const auto it = std::find(layout.species.begin(), layout.species.end(), key);
      if (it == layout.species.end()) fail(path, "unknown PDF species " + key);
      const auto index = static_cast<std::size_t>(it - layout.species.begin());
      if (seen[index]) fail(path, "repeated PDF species " + key);
      seen[index] = true;
      in.scalar(q + index * cells, cells);
    }
  }
  in.finish();
}

void write_pdf(RecordWriter& out, const CoastRestartLayout& layout, std::size_t cells,
               const float* f) {
  const auto fields = static_cast<std::size_t>(layout.fields);
  const auto species = layout.species.size();
  const Word header[] = {static_cast<Word>(fields), static_cast<Word>(species)};
  out.write(header, sizeof(header));
  for (std::size_t field = 0; field < fields; ++field)
    out.scalar(f + field_offset(field, species, cells) + species * cells, cells);
  for (std::size_t field = 0; field < fields; ++field) {
    const auto* q = f + field_offset(field, species, cells);
    for (std::size_t row = 0; row < species; ++row) {
      Name name{};
      name.fill(' ');
      const auto& key = layout.species[row];
      std::copy(key.begin(), key.end(), name.begin());
      out.write(name.data(), name.size());
      out.scalar(q + row * cells, cells);
    }
  }
}

}  // namespace

std::size_t CoastRestartLayout::cells() const {
  std::size_t count = 1;
  for (int n : owned) {
    if (n <= 0 || static_cast<std::size_t>(n) + 4 > kRecordLimit / sizeof(float) / count)
      throw std::invalid_argument("invalid COAST restart block dimensions");
    count *= static_cast<std::size_t>(n) + 4;
  }
  return count;
}

std::size_t CoastRestartLayout::slots() const {
  const auto count = static_cast<std::size_t>(fields);
  if (fields < 1 || count > kRecordLimit || species.empty() || species.size() > kRecordLimit ||
      (count + 1) > (std::numeric_limits<std::size_t>::max() - kFlowSlots) / (species.size() + 1))
    throw std::invalid_argument("invalid COAST restart PDF dimensions");
  for (auto it = species.begin(); it != species.end(); ++it) {
    if (it->empty() || it->size() > Name{}.size() ||
        !std::all_of(it->begin(), it->end(), [](unsigned char c) { return c > 32 && c < 127; }) ||
        std::find(species.begin(), it, *it) != it)
      throw std::invalid_argument("invalid or repeated COAST species name " + *it);
  }
  return kFlowSlots + (count + 1) * (species.size() + 1);
}

CoastRestartFiles coast_restart_files(const Path& directory, int rank) {
  if (rank < 0 || rank > 999) throw std::invalid_argument("invalid COAST partition number");
  const auto id = std::to_string(rank + 1000).substr(1);
  return {directory / ("restart." + id), directory / ("restart_pdf." + id)};
}

CoastRestartClock read_coast_restart(const CoastRestartFiles& files,
                                     const CoastRestartLayout& layout,
                                     float* f, std::size_t f_count,
                                     float* p, std::size_t p_count) {
  check_buffers(layout, f, f_count, p, p_count, {true, true});
  const auto cells = layout.cells();
  auto clock = read_flow(files.flow, cells, f, p);
  read_pdf(files.pdf, layout, cells, f);
  return clock;
}

void write_coast_restart(const CoastRestartFiles& files,
                         const CoastRestartLayout& layout,
                         CoastRestartClock clock,
                         const float* f, std::size_t f_count,
                         const float* p, std::size_t p_count,
                         CoastRestartOutput output) {
  if (!output.flow && !output.pdf) return;
  check_buffers(layout, f, f_count, p, p_count, output);
  if (output.flow) check_clock(files.flow, clock);
  const auto cells = layout.cells();
  std::optional<RecordWriter> flow, pdf;
  if (output.flow) flow.emplace(files.flow);
  if (output.pdf) pdf.emplace(files.pdf);
  if (flow) write_flow(*flow, cells, clock, f, p);
  if (pdf) write_pdf(*pdf, layout, cells, f);
  if (flow) flow->close();
  if (pdf) pdf->close();
  if (flow) flow->keep();
  if (pdf) pdf->keep();
}

}  // namespace hundun::detail
