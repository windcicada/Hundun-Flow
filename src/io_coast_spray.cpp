// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "io_coast_spray_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <utility>

namespace hundun::detail {
namespace {

using Path = std::filesystem::path;
using Word = std::int32_t;
constexpr std::size_t kLimit = std::numeric_limits<Word>::max();
constexpr char kMagic[] = "COAST_SPRAY_COUPLING_V1         ";
static_assert(sizeof(kMagic) == 33 && sizeof(float) == 4 && std::numeric_limits<float>::is_iec559);
static_assert(sizeof(std::array<float, 22>) == 88 && sizeof(std::array<float, 3>) == 12 &&
              sizeof(std::array<float, 10>) == 40);

void require(bool valid, const char* message) {
  if (!valid) throw std::runtime_error(std::string("COAST spray: ") + message);
}

struct Shape {
  std::size_t inner{1}, cells;
  Word lower, upper;
  explicit Shape(const CoastRestartLayout& layout) : cells(layout.cells()) {
    constexpr Word one = 1;
    require(*reinterpret_cast<const unsigned char*>(&one) == 1, "little-endian host required");
    for (int n : layout.owned) inner *= static_cast<std::size_t>(n) + 2;
    // The first owned (i,j,k) is (2,2,2) in the gas block. The Fortran
    // array origin for cell i+j*sy+k*sz is -(sy+sz).
    lower = -(layout.owned[0] + 4) * (layout.owned[1] + 5);
    upper = lower + static_cast<Word>(cells) - 1;
  }
};

Path spray_path(const Path& dir, int rank) {
  require(rank >= 0 && rank <= 999, "invalid rank");
  return dir / ("Restart_spray_PDF." + std::to_string(rank + 1000).substr(1));
}

void check(Word) {}
void check(float x) { require(std::isfinite(x), "non-finite value"); }
template<std::size_t N>
void check(const std::array<float, N>& a) {
  for (auto x : a) check(x);
}

// Four-byte Fortran sequential records. Empty particle arrays still
// have both markers. Only files created by this object may be removed.
template<bool Read>
class Records {
 public:
  explicit Records(Path p) : path_(std::move(p)) {
#ifdef _WIN32
    file_ = _wfopen(path_.c_str(), Read ? L"rb" : L"wbx");
#else
    file_ = std::fopen(path_.c_str(), Read ? "rb" : "wbx");
#endif
    if (!file_) fail("open");
  }
  Records(const Records&) = delete;
  Records& operator=(const Records&) = delete;
  ~Records() {
    if (file_) std::fclose(file_);
    if (!Read && !keep_) {
      std::error_code ignored;
      std::filesystem::remove(path_, ignored);
    }
  }

  template<class T>
  void block(T* data, std::size_t bytes) {
    require(bytes <= kLimit, "oversized record");
    Word marker = static_cast<Word>(bytes);
    transfer(&marker, sizeof(marker));
    if (marker != static_cast<Word>(bytes)) fail("record size");
    if (bytes != 0) transfer(data, bytes);
    transfer(&marker, sizeof(marker));
    if (marker != static_cast<Word>(bytes)) fail("record trailer");
  }

  template<class V>
  void values(V& v, std::size_t count) {
    constexpr std::size_t width = sizeof(v[0]);
    require(count <= kLimit / width, "oversized vector");
    if constexpr (Read) {
      reserve_check(count, width);
      v.resize(count);
    }
    require(v.size() == count, "inconsistent field length");
    block(v.data(), count * width);
    for (const auto& x : v) check(x);
  }

  void reserve_check(std::size_t count, std::size_t width) const {
    const auto offset = std::ftell(file_);
    const auto size = std::filesystem::file_size(path_);
    if (offset < 0 || size < static_cast<std::uintmax_t>(offset) ||
        count > (size - static_cast<std::uintmax_t>(offset)) / width) fail("truncated vector");
  }

  void close() {
    if (Read && (std::fgetc(file_) != EOF || !std::feof(file_) || std::ferror(file_)))
      fail("unexpected trailing data or read failure");
    const int status = std::fclose(file_);
    file_ = nullptr;
    if (status) fail("close");
  }

  void keep() noexcept { keep_ = true; }

 private:
  template<class T>
  void transfer(T* data, std::size_t bytes) {
    if constexpr (Read) {
      if (std::fread(data, 1, bytes, file_) != bytes) fail("truncated record");
    } else {
      if (std::fwrite(data, 1, bytes, file_) != bytes) fail("write");
    }
  }
  [[noreturn]] void fail(const char* reason) const {
    throw std::runtime_error(path_.string() + ": " + reason);
  }
  Path path_;
  std::FILE* file_{};
  bool keep_{};
};

template<bool Read, class State>
void particles(Records<Read>& file, const Shape& shape, State& state) {
  file.values(state.heat_w, shape.inner);
  file.values(state.mass_kg_s, shape.inner);
  for (auto& f : state.force_n) file.values(f, shape.inner);

  require(state.part.size() <= kLimit / 88 && state.removed.size() <= state.part.size() &&
              state.daughters.size() <= kLimit, "invalid particle inventory");
  Word header[] = {static_cast<Word>(state.part.size()), state.history.spray_step};
  Word counts[] = {state.injected, state.added, static_cast<Word>(state.removed.size()),
                   static_cast<Word>(state.daughters.size())};
  file.block(header, sizeof(header));
  file.block(counts, sizeof(counts));
  require(header[0] >= 0 && header[1] >= 0 && counts[0] >= 0 && counts[1] >= 0 &&
              counts[2] >= 0 && counts[2] <= header[0] && counts[3] >= 0,
          "invalid particle counts or time index");
  if constexpr (Read) {
    state.history.spray_step = header[1];
    state.injected = counts[0];
    state.added = counts[1];
    // One native record per pending daughter, not one aggregate record.
    file.reserve_check(static_cast<std::size_t>(counts[3]), 48);
    state.daughters.resize(static_cast<std::size_t>(counts[3]));
  }
  file.block(&state.excess_kg, sizeof(float));
  check(state.excess_kg);
  for (auto& row : state.daughters) {
    file.block(row.data(), sizeof(row));
    check(row);
  }
  const auto slots = static_cast<std::size_t>(header[0]);
  file.values(state.offsets, shape.inner + 2);
  file.values(state.part, slots);
  file.values(state.index, slots);
  file.values(state.cell, slots);
  file.values(state.position_m, slots);
  file.values(state.removed, static_cast<std::size_t>(counts[2]));
}

template<bool Read, class History>
void coupling(Records<Read>& file, const Shape& shape, int rank, Word step, History& state) {
  struct Header {
    char magic[32];
    Word version, domain, gas_step, spray_step, begin, end;
  } header{{}, 1, rank, step, state.spray_step, shape.lower, shape.upper};
  static_assert(sizeof(Header) == 56);
  std::memcpy(header.magic, kMagic, sizeof(header.magic));
  file.block(&header, sizeof(header));
  require(!std::memcmp(header.magic,kMagic,sizeof(header.magic)) && header.version == 1,
          "unsupported spray coupling version");
  require(header.domain == rank && header.gas_step == step && step >= 0 &&
              header.spray_step == state.spray_step && header.begin == shape.lower &&
              header.end == shape.upper, "coupling rank, clock or extent mismatch");
  struct Controls {
    Word fixed;
    float rate, tau;
    Word warm;
  } ctl{state.fixed_injection, state.injection_kg_s, state.relaxation_s, state.initialized};
  static_assert(sizeof(Controls) == 16);
  file.block(&ctl, sizeof(ctl));
  require((ctl.fixed == 0 || ctl.fixed == 1) && (ctl.warm == 0 || ctl.warm == 1) &&
              std::isfinite(ctl.rate) && ctl.rate >= 0 && std::isfinite(ctl.tau) && ctl.tau >= 0,
          "invalid coupling controls");
  if constexpr (Read) {
    state.rank = rank;
    state.step = step;
    state.fixed_injection = ctl.fixed != 0;
    state.injection_kg_s = ctl.rate;
    state.relaxation_s = ctl.tau;
    state.initialized = ctl.warm != 0;
  }
  file.values(state.dfdv, shape.cells);
}

template<bool Read, class State>
void exchange(const Path& dir, int rank, const CoastRestartLayout& layout,
              CoastRestartClock clock, State& state) {
  const Shape shape(layout);
  const auto path = spray_path(dir, rank);
  Records<Read> spray(path), history(path.string() + ".coupling_v1");
  particles(spray, shape, state);
  coupling(history, shape, rank, clock.step, state.history);
  spray.close();
  history.close();
  spray.keep();
  history.keep();
}
}  // namespace

CoastSprayState read_coast_spray(const Path& dir, int rank, const CoastRestartLayout& layout,
                                 CoastRestartClock clock) {
  CoastSprayState state;
  exchange<true>(dir, rank, layout, clock, state);
  return state;
}

void write_coast_spray(const Path& dir, int rank, const CoastRestartLayout& layout,
                       CoastRestartClock clock, const CoastSprayState& state) {
  require(state.history.rank == rank && state.history.step == clock.step,
          "mismatched gas and spray checkpoint");
  exchange<false>(dir, rank, layout, clock, state);
}
}  // namespace hundun::detail
