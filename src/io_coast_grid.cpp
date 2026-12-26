// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "io_coast_grid_detail.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>

namespace hundun::detail {
namespace {

using Index = std::array<int, 3>;
using Path = std::filesystem::path;

// One formatted partition per buffer. Parse directly into single precision,
// without per-coordinate allocations or locale-dependent stream extraction.
class GridFile {
  std::string name_, data_;
  const char *p_, *end_;

  void skip() {
    while (p_ != end_ && (*p_ == ' ' || *p_ == '\t' || *p_ == '\n' || *p_ == '\r')) ++p_;
  }

 public:
  explicit GridFile(const Path& path) : name_(path.string()) {
    std::ifstream f(path, std::ios::binary | std::ios::ate);
    const auto size = static_cast<std::streamoff>(f.tellg());
    if (size <= 0 || size > std::numeric_limits<std::streamsize>::max())
      throw std::runtime_error("COAST grid: cannot size " + name_);
    data_.resize(static_cast<std::size_t>(size));
    f.seekg(0);
    if (!f.read(data_.data(), static_cast<std::streamsize>(size)))
      throw std::runtime_error("COAST grid: short read " + name_);
    p_ = data_.data();
    end_ = p_ + size;
  }

  void check(bool valid, const char* what) const {
    if (!valid)
      throw std::runtime_error("COAST grid: " + name_ + " at byte " +
                               std::to_string(p_ - data_.data()) + ": " + what);
  }

  template<class T>
  T number() {
    skip();
    T x{};
    const auto result = std::from_chars(p_, end_, x);
    check(result.ec == std::errc{} && (result.ptr == end_ || *result.ptr <= ' '),
          "invalid numeric entry");
    p_ = result.ptr;
    return x;
  }

  int integer() { return number<int>(); }

  float real() {
    const float x = number<float>();
    check(std::isfinite(x), "nonfinite geometry or boundary data");
    return x;
  }

  bool take(std::string_view token) {
    skip();
    if (std::string_view(p_, end_ - p_).substr(0, token.size()) != token) return false;
    p_ += token.size();
    return true;
  }

  void expect(std::string_view token) { check(take(token), "unexpected record"); }

  void heading(std::string_view side) {
    // The supplied RIGHT heading even omits its closing parenthesis.
    expect(side);
    while (p_ != end_ && *p_ != '\n') ++p_;
  }

  void finish() {
    skip();
    check(p_ == end_, "unexpected trailing records");
  }
};

int storage(const Index& owned) {
  int size = 1;
  for (int n : owned) {
    if (n < 1 || n > std::numeric_limits<int>::max() / size - 4)
      throw std::runtime_error("COAST grid: invalid local extents");
    size *= n + 4;
  }
  return size;
}

void read_section(GridFile& file, CoastDecomp& layout, int depth) {
  file.expect("Globals:");
  const int ranks = file.integer();
  file.check(ranks > 0 && ranks <= 1000, "rank count outside grid_vv numbering");
  file.expect(":");
  for (auto& g : layout.global) {
    std::optional<int> extent;
    if (!file.take("****")) extent = file.integer();
    if (depth == 1) g = extent;
    else file.check(g == extent, "inconsistent global descriptors");
  }
  file.check(file.integer() == 0 && file.integer() == depth, "unsupported config section");
  layout.passes[depth - 1] = file.integer();
  if (depth == 1) layout.owned.resize(ranks);
  file.check(int(layout.owned.size()) == ranks, "rank count changed across sections");
  for (int rank = 0; rank < ranks; ++rank) {
    file.expect("Domains:");
    file.check(file.integer() == rank, "unexpected domain order");
    file.expect(":");
    Index shape{};
    for (auto& n : shape) {
      file.check(file.integer() == 2, "domain must start at 2");
      const int hi = file.integer();
      file.check(hi >= 2, "empty domain");
      n = hi - 1;
    }
    storage(shape);
    if (depth == 1) layout.owned[rank] = shape;
    else file.check(layout.owned[rank] == shape, "inconsistent local extents");
  }

  while (!file.take("Done:")) {
    const bool face = file.take("Updates:");
    if (!face) file.expect("Corners:");
    CoastTransfer row;
    row.depth = depth;
    row.kind = file.integer();
    file.check(face ? row.kind == 1 : row.kind == 2 || row.kind == 3, "transfer kind");
    row.source = file.integer();
    file.expect("->");
    row.target = file.integer();
    file.expect(":");
    auto bounds = [&](int rank, std::array<int, 6>& indices, bool mapped) {
      file.check(rank >= 0 && rank < ranks, "transfer rank");
      for (int i = 0; i < 6; ++i) {
        indices[i] = file.integer();
        file.check(indices[i] >= 0 && indices[i] <= (mapped ?
                   *std::max_element(layout.owned[rank].begin(),layout.owned[rank].end()) :
                   layout.owned[rank][i/2]) + 3,
                   "transfer beyond local storage");
      }
    };
    bounds(row.source, row.send, false);
    file.expect("->");
    bounds(row.target, row.receive, true);
    // Ranges are written in sender traversal order. On the polar
    // block joins the receiver swaps j/k strides; exactly one of
    // those loops is constant. Swapping its bounds preserves wire
    // order, including decreasing ranges and the outer halo.
    const bool rotated=file.take("ikj");
    if (!rotated) file.expect("ijk");
    if (file.take("i=")) file.integer();  // Optional diagnostic sequence number
    for (int i : {0, 2, 4})
      file.check(std::abs(row.send[i+1] - row.send[i]) ==
                 std::abs(row.receive[i+1] - row.receive[i]), "nonmatching transfer");
    if (rotated) {
      auto& b=row.receive;
      file.check(face && (b[2]==b[3] || b[4]==b[5]),"unsupported rotated transfer");
      for (int j : {2,3}) std::swap(b[j],b[j+2]);
    }
    for (int i=0;i<6;++i)
      file.check(row.receive[i]<=layout.owned[row.target][i/2]+3,
                 "mapped transfer beyond local storage");
    layout.transfers.push_back(row);
  }
}

// Preserve the FP32 operation order of the source center metrics. The
// curvilinear Jacobian is signed. Do not replace it with axis spacings
// or the Gaussian quadrature volume of the trilinear interpolant.
void metrics(CoastGrid& grid) {
  const int sy = grid.sy(), sz = grid.sz();
  for (int k = 2; k <= grid.owned[2] + 1; ++k)
    for (int j = 2; j <= grid.owned[1] + 1; ++j)
      for (int i = 2; i <= grid.owned[0] + 1; ++i) {
        const int p = grid.offset(i,j,k);
        for (int d = 0; d < 3; ++d) {
          const auto* v = grid.vertex[d].data() + p;
          const float a = v[0], b = v[-1], c = v[-sy], e = v[-sy-1];
          const float f = v[-sz], g = v[-sz-1], h = v[-sz-sy], q = v[-sz-sy-1];
          grid.center[d][p] = .125f * (a + b + c + e + f + g + h + q);
        }
        const auto [di,dj,dk] = grid.tangents(p);
        const float det = di[0] * (dj[1]*dk[2] - dk[1]*dj[2])
                        - dj[0] * (di[1]*dk[2] - dk[1]*di[2])
                        + dk[0] * (di[1]*dj[2] - dj[1]*di[2]);
        if (!std::isfinite(det) || det == 0.f)
          throw std::runtime_error("COAST grid: singular or nonfinite center Jacobian");
        grid.jacobian[p] = det;
      }
}

}  // namespace

CoastDecomp read_coast_decomp(const Path& decomp) {
  GridFile file(decomp / "config");
  CoastDecomp layout;
  for (int depth : {1, 2}) read_section(file, layout, depth);
  file.finish();
  return layout;
}

CoastGrid read_coast_grid(const Path& decomp, const CoastDecomp& layout, int rank) {
  if (rank < 0 || rank >= int(layout.owned.size()) || rank > 999)
    throw std::runtime_error("COAST grid: unknown rank");
  GridFile file(decomp / ("grid_vv." + std::to_string(1000 + rank).substr(1)));
  file.expect("geometry file for domain:");
  file.check(file.integer() == rank, "wrong partition");
  CoastGrid grid;
  grid.rank = rank;
  grid.owned = layout.owned[rank];
  const int cells = storage(grid.owned);
  Index dims{};
  for (int d = 0; d < 3; ++d) {
    dims[d] = file.integer();
    file.check(dims[d] == grid.owned[d] + 2, "grid and Domains dimensions disagree");
  }
  grid.length_m = file.real();
  grid.time_s = file.real();
  for (auto& component : grid.vertex) {
    component.resize(cells);
    for (int k = 0; k <= dims[2]; ++k)
      for (int j = 0; j <= dims[1]; ++j)
        for (int i = 0; i <= dims[0]; ++i)
          component[grid.offset(i,j,k)] = file.real();
  }
  const char* names[] = {"NORTH", "SOUTH", "EAST", "WEST", "RIGHT", "LEFT"};
  for (int side = 0; side < 6; ++side) {
    file.heading(names[side]);
    auto& face = grid.faces[side];
    face.columns = dims[(side/2 + 1) % 3];
    face.rows = dims[(side/2 + 2) % 3];
    face.marker.resize(face.columns * face.rows);
    for (auto& marker : face.marker) marker = file.integer();
  }
  for (auto& face : grid.faces) {
    face.velocity.resize(face.marker.size());
    for (auto& v : face.velocity)
      for (auto& x : v) x = file.real();
  }
  for (auto& x : grid.initial_velocity) x = file.real();
  file.finish();
  for (auto& component : grid.center) component.resize(cells);
  grid.jacobian.resize(cells);
  metrics(grid);
  return grid;
}

}  // namespace hundun::detail
