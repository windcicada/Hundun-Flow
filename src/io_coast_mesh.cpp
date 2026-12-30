// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "io_coast_mesh_detail.hpp"
#include "io_coast_detail.hpp"
#include "io_coast_grid_detail.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <fstream>
#include <iterator>
#include <locale>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace hundun::detail {
namespace {

using Path = std::filesystem::path;
using Index = std::array<int, 3>;
using Link = std::array<int, 2>;
using Links = std::set<Link>;
using Triple = std::array<float, 3>;
using Basis = std::array<Triple, 3>;
using Fields = std::array<float*, 3>;
constexpr const char* faces[] = {"ibs", "ibn", "ibw", "ibe", "ibl", "ibr"};

void require(bool valid, const std::string& reason) {
  if (!valid) throw std::runtime_error("COAST mesh: " + reason);
}

std::string contents(const Path& path) {
  std::ifstream file(path, std::ios::binary);
  require(file.good(), "cannot open " + path.string());
  std::string text((std::istreambuf_iterator<char>(file)), {});
  require(!file.bad() && !text.empty(), "cannot read " + path.string());
  return text;
}

class Input {
 public:
  explicit Input(const Path& path) : name_(path.string()), stream_(path) {
    stream_.imbue(std::locale::classic());
    require(stream_.good(), "cannot open " + name_);
  }

  template<class T = int>
  T get() {
    T value;
    if (!(stream_ >> value)) throw std::runtime_error("invalid or short mesh file " + name_);
    return value;
  }

  template<class... Values>
  void expect(Values... values) { (match(values), ...); }

  void end() {
    stream_ >> std::ws;
    require(stream_.eof() && !stream_.bad(), "unexpected data in " + name_);
  }

 private:
  void match(const char* value) {
    if (get<std::string>() != value) throw std::runtime_error(name_ + ": expected " + value);
  }
  void match(int value) {
    if (get() != value) throw std::runtime_error(name_ + ": expected " + std::to_string(value));
  }
  std::string name_;
  std::ifstream stream_;
};

// The two-halo solver uses rank = ix + blocks_x * iz. Reject a different
// ownership map even if all individual blocks have plausible dimensions.
struct Partition {
  Index first{}, size{};
};

bool check_identity(CoastBlock& a, CoastMesh& mesh, const Path& runtime,
                    const Path& restart, const std::string& rank, int ranks) {
  const auto identity = contents(runtime / "mesh_identity.txt");
  if (!restart.empty()) {
    const auto label = contents(restart / ("mesh_identity." + rank));
    require(label == identity + "rank " + std::to_string(a.rank) + "\npurpose restart\n",
            "restart identity mismatch for domain " + rank);
  }
  std::istringstream input(identity);
  std::string line;
  std::map<std::string, std::string> meta;
  while (std::getline(input, line) && line != "source_identity_begin") {
    const auto i = line.find(' ');
    if (i != std::string::npos)
      require(meta.emplace(line.substr(0, i), line.substr(i + 1)).second, "duplicate identity key");
  }
  const bool retained = meta["marker_mode"] == "retained_authoritative_runtime_marker" &&
                        meta["mesh_source"] == "runtime_conformal" &&
                        meta["decomp_role"] == "generated_compatibility_bridge" &&
                        !meta.count("block_topology") && !meta.count("aligned_factors");
  require(meta["COAST_RUNTIME_MESH_IDENTITY"] == "1" &&
          meta["partition_alignment"] == "strict_aligned" &&
          meta["nonmatching_interfaces"] == "false" &&
          (!meta.count("safe_for_solver_activation") || meta["safe_for_solver_activation"] == "true") &&
          (retained || (meta["block_topology"] == "aligned_structured_repartition" &&
                        meta["safe_for_solver_activation"] == "true" &&
                        meta["marker_source"] == "projected_authoritative_runtime_marker")),
          "unsupported mesh topology or marker source");
  require(meta["ranks"] == std::to_string(ranks) &&
          ((retained && !meta.count("rank_count")) || meta["rank_count"] == meta["ranks"]),
          "MPI size differs from runtime mesh");
  auto triple = [&](const char* key) {
    Index v{};
    std::istringstream row(meta[key]);
    std::string extra;
    require((row >> v[0] >> v[1] >> v[2]) && !(row >> extra), key);
    for (int n : v) require(n > 0 && n <= 100000, key);
    return v;
  };
  mesh.global = triple("grid");
  const auto blocks = retained ? Index{a.blocks_x, 1, a.blocks_z} : triple("aligned_factors");
  require(blocks[1] == 1 && blocks[0] * 1LL * blocks[2] == ranks,
          "unsupported partition factors");
  a.blocks_x = blocks[0];
  a.blocks_z = blocks[2];

  const Path saved = restart / "runtime_mesh";
  if (!restart.empty() && std::filesystem::exists(saved)) {
    auto same = [&](const std::string& name) {
      require(contents(saved / name) == contents(runtime / name),
              "restart runtime mesh differs at " + name);
    };
    for (auto name : {"mesh_identity.txt", "axes.dat"}) same(name);
    for (auto key : {"block_", "opening_labels_", "patch_labels_", "cad_face_labels_"})
      same(key + rank + ".dat");
    if (!retained) {
      same("block_lineage.dat");
      same("interfaces.dat");
      same("interface_" + rank + ".dat");
    }
  }
  return retained;
}

// Retained-marker blocks declare their global ranges in each block file.
// Recover the Cartesian offsets from Decomp and cross-check all ranges
// in load_labels, then check both directed halo schedules in check_decomp.
std::vector<Partition> retained_boxes(const Path& decomp, const CoastBlock& a,
                                      const Index& global, int ranks, Links& links) {
  Input in(decomp / "config");
  in.expect("Globals:", ranks, ":", global[0]+1, global[1]+1, global[2]+1, 0, 1, 1);
  std::vector<Partition> boxes(ranks);
  for (int r=0; r<ranks; ++r) {
    in.expect("Domains:", r, ":");
    auto& b=boxes[r];
    for (int d=0; d<3; ++d) {
      in.expect(2);
      const int last=in.get();
      require(last>=3 && last<=global[d]+1, "invalid retained extent");
      b.size[d]=last-1;
      const int coord=d==0 ? r%a.blocks_x : d==1 ? 0 : r/a.blocks_x;
      const int count=d==0 ? a.blocks_x : d==1 ? 1 : a.blocks_z;
      const int stride=d==0 ? 1 : a.blocks_x;
      if (coord>0) {
        const auto& prev=boxes[r-stride];
        b.first[d]=prev.first[d]+prev.size[d];
        links.insert({r-stride,r});
      }
      require(b.first[d]+b.size[d]<=global[d] &&
              (coord+1<count || b.first[d]+b.size[d]==global[d]),"incomplete retained axis");
    }
    require(b.size[0]==boxes[r%a.blocks_x].size[0] &&
            b.size[2]==boxes[r-r%a.blocks_x].size[2],"nonmatching retained block faces");
  }
  return boxes;
}

std::vector<Partition> partitions(const Path& runtime, const CoastBlock& a,
                                  const Index& global, int ranks, Links& links) {
  Input in(runtime / "block_lineage.dat");
  in.expect("COAST_RUNTIME_BLOCK_LINEAGE", 1, "mode", "aligned_structured_repartition",
            "partition_alignment", "strict_aligned", "target_rank_count", ranks);
  std::vector<Partition> boxes(ranks);
  for (int r = 0; r < ranks; ++r) {
    in.expect("target_rank", r, "range");
    auto& box = boxes[r];
    for (int d = 0; d < 3; ++d) {
      const int begin = in.get(), end = in.get();
      const int stride = d == 0 ? 1 : a.blocks_x;
      const int coord = d == 0 ? r % a.blocks_x : d == 1 ? 0 : r / a.blocks_x;
      const int count = d == 0 ? a.blocks_x : d == 1 ? 1 : a.blocks_z;
      require(begin >= 0 && end < global[d] && end - 1LL >= begin, "invalid domain extent");
      box.first[d] = begin;
      box.size[d] = end - begin + 1;
      if (coord == 0) require(begin == 0, "domain origin");
      else {
        auto& prev = boxes[r - stride];
        require(prev.first[d] + prev.size[d] == begin, "partition gap or overlap");
        links.insert({r - stride, r});
      }
      if (coord == count - 1) require(end == global[d] - 1, "incomplete global mesh");
    }
    const auto& col = boxes[r % a.blocks_x];
    const auto& row = boxes[r - r % a.blocks_x];
    require(box.first[0] == col.first[0] && box.size[0] == col.size[0] &&
            box.first[2] == row.first[2] && box.size[2] == row.size[2],
            "unaligned transverse ownership");
    in.expect("source_ranks");
    in.get<std::string>();
  }
  in.end();
  return boxes;
}

void check_interfaces(const Path& runtime, const std::string& rank,
                      const CoastBlock& a, int ranks, Links links) {
  Input local(runtime / ("interface_" + rank + ".dat"));
  local.expect("COAST_RUNTIME_INTERFACE_RANK", 1, "rank", a.rank, "segment_count", 0);
  local.end();
  Input in(runtime / "interfaces.dat");
  const int count = int(links.size());
  in.expect("COAST_RUNTIME_INTERFACES", 1, "mode", "static_global_repartition_matching",
            "rank_count", ranks, "nonmatching_schedule_status", "domxch_fast_path",
            "interface_count", count, "segment_total", 0, "marker_mismatch_total", 0,
            "interpolation", "matching", "copy", "field_policy", "legacy_domxch_fast_path",
            "marker_policy", "matching_runtime_mesh", "halo_depths", 1, 2);
  for (int i = 0; i < count; ++i) {
    in.expect("interface", i, "kind", "matching", "left_rank");
    const int left = in.get();
    in.expect("right_rank");
    const int right = in.get();
    require(links.erase({left, right}) == 1, "unexpected matching interface");
    in.expect("axis", right - left == a.blocks_x ? 2 : 0, "segments", 0, "interpolation",
              "domxch_fast_path", "conservation", "matching");
  }
  in.end();
}

void check_decomp(const Path& decomp, const Index& global, const std::vector<Partition>& boxes,
                  const Links& links) {
  Input in(decomp / "config");
  const int ranks = int(boxes.size());
  for (int depth : {1, 2}) {
    in.expect("Globals:", ranks, ":", global[0] + 1, global[1] + 1, global[2] + 1, 0, depth, 1);
    if (depth == 1) {
      for (int r = 0; r < ranks; ++r) {
        const auto& n = boxes[r].size;
        in.expect("Domains:", r, ":", 2, n[0] + 1, 2, n[1] + 1, 2, n[2] + 1);
      }
    }
    Links pending = links;
    for (auto pair : links) pending.insert({pair[1], pair[0]});
    while (!pending.empty()) {
      in.expect("Updates:", depth);
      const int src = in.get();
      in.expect("->");
      const int dst = in.get();
      require(pending.erase({src, dst}) == 1, "unexpected halo peer");
      const auto& s = boxes[src];
      const auto& t = boxes[dst];
      for (int side : {0, 1}) {
        in.expect(side == 0 ? ":" : "->");
        for (int d = 0; d < 3; ++d) {
          if (s.first[d] == t.first[d]) in.expect(2, s.size[d] + 1);
          else {
            const bool forward = t.first[d] > s.first[d];
            const int lo = side == 0 ? (forward ? s.size[d] + 2 - depth : 2)
                                     : (forward ? 2 - depth : t.size[d] + 2);
            in.expect(lo, lo + depth - 1);
          }
        }
      }
      in.expect("IJK");
    }
    in.expect("Done:");
  }
  in.end();
}

void load_axes(const Path& runtime, CoastMesh& mesh) {
  Input in(runtime / "axes.dat");
  const auto& g = mesh.global;
  in.expect("COAST_RUNTIME_AXES", 1, "grid", g[0], g[1], g[2]);
  const char* names[] = {"x", "y", "z"};
  for (int d = 0; d < 3; ++d) {
    in.expect(names[d], g[d] + 1);
    auto& axis = mesh.axes[d];
    for (int j = 0; j <= g[d]; ++j) {
      const double value = in.get<double>();
      require(std::isfinite(float(value)) && (!j || float(value) > float(axis.back())),
              "invalid or unresolved mesh spacing");
      axis.push_back(value);
    }
  }
  in.end();
}

void load_labels(const Path& root, const std::string& rank, const Partition& box,
                 CoastBlock& a, CoastMesh& mesh) {
  const auto& first = box.first;
  const auto& n = box.size;
  auto header = [&](Input& in, const char* type) {
    in.expect(type, 1, "rank", a.rank, "dims", n[0] + 2, n[1] + 2, n[2] + 2);
  };
  auto cells = [&](const char* name, const char* type, const char* key, int* result) {
    Input in(root / (name + rank + ".dat"));
    header(in, type);
    in.expect("global");
    for (int d = 0; d < 3; ++d) in.expect(first[d], first[d] + n[d] - 1);
    in.expect(key, (n[0] + 2) * (n[1] + 2) * (n[2] + 2));
    for (int k = 1; k <= a.nz + 2; ++k)
      for (int j = 1; j <= a.ny + 2; ++j)
        for (int i = 1; i <= a.nx + 2; ++i)
          result[i + j * a.sy + k * a.sz] = in.get();
    in.end();
  };
  auto* flag = a.i("imbflag");
  std::fill_n(flag, a.n, 1);
  cells("block_", "COAST_RUNTIME_BLOCK", "marker", flag);
  for (int p = 0; p < a.n; ++p)
    if (flag[p] != 0 && flag[p] != 1) throw std::runtime_error("unsupported COAST IBM marker");
  mesh.patch.resize(a.n);
  mesh.opening.resize(a.n);
  cells("patch_labels_", "COAST_RUNTIME_PATCH_LABELS", "label", mesh.patch.data());
  cells("opening_labels_", "COAST_RUNTIME_OPENING_LABELS", "label", mesh.opening.data());
  Input in(root / ("cad_face_labels_" + rank + ".dat"));
  header(in, "COAST_RUNTIME_CAD_FACE_LABELS");
  for (int side : {1, 0, 3, 2, 5, 4}) {
    const int d = side / 2, nj = n[(d + 1) % 3], nk = n[(d + 2) % 3];
    auto* mask = a.arrays[faces[side]].allocate<int>((nj + 4) * (nk + 4));
    a.arrays[faces[side]].shape = {4, 2, 1, nj + 4, 1, nk + 4};
    std::fill_n(mask, (nj + 4) * (nk + 4), -100);
    auto& cad = mesh.cad[side];
    cad.resize((nj + 4) * (nk + 4));
    in.expect(faces[side], (nj + 2) * (nk + 2));
    const bool physical = side % 2 ? first[d] + n[d] == mesh.global[d] : first[d] == 0;
    for (int k = 0; k < nk + 2; ++k)
      for (int j = 0; j < nj + 2; ++j) {
        const int p = j + (nj + 4) * k;
        if (physical) mask[p] = -5;
        cad[p] = in.get();
      }
  }
  in.end();
}

void allocate(CoastBlock& a, const Index& n) {
  a.nx = n[0]; a.ny = n[1]; a.nz = n[2];
  require((a.nx + 4LL) * (a.ny + 4LL) * (a.nz + 4LL) <= INT32_MAX / 49, "large block");
  a.sy = a.nx + 4; a.sz = a.sy * (a.ny + 4); a.n = a.sz * (a.nz + 4);
  *a.arrays["l"].allocate<int>(1) = a.nx + 1;
  *a.arrays["m"].allocate<int>(1) = a.ny + 1;
  *a.arrays["n"].allocate<int>(1) = a.nz + 1;
  auto offsets = [&](const char* name, int count, int stride) {
    int* offset = a.arrays[name].allocate<int>(count + 5);
    a.arrays[name].shape = {4, 1, 0, count + 4};
    for (int j = 0; j <= count + 4; ++j) offset[j] = (j - 1) * stride;
  };
  offsets("jo", a.ny, a.sy);
  offsets("ko", a.nz, a.sz);
  const int lo = -a.sy - a.sz;
  for (auto name : {"imbflag", "imbmark", "imb_geom_source"}) {
    a.arrays[name].allocate<int>(a.n);
    a.arrays[name].shape = {4, 1, lo, lo + a.n - 1};
  }
  for (auto name : {"x", "y", "z", "xv", "yv", "zv", "w1", "w2", "w3", "ajc",
                    "b11", "b12", "b13", "b21", "b22", "b23", "b31", "b32", "b33",
                    "imbflag_real", "imbnormx", "imbnormy", "imbnormz", "imb_wall_dist"}) {
    a.arrays[name].allocate<float>(a.n);
    a.arrays[name].shape = {4, 1, lo, lo + a.n - 1};
  }
  const auto size = std::size_t(6) * std::max(a.nx, a.nz) * a.ny;
  a.outgoing.reserve(size);
  a.incoming.reserve(size);
}

float vertex(const std::vector<double>& axis, int i) {
  const int last = int(axis.size()) - 1;
  if (i < 0) return float(axis[0] + i * (axis[1] - axis[0]));
  if (i > last) return float(axis[last] + (i - last) * (axis[last] - axis[last - 1]));
  return float(axis[i]);
}

float det(const Basis& t) {
  const auto& i = t[0];
  const auto& j = t[1];
  const auto& k = t[2];
  return i[0] * (j[1] * k[2] - k[1] * j[2])
       - j[0] * (i[1] * k[2] - k[1] * i[2])
       + k[0] * (i[1] * j[2] - j[1] * i[2]);
}

Triple dual(const Basis& t, int d, float volume) {
  const auto& j = t[(d + 1) % 3];
  const auto& k = t[(d + 2) % 3];
  return {(j[1] * k[2] - k[1] * j[2]) / volume,
          (k[0] * j[2] - j[0] * k[2]) / volume,
          (j[0] * k[1] - k[0] * j[1]) / volume};
}

float dot(const Triple& x, const Triple& y) {
  return x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
}

struct Geometry {
  CoastBlock& a;
  Index n{a.nx, a.ny, a.nz}, stride{1, a.sy, a.sz};
  Fields x{a.f("x"), a.f("y"), a.f("z")};
  Fields v{a.f("xv"), a.f("yv"), a.f("zv")};
  Fields weight{a.f("w1"), a.f("w2"), a.f("w3")};
  float* volume = a.f("ajc");

  // Cell 2 is bounded by vertices 1 and 2. Keep the eight-term sum
  // and the four edge differences in single precision, in solver order.
  void coordinates(const CoastMesh& mesh) {
    for (int k = 0; k <= n[2] + 2; ++k)
      for (int j = 0; j <= n[1] + 2; ++j)
        for (int i = 0; i <= n[0] + 2; ++i) {
          const Index at{i, j, k};
          const int p = i + j * a.sy + k * a.sz;
          for (int d = 0; d < 3; ++d) {
            auto* q = v[d];
            q[p] = vertex(mesh.axes[d], mesh.first[d] + at[d] - 1);
            if (i && j && k) {
              const int m = p - a.sy, l = p - a.sz, b = l - a.sy;
              x[d][p] = .125f * (q[p] + q[p - 1] + q[m] + q[m - 1]
                               + q[l] + q[l - 1] + q[b] + q[b - 1]);
            }
          }
        }
    a.each([&](int p, int, int, int) {
      Basis t{};
      for (int d = 0; d < 3; ++d) {
        const int h = stride[d], r = stride[(d + 1) % 3], s = stride[(d + 2) % 3];
        for (int c = 0; c < 3; ++c) {
          const float* q = v[c] + p;
          t[d][c] = .25f * (q[0] - q[-h] + q[-s] - q[-s - h] +
                             q[-s - r] - q[-s - r - h] + q[-r] - q[-r - h]);
        }
      }
      volume[p] = det(t);
      if (!(volume[p] > 0.f && std::isfinite(volume[p])))
        throw std::runtime_error("COAST mesh: non-positive cell volume");
    });
  }

  // Intersect the segment joining the cell centers with the bilinear
  // face. A component of the segment alone is insufficient on a skew grid.
  float face_weight(int p,int d) const {
    using D=std::array<double,3>;
    const int h=stride[d], r=stride[(d+1)%3], s=stride[(d+2)%3];
    D delta{},origin{},u{},w{},warp{};
    for (int c=0;c<3;++c) {
      const auto* q=v[c]+p;
      origin[c]=x[c][p]-q[0];
      delta[c]=x[c][p+h]-x[c][p];
      u[c]=q[-r]-q[0]; w[c]=q[-s]-q[0];
      warp[c]=q[0]+q[-r-s]-q[-r]-q[-s];
    }
    const auto triple=[](const D& a,const D& b,const D& c) {
      return a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+
             a[2]*(b[0]*c[1]-b[1]*c[0]);
    };
    double t=.5, y=.5, z=.5;
    for (int iter=0;iter<100;++iter) {
      D rhs{},dy{},dz{};
      double residual=0;
      for (int j=0;j<3;++j) {
        rhs[j]=-(origin[j]+delta[j]*t-u[j]*y-w[j]*z-warp[j]*y*z);
        dy[j]=-u[j]-z*warp[j]; dz[j]=-w[j]-y*warp[j];
        residual+=std::abs(rhs[j]);
      }
      const double det=triple(delta,dy,dz);
      if (det==0.) break;
      t+=triple(rhs,dy,dz)/det;
      y+=triple(delta,rhs,dz)/det;
      z+=triple(delta,dy,rhs)/det;
      if (residual<=1.e-4 && std::isfinite(t)) return std::clamp(float(1.-t),0.f,1.f);
    }
    return interpolate(p,d);
  }

  // On the axis-aligned mesh the normal row of the bilinear face
  // intersection is independent of the two tangential coordinates.
  // The differences are REAL*4, the intersection solve is REAL*8.
  float interpolate(int p, int d) const {
    const int h = stride[d], r = stride[(d + 1) % 3], s = stride[(d + 2) % 3];
    const double delta = x[d][p + h] - x[d][p];
    const double offset = x[d][p] - v[d][p];
    if (delta != 0.) {
      const double f = 1. + offset / delta;
      if (f >= -.1 && f <= 1.1) return std::clamp(float(f), 0.f, 1.f);
    }
    Triple low{}, high{};
    for (int c = 0; c < 3; ++c) {
      const float* q = v[c] + p;
      const float mid = .25f * (q[0] + q[-r] + q[-s] + q[-s - r]);
      low[c] = mid - x[c][p];
      high[c] = x[c][p + h] - mid;
    }
    const float left = std::sqrt(dot(low, low)), right = std::sqrt(dot(high, high));
    return right / (left + right);
  }

  void weights() const {
    for (int d = 0; d < 3; ++d) {
      const int r = (d + 1) % 3, s = (d + 2) % 3;
      const int* low = a.i(faces[2 * d]);
      const int* high = a.i(faces[2 * d + 1]);
      for (int k = 1; k <= n[s] + 2; ++k)
        for (int j = 1; j <= n[r] + 2; ++j) {
          const int index = j - 1 + (n[r] + 4) * (k - 1);
          const int start = j > 1 && k > 1 && low[index] == -100 ? 0 : 1;
          const int end = n[d] + 1 + (j <= n[r] + 1 && k <= n[s] + 1 && high[index] == -100);
          const int base = j * stride[r] + k * stride[s];
          for (int i = start; i <= end; ++i) {
            const int p = base + i * stride[d];
            weight[d][p] = a.routes ? face_weight(p,d) : interpolate(p,d);
          }
        }
    }
  }

  // Physical face centers replace only the first ghost layer. Keep
  // overlap edges at their original centers for the transverse metrics.
  void boundaries() const {
    for (int d = 0; d < 3; ++d) {
      const int r = (d + 1) % 3, s = (d + 2) % 3;
      const int jh = stride[r], kh = stride[s];
      for (int side = 0; side < 2; ++side) {
        const int* mask = a.i(faces[2 * d + side]);
        for (int k = 2; k <= n[s] + 1; ++k)
          for (int j = 2; j <= n[r] + 1; ++j) {
            if (mask[j - 1 + (n[r] + 4) * (k - 1)] == -100) continue;
            const int p = (side ? n[d] + 1 : 1) * stride[d] + j * jh + k * kh;
            const int ghost = p + side * stride[d];
            for (int c = 0; c < 3; ++c) {
              const float* q = v[c] + p;
              const float sum = d == 2 ? q[0] + q[-jh] + q[-jh - kh] + q[-kh]
                             : side ? q[0] + q[-kh] + q[-jh - kh] + q[-jh]
                                    : q[0] + q[-kh] + q[-jh] + q[-jh - kh];
              x[c][ghost] = .25f * sum;
            }
            weight[d][p] = side ? 0.f : 1.f;
            volume[ghost] = 0.f;
          }
      }
    }
  }

  // Diagonal entries use vertex tangents. Cross terms require the
  // centered transverse differences of both adjoining cell centers.
  void metrics() const {
    const Fields b[] = {{a.f("b11"), a.f("b12"), a.f("b13")},
                        {a.f("b21"), a.f("b22"), a.f("b23")},
                        {a.f("b31"), a.f("b32"), a.f("b33")}};
    for (int d = 0; d < 3; ++d) {
      const int r = (d + 1) % 3, s = (d + 2) % 3;
      const int h = stride[d], jh = stride[r], kh = stride[s];
      for (int k = 2; k <= n[s] + 1; ++k)
        for (int j = 2; j <= n[r] + 1; ++j)
          for (int i = 1; i <= n[d] + 1; ++i) {
            const int p = i * h + j * jh + k * kh;
            Basis diag{}, cross{};
            for (int c = 0; c < 3; ++c) {
              const auto* q = v[c] + p;
              const auto* y = x[c] + p;
              diag[d][c] = cross[d][c] = y[h] - y[0];
              diag[r][c] = .5f * ((q[0] - q[-jh]) + (q[-kh] - q[-kh - jh]));
              diag[s][c] = .5f * ((q[0] - q[-kh]) + (q[-jh] - q[-kh - jh]));
              cross[r][c] = .25f * (y[jh] + y[jh + h] - y[-jh] - y[-jh + h]);
              cross[s][c] = .25f * (y[kh] + y[kh + h] - y[-kh] - y[-kh + h]);
            }
            const float vol = det(diag), area = det(cross);
            if (!(vol > 0.f && area != 0.f))
              throw std::runtime_error("COAST mesh: singular face");
            const auto normal = dual(diag, d, vol), row = dual(cross, d, area);
            b[d][d][p] = dot(normal, normal) * vol;
            b[d][r][p] = dot(row, dual(cross, r, area)) * area;
            b[d][s][p] = dot(row, dual(cross, s, area)) * area;
            if (!(b[d][d][p] > 0.f && std::isfinite(b[d][d][p]) &&
                  std::isfinite(b[d][r][p]) && std::isfinite(b[d][s][p])))
              throw std::runtime_error("COAST mesh: invalid face metric");
          }
    }
  }

  void immersed(std::vector<float>& source,bool edges=false) const {
    int* flag = a.i("imbflag");
    int* mark = a.i("imbmark");
    float* real = a.f("imbflag_real");
    int* kind = a.i("imb_geom_source");
    float* dist = a.f("imb_wall_dist");
    Fields normal{a.f("imbnormx"), a.f("imbnormy"), a.f("imbnormz")};
    for (int p = 0; p < a.n; ++p) real[p] = float(flag[p]);
    a.exchange(real,1,edges);
    for (int p = 0; p < a.n; ++p) {
      flag[p] = real[p] >= .5f ? 1 : 0;
      mark[p] = flag[p] ? 1 : 2;
    }
    a.each([&](int p, int i, int j, int k) {
      if (!flag[p]) return;
      Triple direction{};
      float nearest = 0.f;
      for (int d = 0; d < 3; ++d)
        for (int sign : {-1, 1}) {
          const int q = p + sign * stride[d];
          if (flag[q]) continue;
          direction[d] -= float(sign);
          const float gap = .5f * std::abs(x[d][p] - x[d][q]);
          if (gap > 0.f && (nearest == 0.f || gap < nearest)) nearest = gap;
        }
      const float length = std::sqrt(dot(direction, direction));
      if (length > 0.f) {
        mark[p] = 3;
        source[p] = 1.f;
        dist[p] = nearest;
        for (int d = 0; d < 3; ++d) normal[d][p] = direction[d] / length;
        return;
      }
      // Near-wall support is clipped to this rank and one overlap layer.
      for (int z = std::max(-1, k - 3); z <= std::min(a.nz, k + 3); ++z)
        for (int y = std::max(-1, j - 3); y <= std::min(a.ny, j + 3); ++y)
          for (int u = std::max(-1, i - 3); u <= std::min(a.nx, i + 3); ++u)
            if (!flag[u + 2 + (y + 2) * a.sy + (z + 2) * a.sz]) {
              mark[p] = 4;
              return;
            }
    });
    float* fields[]{dist, normal[0], normal[1], normal[2], source.data()};
    a.linear().exchange(fields, 5, 2, 1);
    for (int p = 0; p < a.n; ++p) kind[p] = int(source[p]);
  }
};

}  // namespace

CoastMesh read_coast_mesh(CoastBlock& a, const Path& runtime, const Path& decomp,
                          const Path& restart) {
  CoastMesh mesh;
  std::vector<float> source;
  std::exception_ptr error;
  try {
    int ranks = 0;
    require(MPI_Comm_size(a.comm, &ranks) == MPI_SUCCESS && ranks > 0 && ranks <= 1000,
            "invalid communicator size");
    const auto rank = std::to_string(a.rank + 1000).substr(1);
    const bool retained=check_identity(a, mesh, runtime, restart, rank, ranks);
    Links links;
    const auto boxes = retained ? retained_boxes(decomp, a, mesh.global, ranks, links)
                                : partitions(runtime, a, mesh.global, ranks, links);
    if (!retained) check_interfaces(runtime, rank, a, ranks, links);
    check_decomp(decomp, mesh.global, boxes, links);
    load_axes(runtime, mesh);
    const auto& box = boxes.at(a.rank);
    mesh.first = box.first;
    allocate(a, box.size);
    load_labels(runtime, rank, box, a, mesh);
    source.resize(a.n);
    Geometry{a}.coordinates(mesh);
  } catch (...) {
    error = std::current_exception();
  }
  if (a.minimum(error ? 0.f : 1.f) == 0.f) {
    if (error) std::rethrow_exception(error);
    throw std::runtime_error("COAST mesh input failed on another rank");
  }
  const Geometry g{a};
  a.linear().exchange(g.x.data(), 3, 2, 2);
  a.exchange(g.volume, 1);
  g.weights();
  g.boundaries();
  a.linear().exchange(g.x.data(), 3, 2, 2);
  a.exchange(g.volume, 1);
  g.immersed(source);
  try {
    g.metrics();
  } catch (...) {
    error = std::current_exception();
  }
  if (a.minimum(error ? 0.f : 1.f) == 0.f) {
    if (error) std::rethrow_exception(error);
    throw std::runtime_error("COAST geometry failed on another rank");
  }
  return mesh;
}


void classify_coast_grid(CoastBlock& a,const CoastDecomp& layout,const CoastGrid& grid,
                         const std::filesystem::path& surface) {
  allocate(a,grid.owned);
  a.bind(layout);
  const Geometry g{a};
  for (int side=0;side<6;++side) {
    const auto& face=grid.faces[side^1];
    auto* mark=a.arrays[faces[side]].allocate<int>((face.columns+2)*(face.rows+2));
    for (int j=0;j<face.rows;++j)
      std::copy_n(face.marker.data()+j*face.columns,face.columns,mark+j*(face.columns+2));
  }
  std::copy_n(grid.jacobian.data(),a.n,g.volume);
  for (int d=0;d<3;++d) {
    auto* x=g.x[d];
    auto* v=g.v[d];
    std::copy_n(grid.vertex[d].data(),a.n,v);
    for(int k=1;k<=a.nz+2;++k)
      for(int j=1;j<=a.ny+2;++j)
        for(int i=1;i<=a.nx+2;++i) {
          const int p=grid.offset(i,j,k), m=p-a.sy, l=p-a.sz, b=l-a.sy;
          x[p]=.125f*(v[p]+v[p-1]+v[m]+v[m-1]+v[l]+v[l-1]+v[b]+v[b-1]);
        }
  }
  a.linear().exchange(g.x.data(),3,2,2,true);
  a.exchange(g.volume,1);
  g.weights();
  g.boundaries();
  a.linear().exchange(g.x.data(),3,2,2,true);
  a.exchange(g.volume,1);
  if (a.shared && surface.empty()) std::fill_n(a.i("imbflag"),a.n,1);
  else scan_coast_z(surface,grid,g.x,a.i("imbflag"));
}

void mesh_coast_grid(CoastBlock& a,const CoastDecomp& layout,const CoastGrid& grid,
                     const std::filesystem::path& surface) {
  classify_coast_grid(a,layout,grid,surface);
  const Geometry g{a};
  std::vector<float> source(a.n);
  g.immersed(source,true);
  g.metrics();
}

}  // namespace hundun::detail
