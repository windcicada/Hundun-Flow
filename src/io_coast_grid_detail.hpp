// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include <array>
#include <filesystem>
#include <optional>
#include <vector>

namespace hundun::detail {

// Formatted legacy Decomp/config. A face may be split over several
// transfers, even between the same pair of ranks. Endpoints are inclusive
// Fortran indices. Descending ranges must be traversed in reverse.
struct CoastTransfer {
  int depth{}, kind{}, source{}, target{};  // 1 face, 2 edge, 3 corner
  std::array<int, 6> send{}, receive{};    // i0,i1,j0,j1,k0,k1
};

struct CoastDecomp {
  // The old fixed-width Globals line can overflow to ****. Never infer
  // a Cartesian global extent or rank lattice from these display fields.
  std::array<std::optional<int>, 3> global{};
  std::array<int, 2> passes{};
  std::vector<std::array<int, 3>> owned;
  std::vector<CoastTransfer> transfers;  // Both sections, original order.
};

struct CoastGridFace {
  // Compact native point order including the perimeter. UVW are stored
  // before any case-specific boundary patch is applied.
  int columns{}, rows{};
  std::vector<int> marker;
  std::vector<std::array<float, 3>> velocity;
};

struct CoastGrid {
  int rank{};
  std::array<int, 3> owned{};  // lp1-2,mp1-2,np1-2
  float length_m{}, time_s{};
  std::array<float, 3> initial_velocity{};
  // North, south (j,k), east, west (k,i), right, left (i,j).
  std::array<CoastGridFace, 6> faces;

  // Addressed like the original two-halo gas state. Each vertex
  // component is supplied on 0:lp1,0:mp1,0:np1. Centers and signed
  // center Jacobians are valid on owned cells 2:l,2:m,2:n only.
  // grid_vv has no volume IBM flags. Geometry does not imply fluid.
  std::array<std::vector<float>, 3> vertex, center;
  std::vector<float> jacobian;

  int sy() const noexcept { return owned[0] + 4; }
  int sz() const noexcept { return sy() * (owned[1] + 4); }
  int lower() const noexcept { return -sy() - sz(); }
  int offset(int i, int j, int k) const noexcept { return i + j * sy() + k * sz(); }
  int native(int i, int j, int k) const noexcept { return offset(i,j,k) + lower(); }

  // Columns of the center Jacobian in native single-precision order.
  std::array<std::array<float,3>,3> tangents(int p) const noexcept {
    std::array<std::array<float,3>,3> t{};
    for (int d=0;d<3;++d) {
      const auto* v=vertex[d].data()+p;
      const float a=v[0], b=v[-1], c=v[-sy()], e=v[-sy()-1];
      const float f=v[-sz()], g=v[-sz()-1], h=v[-sz()-sy()], q=v[-sz()-sy()-1];
      t[0][d]=.25f*(a-b+f-g+h-q+c-e);
      t[1][d]=.25f*(a-c+b-e+g-q+f-h);
      t[2][d]=.25f*(a-f+c-h+e-q+b-g);
    }
    return t;
  }
};

// Noncollective, one grid at a time. No interpolation, mesh replacement,
// halo execution or IBM classification takes place during import.
CoastDecomp read_coast_decomp(const std::filesystem::path& decomp);
CoastGrid read_coast_grid(const std::filesystem::path& decomp, const CoastDecomp& layout,
                          int rank);

// Interior of the STL represents the fluid (solid_model=false).
void scan_coast_z(const std::filesystem::path&,const CoastGrid&,
                  const std::array<float*,3>& center,int* flag);

struct CoastBlock;
// Use the native FP32 centre, boundary and overlap order for the fluid
// mask. This stage neither builds pressure coefficients nor advances gas.
void classify_coast_grid(CoastBlock&,const CoastDecomp&,const CoastGrid&,
                         const std::filesystem::path& surface);
void mesh_coast_grid(CoastBlock&,const CoastDecomp&,const CoastGrid&,
                     const std::filesystem::path& surface);

}  // namespace hundun::detail
