// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <filesystem>
#include <iosfwd>
#include <set>
#include <string>
#include <string_view>
#include <vector>

struct yyjson_val;

namespace hundun::detail {

enum class OutletResponse { native, isentropic, transonic, characteristic };

inline bool outlet_response(std::string_view name,OutletResponse& out) noexcept {
  if(name=="isentropic") out=OutletResponse::isentropic;
  else if(name=="transonic") out=OutletResponse::transonic;
  else if(name=="characteristic") out=OutletResponse::characteristic;
  else return false;
  return true;
}

inline const char* outlet_response(OutletResponse value) noexcept {
  switch(value) {
  case OutletResponse::isentropic: return "isentropic";
  case OutletResponse::transonic: return "transonic";
  case OutletResponse::characteristic: return "characteristic";
  case OutletResponse::native: return "";
  }
  return "";
}

enum class PressureTime { projected, midpoint, gkc, imex };

// Collocated IMEX blocks only. The absolute residual is a mass rate (kg/s).
// No iteration history belongs to the case or its checkpoint.
struct PressureTolerances {
  double nonlinear{1.e-10};
  double relative{1.e-9};
  double absolute{1.e-30};
  bool inexact{};

  constexpr const char* policy() const noexcept { return inexact?"inexact":"fixed"; }
  constexpr bool defaults() const noexcept {
    const PressureTolerances x{};
    return nonlinear==x.nonlinear && relative==x.relative && absolute==x.absolute && !inexact;
  }
};

constexpr bool staged(PressureTime time) noexcept {
  return time==PressureTime::gkc || time==PressureTime::imex;
}

inline bool pressure_time(std::string_view name,PressureTime& out) noexcept {
  if(name=="midpoint") out=PressureTime::midpoint;
  else if(name=="gkc") out=PressureTime::gkc;
  else if(name=="imex") out=PressureTime::imex;
  else return false;
  return true;
}

inline const char* pressure_time(PressureTime value) noexcept {
  switch(value) {
  case PressureTime::midpoint: return "midpoint";
  case PressureTime::gkc: return "gkc";
  case PressureTime::imex: return "imex";
  case PressureTime::projected: return "";
  }
  return "";
}

// Boundary of all dry neighbours after the active apertures are bound.
// Zero wall temperature denotes an insulating boundary, never 0 Kelvin.
struct BlockWall {
  bool no_slip{};
  double temperature_k{};
};

struct BlockWallZone {
  std::string name;
  std::vector<int> markers;
  BlockWall value;
};

struct BlockWalls {
  BlockWall remainder;
  std::vector<BlockWallZone> zones;
  bool viscous() const noexcept {
    if(remainder.no_slip) return true;
    for(const auto& z:zones) if(z.value.no_slip) return true;
    return false;
  }
  bool read(yyjson_val* boundaries,double low,double high,
            std::set<int>& markers,std::set<std::string>& names);
  void write(std::ostream& out) const;
};

// A new initial field on exactly the same wet cells. The input receipt
// identifies its source deck. The manifest binds every native shard.
struct BlockSeed {
  std::filesystem::path root,checkpoint;
  std::string inputs,manifest,roundoff;
};

inline std::filesystem::path block_mask(const std::filesystem::path& dir,int rank) {
  return dir/("fluid."+std::to_string(rank+1000).substr(1));
}

inline std::filesystem::path block_faces(const std::filesystem::path& dir,int rank) {
  return dir/("internal."+std::to_string(rank+1000).substr(1));
}

// One row per owned wet cell in VTK order: p, T, global velocity,
// optionally rho and rhoE, then the listed mass fractions. All SI.
struct BlockPrimitives {
  std::vector<std::string> species,sha256;
  bool check_conserved{};
  bool bind(yyjson_val* field,const std::vector<std::string>& names);
};

inline std::filesystem::path block_gas(const std::filesystem::path& dir,int rank) {
  return dir/("gas."+std::to_string(rank+1000).substr(1));
}

// All externally stored grid files and any mask source are bound to
// their digests. The prepared deck preserves the partition ordering.
struct BlockFiles {
  std::filesystem::path decomp,surface,masks,internal;
  std::string config,stl;
  std::vector<std::string> vertices,fluid,markers;
  BlockPrimitives initial;

  std::filesystem::path grid(int rank) const {
    return decomp/("grid_vv."+std::to_string(rank+1000).substr(1));
  }
};

}  // namespace hundun::detail
