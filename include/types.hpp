// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#pragma once

#include <cstddef>
#include <cstdint>

namespace hundun {

struct Int3 {
  std::int32_t x{}, y{}, z{};
};

struct Real3 {
  double x{}, y{}, z{};
};

// Local fluid-side contribution of one internal thermal region.
// heat_w is positive into the gas for the accepted time interval.
struct WallHeat {
  std::uint32_t id{};
  double temperature_k{};
  std::size_t faces{};
  double area_m2{}, heat_w{};
};

// One physical port. Accumulate incoming/outgoing mass separately, before
// summation over faces, RK stages or ranks. Mass flow already includes area.
struct PortFlow {
  double area_m2{}, inward_kg_s{}, outward_kg_s{};

  void add(double area, double inward) noexcept {
    area_m2 += area;
    if (inward < 0.) outward_kg_s -= inward;
    else inward_kg_s += inward;
  }
  void integrate(const PortFlow& stage, double weight) noexcept {
    area_m2 += weight * stage.area_m2;
    inward_kg_s += weight * stage.inward_kg_s;
    outward_kg_s += weight * stage.outward_kg_s;
  }
};

template <class T>
struct Span {
  T* data{};
  std::size_t size{};
};

using FieldId = std::uint16_t;
using StageId = std::uint16_t;
using RevisionToken = std::uint64_t;
using PlanFingerprint = std::uint64_t;

}  // namespace hundun
