// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12
#pragma once

#include <array>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <optional>
#include <string>
#include <vector>

namespace hundun::detail {

namespace device { struct Observation; struct Times; }
struct CoastBlock;
struct FlowSweep;
struct PdfResult;

// Enabled patches in input order. The inlet target is in kg/s.
struct CoastPatchFlow {
  std::string name, kind;
  float target{};
};

struct CoastLogOptions {
  std::filesystem::path root, log_dir{"."}, info_dir{"Info"}, screen_file{"screen"};
  bool screen_enabled{true}, performance_monitor{}, debug_info{};
  std::array<int,8> seed{};
  std::vector<CoastPatchFlow> patches;
  bool resident{};
  std::optional<double> inlet_target;
};

// COAST prints the running average per invocation of each CPU counter.
// A fused stage has no separate samples. Its cost stays in the enclosing stage.
struct CoastCpu {
  static double now() noexcept { return double(std::clock())/CLOCKS_PER_SEC; }
  struct Series {
    double sum{};
    unsigned long long count{};
    void record(double start) noexcept {
      sum += CoastCpu::now()-start;
      ++count;
    }
    double mean() const noexcept { return count ? sum/double(count) : 0.; }
  };
  Series flow, momentum, continuity, boundary, statistics;
  Series scalar, mixing, reactor, pdf, spray, pressure;
};

struct CoastSaving {
  int initial_step{}, stepsave{};
  bool restart_written{}, visit_written{}, finished{};
};

class CoastScreen {
public:
  CoastCpu cpu;

  // Collective. The output directory is independent of the input archive.
  bool open(CoastBlock&, const CoastLogOptions&, int initial_step);
  // Capture the imposed state immediately after prepare_flow, before chemistry.
  void capture_inlet(CoastBlock&);
  // Only scalar reductions. Valid until the corresponding screen write.
  void capture_device(const device::Observation&,const device::Times&,double seconds);
  // Collective. Supply the actual completed saves and the root's PDF solves.
  bool write(CoastBlock&, int step, float time, float dt_before,
             const std::vector<FlowSweep>& flow, const std::vector<PdfResult>& pdf,
             CoastSaving saving = CoastSaving{});
private:
  CoastLogOptions options_;
  std::ofstream screen_, timing_;
  std::vector<float> extrema_;
  int ranks_{}, previous_{-1}, summaries_{};
  double start_{}, last_{}, mass_{}, owner_mass_{};
  float inlet_{};
  bool captured_{};
  const device::Observation* observed_{};
  const device::Times* times_{};
  double seconds_{};
};

} // namespace hundun::detail
