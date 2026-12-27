// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12


#pragma once

#include "device_motion_detail.hpp"
#include "device_monitor_detail.hpp"

namespace hundun::detail::device {

// Single Cartesian partition, four physical fields and their auxiliary
// mean. All pointers are resident buffers with the lifetime of the run.
// Explicit selection prevents using a different checkpoint RNG by accident.
enum class Generator { unset, gfortran_xoshiro };
struct GasStep {
  PdfTransport input{};
  PdfScratch scratch{};
  Control lanes[40]{};
  FlowSetup options{};
  FlowStart start{};
  FlowControl* control{};
  material::Input gas{};
  material::Scratch reactors{};
  material::Patch patch{};
  float* absolute{};     // Pa
  Motion flow{};
  Observation* monitor{};
  ExitSample* exit_samples{}; // leader only, step entry and post-pressure work
  Generator generator{};
  bool baseline{};
  float resolution{};
};

enum class Phase { start, predictor, source, pdf, mix, chemistry, thermal, motion, review, done };
struct StepLog {
  Phase phase{};
  FlowControl control{};
  Result pdf[10]{};
  int batches{};
  material::Report chemistry{};
  MotionLog motion{};
  Observation totals{};
  ExitSample exits[2]{};
  Times times{};
};

// No file or host field access. Only after all gates pass are the
// accepted state and duration advanced. Caller owns the physical clock.
bool advance_gas(Resident& run,GasStep& step,StepLog& log,bool (*stop)()=nullptr);

}  // namespace hundun::detail::device
