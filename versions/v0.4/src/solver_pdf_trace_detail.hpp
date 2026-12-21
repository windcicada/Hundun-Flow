// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include <cstddef>
#include <cstdio>

namespace hundun::v04::detail {

// The application and its synchronous step run on the same thread. Keep
// diagnostics out of case fingerprints, persistent solver state and MPI.
class PdfTrace {
 public:
  explicit PdfTrace(bool enabled) noexcept : previous_(enabled_) { enabled_ = enabled; }
  ~PdfTrace() { enabled_ = previous_; }
  PdfTrace(const PdfTrace&) = delete;
  PdfTrace& operator=(const PdfTrace&) = delete;

  static void equation(unsigned long long step, unsigned seq, std::size_t field,
                       unsigned round, unsigned sweep, std::size_t component,
                       bool heat, unsigned iterations, bool guess, bool patch,
                       double residual, double scale, double limit) noexcept {
    if (!enabled_) return;
    std::fprintf(stdout,
        "pdf_equation step=%llu seq=%u field=%zu round=%u sweep=%u component=%zu "
        "heat=%d iterations=%u guess=%d patch=%d residual=%.17g scale=%.17g limit=%.17g\n",
        step, seq, field, round, sweep, component, int(heat), iterations,
        int(guess), int(patch), residual, scale, limit);
  }

 private:
  inline static thread_local bool enabled_{};
  bool previous_;
};

}  // namespace hundun::v04::detail
