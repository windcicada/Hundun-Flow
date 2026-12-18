// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "hundun/v04_flow.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>

namespace hundun::v04::detail {

// Anderson acceleration of the *input* to the next nonlinear sweep. A
// single set of weights acts on all MPI ranks, including both copies of
// each interface flux. The affine map preserves the discrete continuity
// equation. No accelerated guess can be submitted to the terminal audit
// without going through remap, EOS, momentum and pressure again.
struct OuterAcceleration {
  static constexpr unsigned depth = 6;
  static constexpr unsigned width = 5;  // density, h offset, U
  static constexpr unsigned dimension = width + 6;  // plus six local faces
  using State = std::array<double, dimension>;
  using Residual = std::array<double, width>;
  using Gram = std::array<double, depth * depth>;
  using Weights = std::array<double, depth - 1>;
  struct Sample {
    State output;
    Residual residual;
  };
  struct History {
    std::array<Sample, depth> ring;
    Residual input, inverse_scale;
  };

  static void observe(History& history, unsigned iteration, const State& output,
                      Gram& gram) noexcept {
    const unsigned head = iteration % depth;
    auto& sample = history.ring[head];
    sample.output = output;
    for (unsigned k = 0; k < width; ++k)
      sample.residual[k] = (output[k] - history.input[k]) * history.inverse_scale[k];
    const unsigned n = std::min(iteration, depth - 1);
    // Last column is -D^T f. Use direct differences rather than subtracting
    // global inner products near a fixed point.
    for (unsigned k = 0; k < width; ++k) {
      Weights delta{};
      for (unsigned j = 0; j < n; ++j) {
        const auto& old = history.ring[(head + depth - 1 - j) % depth];
        delta[j] = old.residual[k] - sample.residual[k];
        for (unsigned i = 0; i <= j; ++i)
          gram[j * depth + i] += delta[j] * delta[i];
        gram[j * depth + depth - 1] -= delta[j] * sample.residual[k];
      }
    }
  }

  static Weights fit(Gram a, unsigned n, double limit) noexcept {
    Weights scale{}, b{};
    for (unsigned j = 0; j < n; ++j) {
      const double diag = a[j * depth + j];
      if (!std::isfinite(diag) || diag < 0) return {};
      if (diag > std::numeric_limits<double>::min()) scale[j] = 1 / std::sqrt(diag);
    }
    // Equilibrate and regularize nearly dependent secants. Invalid or
    // singular histories revert to the ordinary unaccelerated proposal.
    for (unsigned j = 0; j < n; ++j) {
      b[j] = a[j * depth + depth - 1] * scale[j];
      for (unsigned i = 0; i <= j; ++i) {
        double v = a[j * depth + i] * scale[j] * scale[i];
        for (unsigned k = 0; k < i; ++k)
          v -= a[j * depth + k] * a[i * depth + k];
        if (i == j) {
          v += 1.e-10;
          if (!(v > 0.) || !std::isfinite(v)) return {};
          a[j * depth + i] = std::sqrt(v);
          b[j] /= a[j * depth + i];
        } else {
          a[j * depth + i] = v / a[i * depth + i];
          b[j] -= a[j * depth + i] * b[i];
        }
      }
    }
    for (unsigned i = n; i > 0; --i) {
      const auto j = i - 1;
      for (unsigned k = j + 1; k < n; ++k)
        b[j] -= a[k * depth + j] * b[k];
      b[j] /= a[j * depth + j];
    }
    double total{};
    for (unsigned j = 0; j < n; ++j) {
      b[j] *= scale[j];
      total += std::abs(b[j]);
    }
    if (!std::isfinite(total)) return {};
    if (total > limit) for (auto& v : b) v *= limit / total;
    return b;
  }

  static Weights solve(const Gram& a, unsigned iteration, double limit = 4.) noexcept {
    // Nearly parallel corrections can produce huge unconstrained
    // coefficients. Applying the same bound to a shorter history can
    // remove more of the residual. Compare ||f||^2 - ||f+D*b||^2 after
    // bounding each fit, without collecting any additional field data.
    Weights best{};
    double improvement{};
    for (unsigned n = std::min(iteration, depth - 1); n > 0; --n) {
      const auto b = fit(a, n, limit);
      double score{};
      for (unsigned i = 0; i < n; ++i) {
        double v = 2. * a[i * depth + depth - 1] - a[i * depth + i] * b[i];
        for (unsigned j = 0; j < i; ++j)
          v -= 2. * a[i * depth + j] * b[j];
        score += v * b[i];
      }
      if (std::isfinite(score) && score > improvement) {
        improvement = score;
        best = b;
      }
    }
    return best;
  }

  static State predict(const History& history, unsigned iteration,
                       const Weights& beta) noexcept {
    const unsigned head = iteration % depth;
    const auto& current = history.ring[head].output;
    State result = current;
    const unsigned n = std::min(iteration, depth - 1);
    for (unsigned j = 0; j < n; ++j) {
      const auto& old = history.ring[(head + depth - 1 - j) % depth].output;
      for (unsigned k = 0; k < dimension; ++k)
        result[k] += beta[j] * (old[k] - current[k]);
    }
    return result;
  }
};


// Called only at the start of a subsequent sweep. The first full projection
// supplies x0. Scratch is initialized by sweep number, so neither a rejected
// attempt nor a restart can contribute a stale secant.
inline Status extrapolate_outer(
    unsigned outer, Span<OuterAcceleration::History> storage, FieldView rho,
    FieldView h, FieldView velocity, FaceFluxView flux, ConstFieldView anchor,
    ConstFieldView cp, ConstFieldView temperature, ReductionEngine& reductions,
    double& gain, double weight_limit = 4.) noexcept {
  using A = OuterAcceleration;
  gain = 0.;
  if (outer == 0) return {};
  const Int3 n = rho.interior;
  const auto count = std::size_t(n.x) * n.y * n.z;
  auto status = reductions.consensus(storage.data && storage.size == count
      ? Status{} : Status{StatusCode::invalid_plan, 17819});
  if (!status) return status;
  const auto each = [&](auto&& f) {
    std::size_t i{};
    for (int z = 0; z < n.z; ++z) for (int y = 0; y < n.y; ++y)
      for (int x = 0; x < n.x; ++x, ++i) f(Int3{x,y,z}, storage.data[i]);
  };
  A::Gram local{}, global{};
  const unsigned iteration = outer > 1 ? outer - 2 : 0;
  const auto heat = anchor.components - 1;
  each([&](Int3 c, A::History& s) {
    const A::State output{
        rho.unchecked(c,0), h.unchecked(c,0) - anchor.unchecked(c,heat),
        velocity.unchecked(c,0), velocity.unchecked(c,1), velocity.unchecked(c,2),
        flux.x.unchecked(c), flux.x.unchecked({c.x+1,c.y,c.z}),
        flux.y.unchecked(c), flux.y.unchecked({c.x,c.y+1,c.z}),
        flux.z.unchecked(c), flux.z.unchecked({c.x,c.y,c.z+1})};
    if (outer == 1) {
      const auto energy = cp.unchecked(c,0) * temperature.unchecked(c,0);
      const auto inv = energy > 0. ? 1. / std::sqrt(energy) : 0.;
      s.inverse_scale = {output[0] > 0. ? 1. / output[0] : 0., inv*inv, inv, inv, inv};
    } else {
      A::observe(s,iteration,output,local);
    }
    std::copy_n(output.begin(), A::width, s.input.begin());
  });
  if (!iteration) return {};
  status = reductions.checked_sum({local.data(),local.size()},{global.data(),global.size()});
  if (!status) return status;
  const auto weights = A::solve(global, iteration, weight_limit);
  for (const auto w : weights) gain += std::abs(w);
  if (gain == 0.) return {};
  // Reject an unsafe extrapolation on every rank before writing any field.
  // The ordinary iterate remains intact; no clipping of fluxes or scalars.
  double unsafe{}, any{};
  each([&](Int3, const A::History& s) {
    const auto guess = A::predict(s,iteration,weights);
    for (const auto v : guess) if (!std::isfinite(v)) unsafe = 1.;
    if (s.input[0] > 0. && !(guess[0] > 0.)) unsafe = 1.;
    for (unsigned k = 0; k < A::width; ++k)
      if (std::abs(guess[k] - s.input[k]) * s.inverse_scale[k] > .05) unsafe = 1.;
  });
  status = reductions.checked_max({&unsafe,1U},{&any,1U});
  if (!status || any) {
    gain = 0.;
    return status;
  }
  each([&](Int3 c, A::History& s) {
    const auto guess = A::predict(s,iteration,weights);
    std::copy_n(guess.begin(),A::width,s.input.begin());
    rho.unchecked(c,0) = guess[0];
    h.unchecked(c,0) = anchor.unchecked(c,heat) + guess[1];
    for (unsigned k = 0; k < 3; ++k) velocity.unchecked(c,k) = guess[k+2];
    flux.x.unchecked(c) = guess[5];
    flux.y.unchecked(c) = guess[7];
    flux.z.unchecked(c) = guess[9];
    if (c.x+1 == n.x) flux.x.unchecked({n.x,c.y,c.z}) = guess[6];
    if (c.y+1 == n.y) flux.y.unchecked({c.x,n.y,c.z}) = guess[8];
    if (c.z+1 == n.z) flux.z.unchecked({c.x,c.y,n.z}) = guess[10];
  });
  return {};
}

} // namespace hundun::v04::detail
