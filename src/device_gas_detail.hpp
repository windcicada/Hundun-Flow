// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include <cstddef>

namespace hundun::detail::device::gas {

// Native CUDA, using the same source-phase SI tables as gas_codegen.py.
// One packed image contains Header, Species[], Reaction[], Term[] for
// concentrations then for scattering, Span[] for species and the identity.
struct Header {
  char format[8];
  int species, reactions, terms, entries;
  double gas_constant, reference_pa;
};
struct Species {
  double weight_kg_per_kmol, split_k, low[7], high[7];
};
struct Term {
  int index;
  double factor;
};
struct Span {
  int begin, end;
};
struct Arrhenius {
  double a, b, theta_k;
};
enum class Kind : int { plain, third, lindemann, troe };
struct Reaction {
  Kind kind;
  int reversible, simple_forward, simple_reverse;
  Span forward, reverse, net, bath;
  double default_efficiency;
  Arrhenius high, low;
  double troe[4];
};
static_assert(sizeof(Header)==40 && sizeof(Species)==128 && sizeof(Reaction)==136 &&
              sizeof(Term)==16 && sizeof(Span)==8, "gas table ABI mismatch");

struct Table {
  Header shape;
  const Species *species;
  const Reaction *reactions;
  const Term *terms, *scatter;
  const Span *groups;
};

// Compare to an independently supplied identity (lower-case mechanism SHA256,
// phase, ordered species names, each NUL terminated). The caller owns both
// images and uploads the validated bytes before the first evaluation.
bool bind_table(Table &out,const void *host,std::size_t bytes,const void *device,
                const char *identity,std::size_t identity_bytes) noexcept;

struct Batch {
  int count;
  const double *temperature_k, *total_kmol_m3; // [count]
  const double *concentration_kmol_m3;         // [count, species], signed trials allowed
  double *source_kmol_m3_s, *cp_j_kg_k, *enthalpy_j_kg; // [count, species]
  double *potential, *progress; // scratch [count, species], [count, reactions]
  int *status; // [count], bit 0 input, bit 1 thermal, bit 2 kinetics
};

// All batch arrays are distinct caller-owned device buffers. The return value
// covers submission only. Consume row status on the same stream before use.
bool evaluate(const Table &table,const Batch &batch,void *stream) noexcept;

} // namespace hundun::detail::device::gas
