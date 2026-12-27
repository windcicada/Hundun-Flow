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

// Source NASA7 pressure-enthalpy query. Bounds belong to the provider,
// independent of kinetic activation and the nominal polynomial fit range.
struct Recovery {
  int count;
  double minimum_k, maximum_k;
  const double *pressure_pa, *target_j_kg; // [count], absolute pressure, thermochemical h
  const double *mass_fraction; // [count, species], phase order, no renormalization
  const double *hint_k; // optional [count], local to each query
  double *temperature_k, *density_kg_m3, *enthalpy_j_kg, *cp_j_kg_k;
  // Optional pair, can feed Batch directly without a host conversion.
  double *total_kmol_m3, *concentration_kmol_m3;
  int *status; // [count], 0 success, 1 input, 2 mixture, 3 inversion, 4 EOS
};

bool recover(const Table &table,const Recovery &query,void *stream) noexcept;

// Independent fixed-T,rho intervals for the molar (rtol=0) source provider.
// The host selects active rows and the dependent species in phase order.
struct Report {
  // Positive codes propagate initial PH rejection. Negative codes:
  // -1 step budget, -2 invalid rate/time, -3 resolution, -4 step size/error,
  // -5 Newton failure, -6 composition or energy ledger, -7 final PH.
  int status, steps, evaluations, jacobians, order, error_tests, convergence_failures;
  double max_error, repair_kmol_kg, mass_defect_kg_m3;
  double temperature_k, density_kg_m3, cp_j_kg_k, heat_j_m3;
};
struct Interval {
  Recovery initial;
  int closure, max_steps;
  double atol_kmol_kg;
  const double *duration_s;
  double *mass_fraction; // output [count, species]
  double *initial_rate_kmol_kg_s; // optional diagnostic [count, species]
  Report *report; // one per row. Only status==0 permits publication.
};

// Capacity in doubles, not bytes. A pool smaller than the number of queries
// is reused in the same launch. No controller state survives across rows.
std::size_t worker_size(const Table &table) noexcept;
bool advance(const Table &table,const Interval &interval,double *work,
             std::size_t capacity,void *stream) noexcept;

} // namespace hundun::detail::device::gas
