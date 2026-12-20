# GTMC P10h | Bounded BiCGStab vector reuse

Relative to [P10g](gtmc-p10g.md), the three-step mean changed from
**97.791 to 96.549 s/step** (1.27% saved). Pressure solves took
4.869 s/step and PDF solves took 10.781 s/step with identical
iteration counts. The comparison covers GTMC steps 32001–32003.

This development prerelease contains [solver commit e92ed5d6d77e](https://github.com/windcicada/Hundun-Flow/commit/e92ed5d6d77e7aae2cca8cf3e30f50b6a5b606d3)
and a documentation-only commit. The comparison uses one node, Clang
Release, FP64 and 128 MPI ranks bound to physical cores. Both versions
use the P10g partition, 5,453,233 fluid cells, four physical IEM fields
(Cφ = 2), a separate auxiliary pressure field, seven species and a
9.918570412992266e-7 s step. Timing covers maximum-rank advance from
CFL evaluation through acceptance, excluding startup and checkpoint I/O.

## What changed

The bounded finite-volume recurrence now initializes the shadow residual
and first search direction while accumulating the first local dot in the
original compensated order. These three operations use one residual read
and two writes per cell, down from four logical reads and two writes.
The zero-start path also initializes the solution and residual together.

The best iterate stays in its workspace slot. When the current iterate
is the best, the full update writes the other slot. Otherwise it can
overwrite the current iterate. Only strict improvement moves the best
view. The updated slot receives its own revision. This avoids repeated
whole-vector copies without allocating another vector. The intermediate
residual retains its finite checks and skips the unused maximum in the
bounded path. The separate half-step convergence path retains its copy.

Stopping criteria, DILU, operator rows, checked collective order and
the final true residual evaluation are unchanged.

## Screening on step 32003

Each trial used the same compatible step 32002 restart. T1 contains the
vector changes. T2 also unrolled groups of four dense rows along x.
The extra unrolling showed no clear gain in either solve, so T1 was
selected. Single-run differences include timing variability.

| Version | Step (s) | Pressure solve (s) | PDF solve (s) | PDF transport (s) |
| --- | ---: | ---: | ---: | ---: |
| P10g | 99.123 | 5.180 | 11.226 | 21.691 |
| T1 | 97.149 | 4.905 | 10.704 | 20.961 |
| T2 | 97.249 | 4.948 | 10.749 | 21.021 |

All three runs took 16 outer iterations, 406 pressure iterations and
688 PDF iterations. Each used 828 pressure operator applications and
1,663 PDF operator applications. The 201 PDF solves had no capped
termination and the maximum residual was 9.0447e-12.

## Attribution on step 32003

Separate profiling runs traced 27,547 world reductions each. Matching
the caller and checked reduction counts identified the PDF and pressure
solves. Both retained 9,831 and 4,626 collectives respectively. Times
below are seconds summed within a rank and averaged over 128 ranks.
Local intervals span the previous collective return to the next entry.
The two sample estimates subdivide the product intervals using program
counter samples every 9.797 ms. They exclude the initial and final true
residual products. Status arrival delay is part of collective time.

| Interval | PDF P10g | PDF P10h | Pressure P10g | Pressure P10h |
| --- | ---: | ---: | ---: | ---: |
| Initial vectors and first dot | 0.198 | 0.144 | 0.020 | 0.014 |
| Retain iterate to next cached dot | 0.239 | 0.002 | 0.212 | 0.002 |
| Search direction | 0.396 | 0.298 | 0.250 | 0.223 |
| Solution, residual, next dot and scale | 0.800 | 1.013 | 0.454 | 0.584 |
| First product and dot | 1.248 | 1.220 | 0.672 | 0.653 |
| Second product and dot pair | 1.207 | 1.184 | 0.707 | 0.678 |
| Estimated matrix action | 1.982 | 1.934 | 1.078 | 1.034 |
| Estimated local dots and solver overhead | 0.419 | 0.410 | 0.268 | 0.267 |
| Dot and norm collectives | 0.935 | 0.893 | 0.366 | 0.359 |
| Status collectives | 0.748 | 0.714 | 0.361 | 0.347 |
| Arrival delay in status collectives | 0.696 | 0.659 | 0.342 | 0.322 |
| Halo collectives | 1.288 | 1.265 | 0.594 | 0.596 |

The combined initialization, direction and best-iterate intervals fell
from 1.315 to 0.682 s. The full solution and residual
updates grew from 1.254 to 1.597 s across both systems. A separate
destination can require additional cache traffic. The profile measures
the interval increase without isolating its hardware cause.

Most status time was spent waiting for other ranks to arrive. Ranks
61 and 93 frequently arrived last after the matrix products in T1.
The halo startup check can include outstanding point-to-point work.
Dropping it would compromise collective failure handling. Profiled
steps are excluded from the release timings.

## Independent continuous and native restart checks

The solver was rebuilt from the selected source commit. The two-rank
Krylov test passed, including a case in which a second iterate increases
the residual and the capped solve must publish the first. Both versions
imported step 32000 independently. The mass and energy reconstruction
offsets remained -1.704e-05 and 8.183e-06 relative to the source.
Conservation checks start at the reconstructed state. The step 32002
native manifests matched byte for byte.

| Step | P10g (s) | P10h (s) | Outer | Pressure iterations | PDF iterations | Original pressure Linf | Limit |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32001 | 97.660 | 96.314 | 16 | 406 | 741 | 1.238e-10 | 3.359e-10 |
| 32002 | 98.048 | 96.766 | 16 | 410 | 692 | 1.502e-10 | 3.359e-10 |
| 32003 | 97.665 | 96.566 | 16 | 406 | 688 | 2.971e-10 | 3.359e-10 |

| Mean seconds per step | P10g | P10h | Time saved |
| --- | ---: | ---: | ---: |
| Step | 97.791 | 96.549 | +1.27% |
| Pressure linear solve | 5.105 | 4.869 | +4.63% |
| Frozen PDF transport | 21.564 | 21.031 | +2.47% |
| PDF linear solve within transport | 11.298 | 10.781 | +4.58% |
| Remap and endpoint check | 20.100 | 20.099 | +0.01% |

Pressure and PDF linear solves saved 0.236 and 0.517 s/step
(4.63% and 4.58%). Stage clocks can overlap and peak on
different ranks. The PDF solve is included in the transport time.
Other stages varied as well, so the full 1.242 s/step difference
cannot be attributed to these two timers alone.

All four advances passed on their first attempt with no capped PDF
solve. The peak terminal M, E and Y residuals were 6.873e-05,
1.222e-08 and 5.105e-15, below 1e-4. Peak directional CFL was
0.285864 against 0.3. Relative mass, total energy and individual
species or element defects peaked at 1.462e-15, 4.799e-10
and 3.172e-13. All 44 species and element balance rows
passed 1e-6. Both continuous and resumed diagnostics matched the
corresponding P10g files byte for byte.

The independent restart from P10h's own step 32002 checkpoint reproduced
the continuous step 32003 state across 1,022,312,648 compared values
with exact metadata. Maximum field and mass-flux differences were
zero against unchanged 1e-11 limits. All four transport caches matched
exactly. Cumulative budgets have different start steps (32000 and 32002).
Subtraction over the common step left 5.294e-23 kg and 1.388e-17 J,
one extended-precision inventory spacing each. Independent BDF1 replay
reproduced all four stored cumulative values exactly.

The evidence covers a short GTMC window. Long-run throughput, 624CF
performance, physical accuracy and a matched Fortran speed ratio
remain open.
