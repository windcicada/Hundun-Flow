# GTMC P10i | BiCGStab residual and correction storage

Relative to [P10h](gtmc-p10h.md), the three-step mean changed from
**96.549 to 95.613 s/step** (0.97% saved). Pressure solves took
4.477 s/step and PDF solves took 9.926 s/step with identical
iteration counts. The comparison covers GTMC steps 32001–32003.

This development prerelease contains [solver commit ba91323da257](https://github.com/windcicada/Hundun-Flow/commit/ba91323da25775688fe8a7b5513f05a04302602d)
and a documentation-only commit. The comparison uses one node, Clang
Release, FP64 and 128 MPI ranks bound to physical cores. Both versions
use the P10h partition, 5,453,233 fluid cells, four physical IEM fields
(Cφ = 2), a separate auxiliary pressure field, seven species and a
9.918570412992266e-7 s step. Timing covers maximum-rank advance from
CFL evaluation through acceptance, excluding startup and checkpoint I/O.

## What changed

In bounded, per-call BiCGStab, forming the intermediate residual consumes
the old residual. The solver reuses this storage for the intermediate
and then for the next residual. The second preconditioned direction stays
live through its operator product and the two omega dots. The full
update reads each correction value before replacing it with the next
solution. Slots 0, 6 and 10 accommodate the current solution, the best
iterate and the correction, even if the first two differ.

This removes two separate write destinations from the full update.
The arithmetic still reads six scalar values and writes two per cell.
No assumption about cache misses is needed to count the distinct
streams. Best-iterate selection, slot revisions, finite checks, dot
order, stopping criteria and terminal residual evaluation are preserved.
Prepared preconditioners keep their registered inputs 3/4 and outputs
5/6 throughout the solve. Unbounded solves retain the existing layout.

## Step 32003 selection

All trials read the same compatible native step 32002 restart.

| Version | Step (s) | Pressure solve (s) | PDF solve (s) | PDF transport (s) |
| --- | ---: | ---: | ---: | ---: |
| P10h | 97.119 | 4.859 | 10.761 | 21.008 |
| T1 | 95.729 | 4.496 | 9.803 | 20.024 |
| T2 | 95.319 | 4.542 | 9.878 | 20.132 |
| T3 | 95.785 | 4.551 | 9.824 | 20.064 |
| T4 (P10i) | 96.750 | 4.495 | 9.912 | 20.193 |

* T1 tried storage reuse on the GTMC DILU path.
* T2 overlapped a nonblocking start check with internal stencil work on
  a subset of z planes. It waited for start agreement before waiting on
  the halo requests. The two solve timers together grew by
  0.122 s from T1. The lower step time coincided
  with a 0.615 s decrease in the separately
  timed flux remap and endpoint checks.
* T3 tried smaller persistent Krylov messages instead of overlap.
  For payloads of at most 3,584 doubles per peer it limited each chunk
  to 448 doubles. Combined solve time grew by 0.075 s
  from T1.
* T4 retains storage reuse with a separate fixed-slot path for prepared
  batches. It leaves MPI scheduling and the matrix kernel unchanged.

Small differences between single trials include run-to-run variability.
The two communication variants showed no incremental solve-time benefit.
All screens took 16 outer iterations, 406 pressure iterations and 688 PDF
iterations. Each had 828 pressure and 1,663 PDF operator applications,
201 PDF solves, no capped PDF solve and a maximum PDF residual of
9.0447e-12.


## Where the time went

Separate runs on the same step recorded 27,547 world reductions per
version, including 9,831 in PDF and 4,626 in pressure. The following
table covers 1,094 full updates and 2,188 operator intervals in the
recurrence. Times are seconds per rank accumulated over both systems.
The mean and maximum are taken over the 128 rank totals. Delay is mean
time waiting for the last arrival at the next collective. The last two
columns give Pearson correlations of local time with all cells and
fluid cells per partition. Cell counts come from the unchanged P10g partition used by both versions.

| Interval | Version | Mean | Max | Slowest rank | Delay | All cells | Fluid cells |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full update | P10h | 1.597 | 1.804 | 64 | 0.305 | 0.965 | -0.746 |
| Full update | P10i | 0.970 | 1.113 | 64 | 0.216 | 0.903 | -0.762 |
| Exchange through local dot | P10h | 5.642 | 6.105 | 61 | 0.693 | -0.555 | 0.857 |
| Exchange through local dot | P10i | 5.516 | 6.016 | 94 | 0.705 | -0.566 | 0.867 |
| Products with dots | P10h | 3.736 | 4.212 | 61 | 0.693 | -0.556 | 0.856 |
| Products with dots | P10i | 3.662 | 4.165 | 94 | 0.705 | -0.568 | 0.867 |
| Pack and start | P10h | 0.201 | 0.373 | 69 | 0.280 | 0.199 | 0.000 |
| Pack and start | P10i | 0.211 | 0.411 | 69 | 0.316 | 0.173 | 0.030 |
| Between checks | P10h | 0.024 | 0.030 | 71 | 0.050 | 0.310 | -0.247 |
| Between checks | P10i | 0.023 | 0.031 | 66 | 0.036 | 0.251 | -0.162 |

The full update and next local dot changed from 1.597 to 0.970 s
(39.27% less time). The combined interval from the preconditioner
status return through the next local matrix product and dot changed
from 5.642 to 5.516 s. It includes packing, start agreement,
completion, unpacking and multiplication. Its subintervals overlap the
rows above.

The baseline's 1.619 s in the start checks included
1.339 s after all ranks arrived. This may include
point-to-point progress. Only 0.024 s separated the
return from the start checks and entry to the completion checks.
Ranks 61, 93, 62 and 94 accounted for 2000
of 2,188 last arrivals after a product and local dot. Large partitions
by cell count tended to take longer updating vectors, while fluid-rich
partitions took longer multiplying the matrix.

| Interval in seconds | PDF P10h | PDF P10i | Pressure P10h | Pressure P10i |
| --- | ---: | ---: | ---: | ---: |
| Initial vectors and first dot | 0.144 | 0.145 | 0.014 | 0.015 |
| Retain iterate to next cached dot | 0.002 | 0.002 | 0.002 | 0.002 |
| Search direction | 0.298 | 0.217 | 0.223 | 0.163 |
| Solution, residual, next dot and scale | 1.013 | 0.606 | 0.584 | 0.363 |
| First product and dot | 1.220 | 1.174 | 0.653 | 0.610 |
| Second product and dot pair | 1.184 | 1.184 | 0.678 | 0.695 |
| Estimated matrix action | 1.934 | 1.909 | 1.034 | 1.033 |
| Estimated local dots and solver overhead | 0.410 | 0.386 | 0.267 | 0.243 |
| Dot and norm collectives | 0.893 | 0.814 | 0.359 | 0.342 |
| Status collectives | 0.714 | 0.682 | 0.347 | 0.332 |
| Arrival delay in status collectives | 0.659 | 0.626 | 0.322 | 0.312 |
| Halo collectives | 1.265 | 1.227 | 0.596 | 0.572 |

The two sampling estimates subdivide the product intervals using
program counter samples every 9.797 ms. They exclude initial and final
true residual products. Arrival delay is included in collective time.
Profiled runs are excluded from the advance timings.

## Independent continuous and native restart checks

The solver was rebuilt from the selected source commit. The two-rank
Krylov test passed. In a two-iteration case with a worse second
iterate, prepared and ordinary preconditioning returned the same first
iterate and true residual. All four prepared applications used the
registered vector slots. Both versions
imported step 32000 independently. The mass and energy reconstruction
offsets remained -1.704e-05 and 8.183e-06 relative to the source.
Conservation checks start at the reconstructed state. The step 32002
native manifests matched byte for byte.

| Step | P10h (s) | P10i (s) | Outer | Pressure iterations | PDF iterations | Original pressure Linf | Limit |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32001 | 96.314 | 95.318 | 16 | 406 | 741 | 1.238e-10 | 3.359e-10 |
| 32002 | 96.766 | 96.072 | 16 | 410 | 692 | 1.502e-10 | 3.359e-10 |
| 32003 | 96.566 | 95.450 | 16 | 406 | 688 | 2.971e-10 | 3.359e-10 |

| Step | Pressure P10h (s) | Pressure P10i (s) | PDF solve P10h (s) | PDF solve P10i (s) | Sum of solve savings (s) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 32001 | 4.879 | 4.554 | 11.260 | 10.392 | 1.193 |
| 32002 | 4.888 | 4.479 | 10.558 | 9.766 | 1.200 |
| 32003 | 4.840 | 4.398 | 10.526 | 9.620 | 1.348 |

| Mean seconds per step | P10h | P10i | Time saved |
| --- | ---: | ---: | ---: |
| Step | 96.549 | 95.613 | +0.97% |
| Pressure linear solve | 4.869 | 4.477 | +8.04% |
| Frozen PDF transport | 21.031 | 20.078 | +4.53% |
| PDF linear solve within transport | 10.781 | 9.926 | +7.93% |
| Remap and endpoint check | 20.099 | 20.519 | -2.09% |

Pressure and PDF linear solves saved 0.392 and 0.855 s/step
(8.04% and 7.93%). Stage clocks can overlap and peak on
different ranks. The PDF solve is included in the transport time.
The full step difference of 0.935 s also reflects changes in other
stages and run-to-run variability.

All four advances passed on their first attempt with no capped PDF
solve. The peak terminal M, E and Y residuals were 6.873e-05,
1.222e-08 and 5.105e-15, below 1e-4. Peak directional CFL was
0.285864 against 0.3. Relative mass, total energy and individual
species or element defects peaked at 1.462e-15, 4.799e-10
and 3.172e-13. All 44 species and element balance rows
passed 1e-6. Both continuous and resumed diagnostics matched the
corresponding P10h files byte for byte.

The independent restart from P10i's own step 32002 checkpoint reproduced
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
