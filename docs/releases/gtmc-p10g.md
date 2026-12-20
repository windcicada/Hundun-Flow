# GTMC P10g | ESF flux correction and frozen PDF transport

The three-step mean fell from **102.199 to 97.791 s/step** relative
to [P10f](gtmc-p10f.md), saving 4.31% of advance time. The ESF
flux remap including endpoint checks took 20.100 s/step (14.14%
less), and frozen PDF transport took 21.564 s/step (5.60% less).
The two versions took the same outer, pressure and PDF iterations.

This development prerelease contains [solver commit 2c2f1658a846](https://github.com/windcicada/Hundun-Flow/commit/2c2f1658a846a57223dee2591eb5d8bb78296ce9)
and a documentation-only commit. The comparison uses one node, Clang
Release, FP64 and 128 MPI ranks bound to physical cores. Both versions
use the P10f partition, 5,453,233 fluid cells, four physical IEM fields
(Cφ = 2), a separate auxiliary pressure field, seven species and a
9.918570412992266e-7 s step. Timing covers maximum-rank advance from
CFL evaluation through acceptance, excluding startup and checkpoint I/O.

## What limited the two phases

In the original step 32003 profile, remap operator time per rank
correlated with fluid cell count (r = 0.989).
The four ranks 94, 62, 93 and 61 arrived last at 315 of 381 operator
reductions. Repeated face tests, scalar donor lookup and cross-component
writeback were on this path.

The slow ranks for PDF assembly and closure were different. Ranks
37, 69, 70 and 38 each owned 72,200 cells, including many solid cells.
They arrived last at 198 of 201 reductions. Their mean local interval
was 6.035 s compared with 5.060 s for the
four ranks identified in the remap. Samples implicated repeated
immersed-boundary cut-row evaluation and face diffusion work.
The full-grid mixture builder also revalidated the same scalar views
inside its face loop.

## Implementation

* The remap now prepares the ordered inflow list once per cell and
  reads each component at its own stride. Physical donor relations,
  including conditional outlet backflow, still use the boundary plan.
  The extended-precision face order is unchanged. A dense sweep copies
  complete interior x-lines after recording the component masks.
  Sparse updates retain the original bitwise change tracking. A
  terminal residual still requires the full halo and a dense sweep.
* The frozen PDF assembler stages validated cut-cell rates in the idle
  linear RHS workspace before publishing them. It reads compatible
  diffusion faces from the existing cache and avoids computing a
  convection term that combined transport overwrites. The standalone
  face API checks its own views. The grid builder checks the views
  before traversal and still checks the local inputs on each face.
* Identical accepted and previous scalar planes share their history
  checks. Every trial value is checked. Within a frozen sweep, MPI and
  periodic rows can retain the correction coefficients when face keys,
  storage and diagonals match. Physical boundary rows are closed for
  each component. Current residuals are used everywhere and the
  divergence correction is applied to each diagonal once.

## Step 32003 screen

The three runs used the same native step 32002 checkpoint. T1 changed
only the flux remap. T2 added frozen PDF changes. T2 was selected.
The screen saved 5.41% overall relative to P10f.

| Build | Step (s) | Remap with endpoint (s) | PDF (s) | Assembly (s) | Closure (s) |
| --- | ---: | ---: | ---: | ---: | ---: |
| P10f | 103.218 | 23.518 | 22.892 | 5.142 | 3.103 |
| T1 | 99.220 | 20.244 | 22.836 | 5.064 | 3.096 |
| P10g (T2) | 97.637 | 20.087 | 21.414 | 4.559 | 2.505 |

Each run took 16 outer iterations, 406 pressure iterations, 201
frozen PDF solves and 688 PDF iterations. The peak PDF residual
was 9.045e-12. Remap residuals, predictor updates,
bound retries and pressure records agreed. The diagnostic files
matched byte for byte.

## Rank imbalance in separate instrumented runs

The same profiler and restart manifest were used for both versions.
We matched the positions and counts of 27,547 world reductions per
rank. Local time runs from the previous reduction return to the
next entry. The time columns sum the maximum local interval for each
event. Delay columns sum each rank's time to the last arrival and
average over ranks. Figures are in seconds for step 32003.

| Interval | Events | P10f time | P10g time | P10f delay | P10g delay |
| --- | ---: | ---: | ---: | ---: | ---: |
| Remap operator | 381 | 10.546 | 7.961 | 3.265 | 2.376 |
| Writeback and local sweeps | 257 | 4.059 | 3.695 | 1.907 | 1.671 |
| Common face preparation | 31 | 2.022 | 1.423 | 0.610 | 0.423 |
| PDF backup, assembly and closure | 201 | 6.163 | 5.392 | 1.712 | 1.224 |
| Factor setup | 201 | 0.874 | 0.843 | 0.157 | 0.156 |

The summed mean arrival delay in the two remap intervals changed from
5.172 to 4.047 s. The four high-fluid-count ranks still
accounted for 339 of 381 last arrivals in the remap operator.
The original four slow PDF ranks were last 185 of 201 times.
Their mean local interval fell to 5.305 s while the
high-fluid group averaged 4.813 s. The partition was
unchanged. Arrival delays overlap phase times. These profiling runs
are excluded from the advance benchmarks.

## Independent continuous and native restart checks

The solver was rebuilt from the selected source commit. The two-rank
local ESF flux test and species conservation test passed. Both builds
imported step 32000 independently. The mass and energy reconstruction
offsets remained -1.704e-05 and 8.183e-06 relative to the source.
Conservation checks start at the reconstructed state. The step 32002
native manifests matched byte for byte.

| Step | P10f (s) | P10g (s) | Outer | Pressure iterations | PDF iterations | Original pressure Linf | Limit |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32001 | 101.863 | 97.660 | 16 | 406 | 741 | 1.238e-10 | 3.359e-10 |
| 32002 | 102.526 | 98.048 | 16 | 410 | 692 | 1.502e-10 | 3.359e-10 |
| 32003 | 102.207 | 97.665 | 16 | 406 | 688 | 2.971e-10 | 3.359e-10 |

| Mean seconds per step | P10f | P10g | Time saved |
| --- | ---: | ---: | ---: |
| Step | 102.199 | 97.791 | +4.31% |
| ESF remap including endpoint | 23.412 | 20.100 | +14.14% |
| Ordinary remap | 20.610 | 17.476 | +15.21% |
| Endpoint remap | 2.802 | 2.625 | +6.33% |
| Frozen PDF transport | 22.843 | 21.564 | +5.60% |
| PDF assembly | 5.113 | 4.567 | +10.68% |
| PDF row closure with consensus | 3.069 | 2.480 | +19.18% |
| PDF factor setup | 0.822 | 0.802 | +2.40% |
| PDF linear solve | 11.307 | 11.298 | +0.08% |
| Pressure linear solve | 5.075 | 5.105 | -0.59% |

Rows include subphases with overlapping clocks and different maximum
ranks. The closure timer includes status consensus. The original
PDF solver and pressure preconditioner were retained.

All four advances passed on their first attempt with no capped PDF
solve. The peak terminal M, E and Y residuals were 6.873e-05,
1.222e-08 and 5.105e-15, below 1e-4. Peak directional CFL was
0.285864 against 0.3. Relative mass, total energy and individual
species or element defects peaked at 1.462e-15, 4.799e-10
and 3.172e-13. All 44 species and element balance rows
passed 1e-6. Both continuous and resumed diagnostics matched the
corresponding P10f files byte for byte.

The independent restart from P10g's own step 32002 checkpoint reproduced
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
