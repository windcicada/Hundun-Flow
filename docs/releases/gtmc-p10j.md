# GTMC P10j | Thermodynamics and stochastic-field flux correction

Mean advance time fell from **95.613 to 91.584 s/step** (4.21%) relative
to [P10i](gtmc-p10i.md). The largest change came from the thermodynamic
refreshes inside the pressure and enthalpy iterations. The correction
kernel still has substantial load imbalance.

[Solver revision](https://github.com/windcicada/Hundun-Flow/commit/5db918e0b713a43fcf99eeaf499405f19ed4f946).
One idle node, 128 MPI ranks bound to physical cores, Clang Release, FP64,
unchanged partition and time step (9.918570412992266e-7 s).
The GTMC case has 5,453,233 fluid cells, seven species, four physical
IEM fields (Cphi = 2) and an auxiliary field. Advance time uses the
slowest rank from CFL evaluation through acceptance. Setup, checkpoint
I/O and separate sampling runs are excluded.

| Three-step mean (s/step) | P10i | P10j | Reduction |
| --- | ---: | ---: | ---: |
| Step | 95.613 | 91.584 | 4.21% |
| Thermodynamics, sum of per-refresh maxima | 16.250 | 12.571 | 22.64% |
| Thermodynamics, mean rank time | 11.408 | 8.831 | 22.59% |
| Thermodynamics, max minus mean | 4.842 | 3.739 | 22.76% |
| Flux correction including endpoint | 20.519 | 20.224 | 1.44% |
| Outer correction | 17.914 | 17.726 | 1.05% |
| Endpoint and audit | 2.605 | 2.498 | 4.14% |
| Frozen PDF transport | 20.078 | 20.105 | -0.14% |
| PDF linear solves | 9.926 | 9.913 | 0.13% |
| Enthalpy update | 10.999 | 9.068 | 17.56% |
| Pressure linear solves | 4.477 | 4.480 | -0.07% |
| Chemistry | 3.256 | 3.230 | 0.80% |

Thermodynamic time sums the rank maxima over 16 pre-enthalpy and 14
post-enthalpy refreshes per step. The gap subtracts the corresponding
rank means. Some clocks overlap, and different ranks set the maxima.
Only the first row measures end-to-end savings. Each version ran one
three-step window, so small timing changes have limited resolution.

## Step 32003 from the same native checkpoint

| Version | Step (s) | Thermal maxima | Thermal mean | Gap | Flux incl. endpoint | Frozen PDF |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| P10i | 96.433 | 16.305 | 11.393 | 4.913 | 20.624 | 20.206 |
| T1 | 91.353 | 12.492 | 8.789 | 3.704 | 20.199 | 20.068 |
| T2 | 90.800 | 12.389 | 8.785 | 3.604 | 19.971 | 20.042 |

1. T1 keeps the seven NASA coefficients of each species together in
   each temperature branch. The mixture selects cached endpoint values
   or the interior evaluator once. The reference species, scalar order,
   final balance species, extended-precision sums, Newton stopping tests
   and polynomial evaluation order stay unchanged.
2. T2 also assembles the first correction rows during the same solve's
   preflight, using the carrier masses already computed there. Copies
   use contiguous interior lines. Inflow faces and pending components
   are visited in ascending bit order. The physical boundary relation,
   six local sweeps, wide halo, independent dense recheck and final
   audit remain in place. There is no reuse across solves.

Both screens matched P10i diagnostics byte for byte. Each used 16 outer
iterations, 406 pressure iterations and 688 PDF iterations. The maximum
PDF residual was 9.0447e-12. The flux timer changed by
0.229 s between T1 and T2, a small single-run difference.

## Rank imbalance

Each separate profile of step 32003 contains 27,547 world reductions.
Local intervals run from the preceding reduction return to the next
entry. They may include point-to-point progress. Mean and maximum
summarize the 128 accumulated rank times. Delay is the mean accumulated
gap to the last arrival. The last column correlates accumulated time with
fluid cells per rank. The six-sweep rows are subsets of the narrow row.

| Interval | Version | Calls | Mean (s) | Max (s) | Slowest rank | Delay (s) | Fluid r |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Pre-enthalpy | P10i | 16 | 5.883 | 8.925 | 50 | 3.043 | 0.984 |
| Pre-enthalpy | P10j | 16 | 4.519 | 6.284 | 42 | 1.816 | 0.982 |
| Post-enthalpy | P10i | 14 | 5.594 | 9.581 | 50 | 3.988 | 0.977 |
| Post-enthalpy | P10j | 14 | 4.302 | 6.031 | 42 | 1.742 | 0.978 |
| Correction kernel | P10i | 381 | 5.615 | 7.853 | 93 | 2.397 | 0.979 |
| Correction kernel | P10j | 381 | 5.539 | 7.700 | 61 | 2.333 | 0.982 |
| Before narrow halo | P10i | 257 | 2.038 | 3.171 | 41 | 1.698 | 0.441 |
| Before narrow halo | P10j | 257 | 1.997 | 3.106 | 42 | 1.654 | 0.454 |
| Of which, first six sweeps | P10i | 60 | 1.258 | 2.382 | 41 | 1.128 | 0.387 |
| Of which, first six sweeps | P10j | 60 | 1.238 | 2.330 | 41 | 1.094 | 0.410 |
| Of which, repeated six sweeps | P10i | 17 | 0.072 | 0.294 | 99 | 0.223 | -0.621 |
| Of which, repeated six sweeps | P10j | 17 | 0.071 | 0.285 | 99 | 0.225 | -0.617 |

Sampled native thermodynamics fell from 6.993 to 4.358 s per rank.
Rank 50 arrived last in 29 of the 30 baseline refreshes in this profile.
The independent uninstrumented clocks above are the basis for speed
comparisons. In P10j, ranks 61, 62, 93 and 94 recorded 337 of 381 last
arrivals for the outer correction operator. Rank 41 was last in 56 of 60
first local relaxation batches. Fluid count alone is a poor predictor
for these batches. The coefficient of variation of local thermal time
across ranks changed from 0.394 to 0.393. Absolute
time savings coexist with similar relative dispersion.

Moving assembly to preflight shifts time between intervals. The following
comparison covers all 72 correction calls. For each call the interval
begins at the preceding world reduction return and ends at the final
correction reduction return. Elapsed time includes local work, arrival
delay and collective time after all arrivals. The first three rows are
subsets of the outer interval. Broader production timers include
surrounding field and balance work.

| Interval | Calls | Local P10i | Local P10j | Delay P10i | Delay P10j | Elapsed P10i | Elapsed P10j |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Preflight | 64 | 0.329 | 0.512 | 0.266 | 0.284 | 0.596 | 0.800 |
| Copy to halo start | 64 | 0.461 | 0.458 | 0.093 | 0.085 | 0.558 | 0.544 |
| Through first row check | 64 | 2.298 | 2.318 | 0.912 | 0.927 | 3.452 | 3.421 |
| Outer | 64 | 9.570 | 9.638 | 5.079 | 5.056 | 15.434 | 15.360 |
| Endpoint | 4 | 0.642 | 0.647 | 0.483 | 0.469 | 1.178 | 1.161 |
| Audit | 4 | 0.119 | 0.120 | 0.051 | 0.065 | 0.199 | 0.200 |
| All | 72 | 10.331 | 10.405 | 5.614 | 5.590 | 16.811 | 16.721 |

Across these calls the mean arrival delay changed from 5.614 to
5.590 s. The difference between maximum and mean local work fell
from 3.072 to 2.905 s while mean local work
increased slightly. The same ranks still dominate the local sweeps.

## Continuous and native restart checks

The solver was rebuilt from the tested revision. The thermal property
test and two-rank ESF flux test passed. Both versions
imported step 32000 independently. The mass and energy reconstruction
offsets remained -1.704e-05 and 8.183e-06 relative to the source.
Conservation checks start at the reconstructed state. The step 32002
native manifests matched byte for byte.

| Step | P10i (s) | P10j (s) | Outer | Pressure iterations | PDF iterations | Original pressure Linf | Limit |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32001 | 95.318 | 91.065 | 16 | 406 | 741 | 1.238e-10 | 3.359e-10 |
| 32002 | 96.072 | 92.023 | 16 | 410 | 692 | 1.502e-10 | 3.359e-10 |
| 32003 | 95.450 | 91.664 | 16 | 406 | 688 | 2.971e-10 | 3.359e-10 |

All four advances passed on their first attempt with no capped PDF
solve. The peak terminal M, E and Y residuals were 6.873e-05,
1.222e-08 and 5.105e-15, below 1e-4. Peak directional CFL was
0.285864 against 0.3. Relative mass, total energy and individual
species or element defects peaked at 1.462e-15, 4.799e-10
and 3.172e-13. All 44 species and element balance rows
passed 1e-6. Both continuous and resumed diagnostics matched the
corresponding P10i files byte for byte.

The independent restart from P10j's own step 32002 checkpoint reproduced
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
