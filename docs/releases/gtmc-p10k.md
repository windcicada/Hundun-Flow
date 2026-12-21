# GTMC P10k | Local relaxation in stochastic-field flux correction

The first six local sweeps of each participating outer correction were
the main target. On step 32003 the largest accumulated rank time fell
from **2.330 to 2.046 s**. Mean delay to the last arriving rank
fell from 1.094 to 0.936 s (14.42%).
Rank 41 still arrived last in 53 of the 60 batches.

[Solver revision](https://github.com/windcicada/Hundun-Flow/commit/788bcba94dca40b98734fbc23893af9640ae220e) · [P10j baseline](gtmc-p10j.md)

## Count the work before changing the solver

A separate counter build of P10j recorded the original sequence on all
128 ranks from the same native checkpoint. Diagnostics matched the
ordinary P10j run byte for byte. Counts sum all ranks, in millions,
except for the number of batches. Each batch has six alternating passes.

* Active counts component bits removed from local work queues, including revisits.
* Evaluations count requested receiver components after boundary and activity tests.
  Reads sum the number of incoming donors per evaluation, including held
  halo values. These are logical loads, independent of hardware caches.
* A reverse edge points back in the current scan order. Reverse evaluations
  include unchanged outputs. Reverse changes count bitwise modifications.
  Newly queued bits exclude those already waiting on that receiver.

| Interval | Batches | Active | Evaluations | Reads | Reverse evaluations | Reverse changes | Newly queued |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| First six | 60 | 1712.98 | 4862.41 | 15574.97 | 2353.49 | 334.32 | 265.74 |
| Repeated six | 17 | 57.03 | 153.33 | 481.06 | 67.38 | 29.49 | 24.99 |
| Endpoint | 28 | 60.86 | 168.58 | 535.70 | 79.58 | 19.67 | 15.86 |
| All | 105 | 1830.87 | 5184.32 | 16591.73 | 2500.46 | 383.48 | 306.59 |

Pearson correlations use the P10j counter totals and independent P10j
profile times on the same ranks. The dominant work shifts across batches.

| Interval | Fluid cells | Active | Reads | Reverse changes | Newly queued |
| --- | ---: | ---: | ---: | ---: | ---: |
| First six | 0.410 | 0.983 | 0.983 | 0.203 | 0.227 |
| Repeated six | -0.617 | 0.945 | 0.944 | 0.879 | 0.889 |
| Endpoint | -0.396 | 0.945 | 0.947 | 0.718 | 0.721 |

In the 60 first batches, 2,069,066,936 of 4,862,413,420
evaluations (42.55%) had identical
donor inputs since the previous check of the same component. The diagnostic
invalidated its tracking bit on every incoming value change and verified
that these repeated results never changed. This identifies opportunities
in the baseline. It does not measure hardware traffic saved.

## Step 32003 selection

| Version | Step (s) | Thermal maxima | Thermal mean | Thermal gap | Flux incl. endpoint | Frozen PDF |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| P10j | 90.839 | 12.374 | 8.804 | 3.570 | 20.161 | 19.991 |
| T1 | 90.998 | 12.444 | 8.748 | 3.696 | 20.029 | 20.126 |
| T2 | 90.768 | 12.434 | 8.792 | 3.642 | 19.564 | 20.079 |

T1 recorded only unchanged outputs and invalidated all neighbours after a
write. The correction time fell slightly while the step time rose.
T2, selected for P10k,
uses an optional byte per padded cell during the first batch of a solve.
Only actual downstream neighbours lose the affected bits. A changed result
can also be reused when the scale check with the newly stored value is
finite. Values are still written immediately, including signed zero changes.
No bit survives a new batch or halo exchange. Allocation failure retains
the full evaluation path. Three and four donor sums use fixed length
prefixes with the same face order and extended precision.

The two screens matched P10j diagnostics, iteration histories and flux
checks. Each used 16 outer, 406 pressure and 688 PDF iterations. Both
kept the wide halo and independent dense terminal residual. The two-rank
flux test includes a pair of converging donors where a later change must
propagate on the reverse pass.

## Rank measurements

Separate profiles contain 27,547 world reductions per version. Each
interval starts after the previous global row check and ends on entry
to the next narrow halo start check. It includes the corresponding
writeback. Rank totals determine the mean, peak, gap (peak minus mean)
and coefficient of variation. Delay sums the gaps to the last arrival
at each event and averages over ranks. Last counts the most frequent
last rank. Delay overlaps work and is not additive.

| Interval | Version | Mean (s) | Peak (s) | Gap (s) | Delay (s) | CV | Rank | Last |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| First six | P10j | 1.238 | 2.330 | 1.091 | 1.094 | 0.376 | 41 | 56 |
| First six | P10k | 1.111 | 2.046 | 0.934 | 0.936 | 0.364 | 41 | 53 |
| Repeated six | P10j | 0.071 | 0.285 | 0.214 | 0.225 | 0.826 | 99 | 14 |
| Repeated six | P10k | 0.072 | 0.288 | 0.215 | 0.216 | 0.813 | 99 | 15 |
| Endpoint | P10j | 0.075 | 0.221 | 0.146 | 0.190 | 0.568 | 99 | 15 |
| Endpoint | P10k | 0.075 | 0.222 | 0.148 | 0.179 | 0.576 | 99 | 12 |
| All | P10j | 1.384 | 2.584 | 1.200 | 1.508 | 0.370 | 41 | 60 |
| All | P10k | 1.258 | 2.304 | 1.045 | 1.331 | 0.369 | 41 | 57 |

The first batches account for most of the change. The repeated and
endpoint batches still have a pronounced tail. Equal fluid cell counts
would not equalize the number of active component updates.

## Three-step advance

One idle node, 128 MPI ranks bound to physical cores, Clang Release,
FP64, the same partition, 5,453,233 fluid cells, four physical IEM fields
(Cphi = 2) plus the auxiliary field and dt = 9.918570412992266e-7 s.
The advance timer uses the slowest rank from CFL evaluation through
acceptance. Startup, checkpoint I/O and all profiling runs are excluded.
Each version ran one three-step window. Small deltas may reflect timing
variation. Nested timers and maxima on different ranks cannot be added.

| Mean seconds per step | P10j | P10k | Reduction |
| --- | ---: | ---: | ---: |
| Step | 91.584 | 90.586 | 1.09% |
| Thermodynamics, sum of per-refresh maxima | 12.571 | 12.625 | -0.43% |
| Thermodynamics, mean rank time | 8.831 | 8.774 | 0.65% |
| Thermodynamics, max minus mean | 3.739 | 3.851 | -2.97% |
| Flux correction including endpoint | 20.224 | 19.884 | 1.68% |
| Outer correction | 17.726 | 17.331 | 2.23% |
| Endpoint and audit | 2.498 | 2.553 | -2.21% |
| Frozen PDF transport | 20.105 | 20.088 | 0.08% |
| PDF linear solves | 9.913 | 9.908 | 0.06% |
| Enthalpy update | 9.068 | 9.154 | -0.95% |
| Pressure linear solves | 4.480 | 4.457 | 0.53% |
| Chemistry | 3.230 | 3.214 | 0.50% |

## Continuous and native restart checks

The solver was rebuilt from the tested revision. The two-rank ESF
flux test passed. Both versions
imported step 32000 independently. The mass and energy reconstruction
offsets remained -1.704e-05 and 8.183e-06 relative to the source.
Conservation checks start at the reconstructed state. The step 32002
native manifests matched byte for byte.

| Step | P10j (s) | P10k (s) | Outer | Pressure iterations | PDF iterations | Original pressure Linf | Limit |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32001 | 91.065 | 90.500 | 16 | 406 | 741 | 1.238e-10 | 3.359e-10 |
| 32002 | 92.023 | 90.949 | 16 | 410 | 692 | 1.502e-10 | 3.359e-10 |
| 32003 | 91.664 | 90.310 | 16 | 406 | 688 | 2.971e-10 | 3.359e-10 |

All four advances passed on their first attempt with no capped PDF
solve. The peak terminal M, E and Y residuals were 6.873e-05,
1.222e-08 and 5.105e-15, below 1e-4. Peak directional CFL was
0.285864 against 0.3. Relative mass, total energy and individual
species or element defects peaked at 1.462e-15, 4.799e-10
and 3.172e-13. All 44 species and element balance rows
passed 1e-6. Both continuous and resumed diagnostics matched the
corresponding P10j files byte for byte.

The independent restart from P10k's own step 32002 checkpoint reproduced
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
