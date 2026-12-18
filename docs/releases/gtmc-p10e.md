# GTMC P10e development snapshot

The tested solver commit is `f58c2fd4480ceba06890770313e08a20f9d6c531`. The next commit
adds this report. This development run keeps the [P10d solver settings](gtmc-p10d.md#reproduction-and-timing),
including the same Cartesian cuts, 128 MPI ranks on one node, FP64,
5,453,233 fluid cells, four physical IEM fields plus one auxiliary field,
seven species, Cφ = 2 and a 9.918570412992266e-7 s step. No new switch is required.

## What limited step 32003

The first two Y bands contain about 72,197 cells per rank, of which
27.7% are fluid. All rows used to stream two 32-byte
factor records per DILU application. The time between collectives around
these sweeps correlated strongly with local total cells
(r = 0.957 across ranks). The first two bands were
last to arrive in 2057 of 2,188 observations.
Other expensive phases lagged on different ranks, so the experiment kept
the decomposition fixed and changed the work performed inside each rank.

## Two changes

1. **T1, triangular sweeps.** When more than one eighth of local rows have
   diagonal exactly one and six zero neighbours, the pressure and frozen
   PDF preconditioners traverse the existing stencil runs in each direction.
   The forward sweep copies these entries and the backward sweep keeps them.
   Both propagate the adjacent value across each run, including one-sided
   couplings. Other rows keep the original order of operations. Each
   preparation clears the borrowed index, even on a factor cache hit.
   The cutoff selects a traversal, with no change to numerical tolerances.
2. **T2, matrix products.** Stream seven doubles for each non-identity
   row. Exclude the RHS and skip storage for identity rows in this stream.
   Preserve all assembled rows for exact factor matching, prediction and
   residual checks. The PDF path reuses the stream only within the same
   transport call after an exact coefficient match. Pressure rebuilds
   it at each assembly. The optional buffer reserves 56 bytes per local
   cell, about 401.0 MiB across the node. It is charged to
   the workspace budget. The original matrix remains available as a fallback.

## Same checkpoint comparison

Step 32003 starts at the P10d native checkpoint for step 32002.
All runs used 16 outer sweeps, 406 pressure iterations, 688 PDF iterations,
828 pressure products and 1,663 PDF products. All recorded per-solve
pressure residuals and the end-of-step diagnostic file matched P10d.
Times are seconds. DILU and matrix products with halo exchange are
parts of the pressure solve. The PDF solve is part of PDF transport.

| Build | Advance | Pressure setup | DILU | Matrix product | Pressure solve | PDF solve | PDF transport |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| P10d | 118.229 | 0.067 | 1.734 | 2.253 | 5.659 | 12.470 | 24.090 |
| T1 | 116.510 | 0.067 | 1.439 | 2.240 | 5.314 | 11.594 | 23.265 |
| T2 | 116.233 | 0.113 | 1.446 | 2.068 | 5.076 | 11.256 | 22.873 |

The compact stream increased pressure setup cost. The savings within
the solve covered that cost, and the PDF solve also improved. T2 was
selected for the continuous run. Single-step differences can include
timing variability.

## Load distribution

Separate PMPI observations of the same step used matching source
overlays before the release metadata rebuild. Both reproduced the
untraced diagnostics. The following intervals use successive global
reductions on the same node. The DILU intervals include nearby vector
work and the matrix intervals include dot products. Each path has 2,188
observations across pressure and PDF solves. The last-entry count is for
the first two Y bands. The next columns are the average and maximum of
rank-local interval sums and the mean time spent inside the subsequent
reduction before the last rank entered. These measurements overlap
solver clocks and are excluded from the advance timings.

| Interval | Build | Last entries | Mean s | Max rank s | Arrival wait s |
| --- | --- | ---: | ---: | ---: | ---: |
| DILU interval | P10d | 2057 | 4.974 | 5.599 | 0.950 |
| DILU interval | P10e | 1501 | 4.233 | 4.786 | 0.774 |
| Product and dot | P10d | 1788 | 4.365 | 4.914 | 0.805 |
| Product and dot | P10e | 27 | 3.842 | 4.339 | 0.710 |

The new matrix-product tail is concentrated in ranks 94 and 93
(907 and 738 last entries). These two ranks contain over 60,000 fluid
cells each. The pressure and PDF Krylov reductions are unchanged in
count. Their combined mean residence changed from 4.660
to 4.333 s. Timer samples at about 9.8 ms estimate
4.47 to 3.75 s of mean
DILU work and 4.15 to 3.56 s of mean
stencil work per rank. No hardware bandwidth counter was used.

## Continuous validation

P10d and P10e started from the same imported state at step 32000.
Relative offsets in mass (-1.704e-05) and energy
(8.183e-06) during reconstruction were unchanged.
The step balance checks begin at the imported state. Both versions
generated independent histories. The native manifest at 32002 also matched.

| Step | P10d s | P10e s | Outer | Pressure iterations | PDF iterations | Pressure Linf | Limit |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32001 | 117.537 | 116.319 | 16 | 406 | 741 | 1.238e-10 | 3.359e-10 |
| 32002 | 117.760 | 117.078 | 16 | 410 | 692 | 1.502e-10 | 3.359e-10 |
| 32003 | 117.398 | 116.491 | 16 | 406 | 688 | 2.971e-10 | 3.359e-10 |

Mean maximum-rank advance from CFL evaluation through acceptance
changed from 117.565 to 116.629 s per step (0.80% saved). This excludes startup and checkpoint I/O.
Pressure timings sum per-solve rank maxima. PDF timings take maxima
of accumulated rank times. Subphases overlap their parent phase and
the maximum rank can differ between timers. Positive savings indicate
lower time.

| Mean seconds per step | P10d | P10e | Time saved |
| --- | ---: | ---: | ---: |
| Pressure assembly | 0.7540 | 0.7642 | -1.35% |
| Pressure setup | 0.0687 | 0.1115 | -62.33% |
| Pressure solve | 5.6232 | 5.1009 | +9.29% |
| Operator with halo | 2.2740 | 2.0874 | +8.21% |
| DILU application | 1.7302 | 1.4517 | +16.10% |
| Pressure audit | 0.1727 | 0.1766 | -2.21% |
| PDF assembly | 5.1413 | 5.1004 | +0.80% |
| PDF row closure | 3.1148 | 3.0613 | +1.72% |
| PDF factor check and setup | 0.8232 | 0.8274 | -0.51% |
| PDF solve | 12.3185 | 11.3082 | +8.20% |
| Frozen PDF transport | 23.8694 | 22.8224 | +4.39% |

All three advances and the independent native resume passed on the first
attempt with no capped PDF solves. Peak terminal M, E and Y residuals
were 6.873e-05, 1.222e-08 and 5.105e-15, all below 1e-4.
Peak directional CFL was 0.285864 against 0.3. Peak relative
mass, total energy and individual species or element defects were
1.462e-15, 4.799e-10 and 3.172e-13.
All 44 species and element balance rows passed 1e-6. Continuous and
resumed diagnostic files matched their P10d counterparts byte for byte.

Restarting P10e from its own step 32002 checkpoint reproduced step
32003 with exact metadata, zero maximum field and mass flux differences,
and zero differences in all four transport caches. The strict comparator
covered 1,022,312,648 values. Both limits remain 1e-11. Instantaneous
diagnostics matched. The cumulative budgets have different start steps
(32000 and 32002). Subtracting them over the common interval leaves
5.294e-23 kg and 1.388e-17 J, each one extended-precision inventory
spacing. Independent BDF1 replay reproduced all four stored cumulative
values exactly.

This short GTMC window does not establish long-run throughput, 624CF
performance, physical validation or a matched Fortran speed ratio.
