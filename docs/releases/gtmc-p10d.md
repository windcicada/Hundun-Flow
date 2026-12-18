# GTMC P10d development snapshot

The tested solver commit is `60f9f3224dadfa0290bd996b6d35f40efa69de62`. The following
commit adds this report. P10d keeps the P10c coupling schedule and removes
repeated work inside pressure and frozen probability density function
(PDF) transport solves.

## Reproduction and timing

Use the [P10b runtime configuration](gtmc-p10b.md#reproduction) and
[P10c coupling order](gtmc-p10c.md#algorithm). No new switch is needed.
The runs used the same single node, Release build, FP64, 128 MPI ranks
bound to cores, 5,453,233 fluid cells, seven species, four physical IEM
fields plus one auxiliary field, Cφ = 2 and a fixed 9.918570412992266e-7 s
time step. The primary time is maximum rank advance from CFL evaluation
through acceptance. Startup and checkpoint I/O are excluded.

## Measured bottlenecks

On the original P10c step 32003, pressure matrix assembly took 0.762 s
and setup 0.086 s. The 5.741 s solve included 2.342 s in operator
applications with halo exchange and 1.729 s in DILU applications.
Frozen PDF assembly, row closure, factor preparation and solve took
5.274, 3.990, 0.862 and 12.785 s. The maximum rank count was 199 DILU
factor reuses in 201 PDF solves. Repeated row
closure and communication were better targets than another factor cache.

Separate PMPI traces measured 128-rank Allreduces inside BiCGStab.
The two traces used the same P10c step 32002 checkpoint and reproduced
the original step diagnostics byte for byte. Each rank's residence is
split at the last entry on the shared monotonic clock. The second interval
can include progress of outstanding halo traffic. The two halo groups
below are subsets. These times overlap the solve timers.

| Call path | Build | Calls | Mean residence s | Before last entry s | After last entry s |
| --- | --- | ---: | ---: | ---: | ---: |
| pressure | P10c | 6362 | 1.435 | 0.806 | 0.629 |
| pressure | D2 | 4626 | 1.378 | 0.842 | 0.536 |
| pressure halo | P10c | 3376 | 0.658 | 0.075 | 0.583 |
| pressure halo | D2 | 1656 | 0.608 | 0.117 | 0.490 |
| PDF | P10c | 13707 | 3.592 | 2.215 | 1.377 |
| PDF | D2 | 9831 | 3.282 | 2.155 | 1.126 |
| PDF halo | P10c | 7092 | 1.495 | 0.233 | 1.263 |
| PDF halo | D2 | 3326 | 1.329 | 0.317 | 1.012 |

The two solver paths together changed from 5.027 to
4.660 s of mean Allreduce residence. Arrival skew
still accounts for 2.997 s. Fewer collectives did
not remove the local load imbalance. Separate 9.797 ms timer samples
estimate DILU application time per rank at 1.56 / 1.55 s for
pressure and 2.87 / 2.92 s for PDF (P10c / D2). These estimates
are distinct from maximum-rank phase clocks. Neither trace enters the
advance time comparison.

## Changes

- D1 applies the existing checked, prepared halo schedule to strict
  pressure corrections and frozen PDF BiCGStab solves, including local
  retry predictions. Both MPI start and completion still require agreement.
  The pressure audit uses the ordinary exchange after the solve.
  Packed pressure DILU writes one-shot factors in forward dependency order.
- Each frozen sweep owns its matrix storage. Interior row coefficients
  survive only a face basis hit and exact equality of all active source
  diagonals on the rank. A mismatch triggers full closure. Rebuild the
  outer layer and right hand sides, subtract frozen divergence once,
  retain immersed boundary constraints and keep heat flux corrections.
  Species with common face diffusion finish their residual during assembly.
- D2 also reuses the stencil index within one PDF transport call after
  exact DILU matches. A diagonal solve invalidates that association.
  For a homogeneous correction with an explicit zero start, initialize
  the residual from the RHS and its checked norm. The choice participates
  in the collective contract. Ordinary solves, retry increments and
  patch predictions still evaluate the initial matrix product. All
  terminal true residuals and the independent balance checks remain.

## Step 32003 from one native checkpoint

| Build | Advance s | Pressure solve s | Pressure products | PDF transport s | PDF products |
| --- | ---: | ---: | ---: | ---: | ---: |
| P10c | 120.408 | 5.741 | 844 | 25.487 | 1773 |
| D1 | 118.286 | 5.717 | 844 | 24.232 | 1773 |
| D2 | 119.316 | 5.648 | 828 | 23.774 | 1663 |

The two candidates and P10c each required 16 outer sweeps, 406 pressure
iterations and 688 frozen PDF iterations. The 91 retry guesses included 66
patch predictions. D2 removed 16 pressure and 110 PDF products. Rank zero
reported 170 interior matches including retried sweeps. The individual
pressure residuals and the diagnostic file matched P10c exactly.
D1 had the shortest single advance. D2 was selected for its lower times in
both target modules and the verified reduction in matrix products.

## Independent continuous window

Both versions imported the same step 32000 state and built their own
histories. The imported state manifest matched exactly. The existing
import reconstruction changed reference mass by -1.704e-05
and energy by 8.183e-06 in relative terms
in both versions. Those are initialization offsets. Conservation below
is measured from the imported state.

| Step | P10c s | P10d s | Outer | Pressure iters | PDF iters | Pressure Linf | Limit |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32001 | 118.654 | 117.537 | 16 | 406 | 741 | 1.238e-10 | 3.359e-10 |
| 32002 | 119.364 | 117.760 | 16 | 410 | 692 | 1.502e-10 | 3.359e-10 |
| 32003 | 118.766 | 117.398 | 16 | 406 | 688 | 2.971e-10 | 3.359e-10 |

Mean advance changed from 118.93 to 117.56 s per step (1.15% saved).
The maximum rank for one stage can differ from that for another.
Pressure entries sum the rank maxima for each solve. PDF entries
use maxima of per-rank stage accumulations. Operator and DILU times
are within the pressure solve. The PDF total includes work outside
the four PDF stages. Positive savings denote lower time.

| Mean seconds per step | P10c | P10d | Time saved |
| --- | ---: | ---: | ---: |
| Pressure assembly | 0.7755 | 0.7540 | +2.78% |
| Pressure setup | 0.0865 | 0.0687 | +20.62% |
| Pressure solve | 5.7219 | 5.6232 | +1.72% |
| Operator with halo | 2.3650 | 2.2740 | +3.85% |
| DILU application | 1.7267 | 1.7302 | -0.20% |
| Pressure audit | 0.1747 | 0.1727 | +1.14% |
| PDF assembly | 5.2837 | 5.1413 | +2.69% |
| PDF row closure | 4.0369 | 3.1148 | +22.84% |
| PDF factor check and setup | 0.8664 | 0.8232 | +4.99% |
| PDF solve | 12.8377 | 12.3185 | +4.04% |
| Frozen PDF transport | 25.4662 | 23.8694 | +6.27% |

## Numerical checks

All three continuous steps and the native resume had one accepted
attempt. The largest terminal M, E and Y residuals were 6.873e-05,
1.222e-08 and 5.105e-15 against 1e-4. Peak directional CFL was
0.285864 against 0.3. Peak relative mass, total energy and individual
species or element defects were 1.462e-15, 4.799e-10 and
3.172e-13. All 44 species and element rows passed 1e-6.
No PDF solve reached the iteration cap. The P10d diagnostic files matched
P10c byte for byte in both the continuous and resumed runs.

The P10d step 32002 native checkpoint reproduced step 32003 with exact
metadata and zero maximum differences in 1,022,312,648 values, including
the four transport caches, and in face mass fluxes. Both original
limits remain 1e-11. Continuous and resumed inventory diagnostics
accumulate from steps 32000 and 32002. Direct subtraction over their
common step differs by 5.294e-23 kg and 1.388e-17 J, each one
extended-precision inventory spacing. Independent BDF1 replay reproduces
the four stored cumulative values exactly.

This short development window supports the work counts and observed
timings for GTMC. It provides no matched Fortran speed ratio, long-run
estimate, physical validation or 624CF result.
