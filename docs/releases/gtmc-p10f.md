# GTMC P10f | Pressure-loop thermodynamics

The selected build took **102.199 s per step** across steps 32001–32003,
down from 116.629 s in [P10e](gtmc-p10e.md) (12.37% less time).
The main change was in the two thermodynamic refreshes around the
enthalpy update. Their summed per-phase maxima fell from 29.775 to
15.954 s per step. Outer, pressure and frozen PDF iteration counts
were unchanged.

This development prerelease uses solver commit [`c95acfb02fda`](https://github.com/windcicada/Hundun-Flow/commit/c95acfb02fda5475da1d6434c0d0f03cc99011ae).
The tag adds this report. The comparison uses one node, 128 MPI ranks
bound to physical cores, Clang Release, FP64 and the P10e partition.
GTMC has 5,453,233 fluid cells, seven species, four physical IEM fields
(Cφ = 2) and a separate auxiliary pressure field. The step size is
9.918570412992266e-7 s. Timing covers maximum-rank advance from CFL
evaluation through acceptance, excluding startup and checkpoint writes.

## Why the slow rank changed

The baseline at step 32003 had 16 pre-update and 14 post-update
refreshes. Rank 46 arrived last 29 times. Ranks 46 and 19 each owned
49,096 fluid cells. Samples on rank 46 fell more frequently in the
Cantera NASA polynomial and pressure–enthalpy (PH) routines. Across
all ranks, per-fluid-cell elapsed time in these intervals correlated
with per-cell time attributed to Cantera (0.992)
more strongly than with native thermodynamics (0.075).

| Version | Rank | Local interval (s) | Cantera estimate (s) | Native estimate (s) | Last of 128 |
| --- | ---: | ---: | ---: | ---: | ---: |
| P10e | 46 | 29.600 | 16.714 | 6.231 | 29 |
| P10e | 19 | 18.440 | 6.486 | 6.339 | 0 |
| P10f | 46 | 14.730 | 3.155 | 7.828 | 0 |
| P10f | 19 | 12.605 | 1.117 | 8.200 | 0 |

A separate instrumented run recorded entry and return times for
27,547 world reductions per rank. The table uses the 30 intervals
from the previous return to each thermal reduction entry. Flat
program-counter samples approximately every 9.8 ms estimate time
in Cantera (including its backend) and the native thermodynamics
plan. Samples do not measure function call counts.

Mean accumulated delay to the last rank at these sites fell from
11.097 to 6.682 s. In P10f, rank 114 was last in 15 of
16 pre-update refreshes and rank 41 in all 14 post-update refreshes.
The two sites still account for 3.975 and 2.708 s of delay,
respectively. Arrival delay overlaps phase time. Profiling runs are
excluded from the performance comparison.

## What changed

* Intermediate pressure updates read the EOS of the ensemble mean
  and the auxiliary pressure state. They do not consume the statistical
  density of the physical fields. For matching ideal-gas NASA7 models
  on the existing optimized path, a fresh physical-field trial checks
  each shifted composition and enthalpy with the native inverse EOS.
  Its initial temperature comes from the same cell's auxiliary state.
  Failed native trials fall back to the full provider path.
* Trial densities serve only the moments preflight. They cannot fill
  gas-provider cache slots. The physical mean still uses the individual
  shifted tuples in their original summation order. Auxiliary pressure,
  endpoint refreshes, terminal checks, publication and snapshots retain
  the full closure. Compatibility is checked from model definitions.
  Intermediate trial acceptance near a model limit can depend on whether
  both implementations would have converged there.
* Each native PH inversion selects the reference species and evaluates
  the mixture gas constant once at fixed composition. Existing bounds,
  heat capacity checks and adjacent-temperature tests remain in place.
  The backend reuses its converged enthalpy. Validated ensemble moments
  are staged once for product-sized tuples before writing the outputs.

## Same-checkpoint screen

All rows started at the same native step 32002 manifest. T1 explored
the wider trial path, including endpoint refreshes. Only T2 restricted
it to intermediate updates and included the remaining optimizations.
The two changes were measured together. The selected code and T2
source hashes match.

| Build | Step 32003 (s) | Refresh maxima (s) | Refresh means (s) | Native trial densities | Provider-seeded native solves |
| --- | ---: | ---: | ---: | ---: | ---: |
| P10e | 116.936 | 29.792 | 18.540 | 0 | 779,782,947 |
| T1 | 106.148 | 19.349 | 12.758 | 632,537,691 | 147,260,508 |
| P10f (T2) | 104.745 | 18.226 | 11.422 | 632,537,691 | 147,260,508 |

The screen saved 10.43% against P10e. The 16 outer iterations,
406 pressure iterations, 201 frozen PDF solves and 688 PDF iterations
matched. Full diagnostic records were byte-identical. The counts above
cover ordinary outer iterations and distinguish two fresh-query paths.
They exclude terminal checks and chemistry.

## Independent continuous and restart checks

The solver was rebuilt from the tested source commit. The
thermodynamic inversion and dual-state moments unit checks passed.
Importing the same step 32000 source reproduced the previous relative
reconstruction offsets of -1.704e-05 in mass and 8.183e-06 in energy.
Step balances start from the reconstructed state. Each version generated
its own history, with identical step 32002 native manifests.

| Step | P10e (s) | P10f (s) | Outer | Pressure iterations | PDF iterations | Original pressure Linf | Limit |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32001 | 116.319 | 101.863 | 16 | 406 | 741 | 1.238e-10 | 3.359e-10 |
| 32002 | 117.078 | 102.526 | 16 | 410 | 692 | 1.502e-10 | 3.359e-10 |
| 32003 | 116.491 | 102.207 | 16 | 406 | 688 | 2.971e-10 | 3.359e-10 |

| Mean seconds per step | P10e | P10f | Time saved |
| --- | ---: | ---: | ---: |
| Step | 116.629 | 102.199 | +12.37% |
| Thermal refresh, sum of maxima | 29.775 | 15.954 | +46.42% |
| Thermal refresh, sum of means | 18.571 | 11.373 | +38.76% |
| Thermal max minus mean | 11.204 | 4.581 | +59.12% |
| ESF remap and endpoint | 23.661 | 23.412 | +1.05% |
| Frozen PDF transport | 22.822 | 22.843 | -0.09% |
| Pressure linear solve | 5.101 | 5.075 | +0.51% |
| Chemistry | 3.315 | 3.235 | +2.41% |

Phase timings can overlap and their maxima may come from different
ranks. The thermal rows sum the maximum or mean of each ordinary
refresh in a step. The timings exclude the separate profiling pass.

All four advances passed on the first attempt, with no capped PDF
solve. The peak terminal M, E and Y residuals were 6.873e-05,
1.222e-08 and 5.105e-15, below 1e-4. Peak directional CFL
was 0.285864 against 0.3. Peak relative mass, total energy and
individual species or element defects were 1.462e-15, 4.799e-10
and 3.172e-13. All 44 species and element rows passed 1e-6.
Pressure iteration counts, pressure residuals and peak frozen PDF
residuals matched P10e,
as did continuous and resumed diagnostic files byte for byte.

The native 32002 restart reproduced the continuous 32003 state across
1,022,312,648 compared values with exact metadata. Maximum field and
mass-flux differences were zero against 1e-11 limits. All four transport
caches also matched exactly. Cumulative budgets start at 32000 and
32002. Subtraction over their common step left 5.294e-23 kg
and 1.388e-17 J, each one extended-precision inventory spacing.
Independent BDF1 replay reproduced all four cumulative values exactly.

The measurements cover a short GTMC window. Long-run throughput,
physical accuracy, 624CF performance and a matched Fortran speed ratio
remain open.
