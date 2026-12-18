# GTMC P10a and P10b development snapshot

This prerelease combines two changes to the opt-in GTMC workflow.
The solver commit is `c8c33fc1af52bd2679335a66b257d351545bfcc4`.
The next commit adds only this record.

## Reproduction

Use the [P9b switches](gtmc-p9b.md#reproduction) with the
[P9c frozen transport path](gtmc-p9c.md). P10a uses the existing
`HF_P5_THERMO=1` and `HF_P9_LOCAL=1` configuration for the statistical
ideal-gas ESF path. For P10b set the following at launch for every rank
of the importer, solver and native comparator.

```sh
export HF_P10_CUTS='-:0,50,100,138,172,206,243,282,325:-'
```

The three axes are separated by colons. A dash requests ordinary splitting.
An explicit axis uses strictly increasing global face indices including
both endpoints. Set the option before process startup. Unset it for the
original Cartesian decomposition. The cuts constrain the process grid.
They enter memory planning, patch construction and inverse ownership for
IBM, projection and parcel routing. All ranks check the layout before halo
construction. The physical geometry, method history and checkpoint format
remain unchanged.

The original 4 × 8 × 4 topology has 458,121 internal cut faces.
Keeping x and z fixed, we selected y cuts using dynamic programming under a
75,075-cell limit per patch. The cost penalizes high estimated thermal
work, peak fluid and total cell counts, and variance in fluid counts.
Each original patch's measured thermal cost was distributed uniformly
over its fluid cells for this estimate. The new checkpoint confirms
11,790–60,630 fluid cells per rank, compared with 8,799–60,762 before.
The population coefficient of variation falls from 43.81% to 36.01%.
The largest rectangular allocation rises from 60,762 to
74,100 cells. This tradeoff matters for full-grid loops.

## Step 32003 from the same native checkpoint

FP64, 128 MPI ranks, 5,453,233 fluid cells, four IEM fields, seven
species, Cφ = 2, fixed step 9.918570412992266e-7 s. Each screen reads
the same P9c step 32002 state. Advance time uses the slowest rank from
CFL selection through acceptance and excludes startup and output.
The third row adds the cuts. The last row includes the per-outer PH
diagnostics in the published solver. Phase clocks can overlap.

| Version | Advance s | Outer | Pressure iters | PDF iters | Frozen PDF s | Enthalpy s | Linear reductions s | Relative energy defect |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| P9c | 187.38 | 26 | 602 | 693 | 23.73 | 36.67 | 108.01 | 6.837e-07 |
| P10a | 181.68 | 26 | 602 | 693 | 23.54 | 32.61 | 103.42 | 6.837e-07 |
| P10a + P10b | 171.37 | 26 | 600 | 667 | 24.86 | 27.86 | 83.58 | 6.829e-07 |
| gtmc-p10b | 170.63 | 26 | 600 | 667 | 24.55 | 27.74 | 83.00 | 6.829e-07 |

Cantera retains the original PH solve. Its temperature seeds the
independent native inversion on eligible fresh queries. Both endpoint
states follow the Newton bracket to avoid recomputing adjacent endpoints.
A failed or discrepant seeded solve takes the original unseeded path.
All existing provider and native checks remain in force. No seed crosses a
cell or step boundary. The P10a diagnostic record matches P9c byte for byte.
Changing the partition can change reduction order and local preconditioners.

For the release screen, ordinary outer iterations recorded 1,325,119,979
seeded calls, 1.975 native iterations per call,
0 fallbacks and a maximum final temperature discrepancy of
2.219e-09 K between the two implementations. The sums of
pre- and post-enthalpy local loop maxima and means are 50.01 and
31.38 s. Their difference measures work imbalance. It is
not a direct network timer. These counters exclude the terminal audits.

## Continuous verification

The following runs start separately from the step 32000 transfer. Each
uses its own native trajectory. An independent readback compared 450,630,403
imported cell and face values in common spatial order. All bits matched.
A positive percentage denotes less time.

| Step | P9c s | P10b s | Time saved | P9c outer | P10b outer | P10b pressure iters | Relative energy defect |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32001 | 178.56 | 164.20 | +8.04% | 25 | 25 | 582 | 2.461e-07 |
| 32002 | 168.88 | 156.22 | +7.49% | 23 | 23 | 545 | 7.202e-07 |
| 32003 | 187.89 | 177.52 | +5.52% | 26 | 27 | 616 | 7.573e-07 |

The last continuous step required 27 outer iterations compared
with 26 in P9c. Its first terminal audit at iteration
24 gave 1.745e-06 for the relative
energy defect, above the unchanged 1e-6 limit. The independently resumed
trajectory must reproduce the continuous state on the new partition.

Mean advance time changed from 178.44 to 165.98 s
(+6.98% time saved). Mean frozen PDF time increased from
23.86 to 25.45 s.
The largest relative mass, total energy and
individual balance defects including the independent resume were
4.386e-16, 7.573e-07 and 2.845e-13.
All 44 species and element rows passed. Maximum normalized frozen
transport residual was 9.792e-12 with no cap reached.

The continuous run and native resume on the new partition matched
exactly at step 32003 across 1,022,312,648 checked values, face mass
fluxes and all four transport caches. All instantaneous balance diagnostics
match exactly. The diagnostic epochs start at steps 32000 and 32002.
Subtracting cumulative defects gives identical energy increments but a
5.294e-23 kg mass difference. This is one representable spacing of the
extended-precision inventory. Independent rational replay of the BDF1
inventory recurrence with rounding after each operation reproduces both
stored mass defects exactly. The original native comparator and all
conservation tolerances are unchanged. This test covers a
short GTMC window. It does not establish physical validation, spray
performance, sustained speedup or a matched Fortran speed ratio.
