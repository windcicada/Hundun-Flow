# GTMC P9c development snapshot

P9c reduces repeated frozen PDF transport work when an inadmissible species
tuple changes the common face limiter. It uses the opt-in conservative
[P9b configuration](gtmc-p9b.md#reproduction). Default solver settings,
physical models and restart layout are unchanged.

## Retry algorithm

1. Restore the accepted tuple and freeze the original source terms.
   On consecutive first-sweep retries, the exchanged donor marks only
   advance. Apply the existing maximum with the upwind conductance to
   the common face workspace. Rebuild it after any second sweep and
   whenever the field changes.
2. Keep linear increments by realization, sweep and component. On rejection
   invalidate the guess for every offending independent species in that
   sweep on all ranks. An excessive independent sum invalidates all its
   species guesses. The cache lasts only for the current transport call.
3. For a small first-sweep update, use the changed marks and their face
   halos to select a radius-four Manhattan neighborhood. Enter this path
   when eight passes over 129 rows per flagged cell fit within the global
   Cartesian cell count. Run four forward and backward Gauss-Seidel pairs
   on local rows with a halo exchange before each pair. All ranks take
   part, including ranks with no selected rows.
4. Assemble every scalar equation and evaluate the true residual over
   the entire domain. Only a passing initial residual avoids Krylov
   iterations. Otherwise the preconditioned BiCGStab solve continues.
   Retain the original bound escalation, simplex test, conservation
   ledgers and independent terminal audit. The patch is a predictor.
   The final solution remains globally coupled.

The `esf_retry_work` record counts extensions of the common workspace,
guesses, iterations from those guesses, zero-iteration solves, patch
predictions and patch predictions that passed directly. These counters
complement the total frozen PDF solve count in `esf_transport_control`.

## Step 32003 screening

The baseline and both completed trials used the same native P9b generation
at step 32002. A first trial reused even inadmissible component guesses.
It stalled on two cells and was rejected by the original bound check
(10233). T2 invalidated offending guesses in both sweeps. P9c targets
the affected sweep and adds the local predictor. The three completed
runs encountered the same 15 sets of violation counts across the auxiliary
field and four physical fields.

| Build | Step (s) | Frozen PDF (s) | Calls | Krylov iterations | Operator applies | Direct patch passes | Relative energy defect |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| P9b | 182.80 | 28.09 | 195 | 968 | 2326 | 0 | 1.268e-07 |
| T2 | 181.65 | 24.75 | 195 | 783 | 1956 | 0 | 1.268e-07 |
| P9c | 178.60 | 23.82 | 195 | 692 | 1767 | 7 | 1.268e-07 |

The P9c candidate avoided Krylov iterations in 7 of 61
patch predictions. Frozen PDF time fell by 15.21% relative to P9b.
The scalar assemblies include 70 scheduled calls and 125 caused by retries.

## Continuous window and native recovery

Solver commit `af7143c942e55942762fae60d7fd466f1e4c3448`. Follow the [P9b commands](gtmc-p9b.md#reproduction)
with separate outputs for the physical import, three advances and native
resume. Preserve the step 32002 restart and its current pointer before
the last step publishes the next generation. The step 32000 import uses
method-history recovery. The independent step 32003 restart requires
compatible history from this build.

| Step | P9b (s) | P9c (s) | P9b PDF (s) | P9c PDF (s) | P9b iterations | P9c iterations | Direct / patches | P9c relative energy defect |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32001 | 182.29 | 178.56 | 29.35 | 24.49 | 1008 | 742 | 4/54 | 2.465e-07 |
| 32002 | 172.86 | 168.88 | 28.80 | 23.74 | 993 | 687 | 12/68 | 7.222e-07 |
| 32003 | 182.52 | 187.89 | 27.98 | 23.36 | 968 | 693 | 7/61 | 6.837e-07 |

Mean frozen PDF time went from 28.71 to 23.86 s per step
(16.88% less). The three advances used 2122 Krylov iterations
versus 2969 previously. Of 597 scalar assemblies, 23
passed directly after a local prediction. Mean step time went from
179.22 to 178.44 s (0.44% less).

The continuous trajectory took 26 outer iterations on step 32003
compared with 25 in P9b. At iteration 24 (one-based), the relative
energy defect was 1.733e-06, above the 1e-6 limit.
It reached 6.837e-07 at acceptance. That step took
5.37 s longer despite faster frozen transport. The small difference
in mean advance time over three steps does not establish a sustained
whole-solver speedup.

All 44 species and element balance rows passed across the three advances
and one independent resume. The largest relative mass, total energy
and individual balance defects were 1.137e-15, 7.222e-07
and 1.322e-14. The largest normalized frozen residual was
9.864e-12 with no iteration cap reached. Native recovery
reproduced all 1,022,312,648 checked values. The maximum field and mass flux
differences were zero. All four transport cache components matched exactly.
Diagnostic epochs differ. The common step has matching mass and energy
increments.

These measurements cover one short FP64 GTMC trajectory with 128 MPI
ranks, 5,453,233 fluid cells, four IEM fields, seven species, Cφ = 2 and
a fixed step of 9.918570412992266e-7 s. Step time is the slowest rank
from CFL selection through acceptance, excluding startup and output.
The single-step screen and continuous run use separate histories.
Wall time varies between runs. The data establish neither physical
validation nor a matched speed ratio against Fortran.
