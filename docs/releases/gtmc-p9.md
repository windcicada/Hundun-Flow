# GTMC P9 development snapshot

This opt-in profile reduces the cost of returning the pressure-corrected
mass flux to the stochastic fields. It also reduces the number of
thermodynamic queries during pressure recovery. The pressure projection,
global nonlinear predictor, terminal equations and acceptance tolerances
are those of [P8d](gtmc-p8d.md).

## Reproduction

Build the v0.4 reacting configuration with Cantera. Rebuild providers and
callers together because the optional pressure query extends the C++
provider interface. Set the [P6 switches](gtmc-p6.md) and the following
variables on every rank before importing the physical transfer.

```sh
export HF_P8_PDF_START_STEP=32000 HF_P8_MATCH=1 HF_P8_DONOR=1 HF_P8_PROJECTION=1
export HF_P9_LOCAL=1
mpiexec -np 128 --bind-to core v04_pdf_import CASE TRANSFER SEED --rebuild-patch-flux
mpiexec -np 128 --bind-to core hundun run CASE --restart SEED --restart-method-recovery \
  --output FULL --steps 3 --monitor-interval 1 --diagnostics-interval 1 \
  --restart-interval 1 --output-interval 32003
```

Use fresh directories. For an accepted native checkpoint keep the same
environment, omit `--restart-method-recovery` and use a fresh output
directory. Follow the [retention procedure](gtmc-p8.md) to keep both
intermediate generations. The profile has distinct plan and method
identities. Re-import when changing profiles. Unset `HF_P9_LOCAL` for
the previous method. A value of zero is invalid.

This path requires implicit CN/BE stochastic transport with the restart
carrier, a usable line stencil, at most eight components per statistical
field and at most 64 cells in the local x direction. It excludes spray
and TCR. With a PDF start step it requires the full P8d profile. The
separate carrier-only identity is reserved for tests without a PDF start
step. This timing study covers the four-field full projection case.

## Algorithm and checks

- After three ordinary sweeps, each continuing global update can perform
  six local passes in alternating directions. Each changed donor schedules
  its downstream components. MPI donors use the last received trace during
  those passes. A row with a physical inflow waits for full boundary
  closure. Local proposals cannot declare convergence.
- Every sparse convergence indication still triggers a dense pass. The
  solver restores the full halo, checks the traces and re-evaluates every
  equation. The remap limit remains 32 double-precision epsilons. Missing
  scratch on a single rank rejects the plan collectively.
- The first density inversion needs only the pressure derivative of the
  auxiliary field. The final pressure query evaluates all physical fields.
  For unchanged composition, enthalpy, revision and gas identity, the
  ideal-gas NASA7 provider can refresh pressure and density from the
  previous temperature. The ordinary query remains the fallback. No
  chemical rate or transport coefficient is reused by this operation.

## Verification on the archived GTMC input

The solver commit is `6d776ae5b177dfd012002d0458e84abf2c70886d`. The input has 5,453,233 fluid cells,
four physical stochastic fields, seven species and IEM with Cφ = 2.
Runs used 128 MPI ranks bound to physical cores and FP64 fields.
Both profiles advanced with the same fixed step of 9.918570412992266e-7 s.
Time covers CFL selection through all attempts on the slowest rank.
Initialization, checkpoint I/O and visualization have separate clocks.

| Step | Outer iterations | Pressure iterations | Directional CFL | P8d (s) | P9 (s) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 32001 | 25 | 586 | 0.2858641 | 274.81 | 200.73 |
| 32002 | 31 | 679 | 0.2841617 | 334.27 | 241.57 |
| 32003 | 35 | 748 | 0.2798811 | 360.43 | 262.82 |

The mean advance time over this three-step window fell from 323.17
to 235.04 s (27.27% less). Both profiles used 91 outer iterations
and 2,013 pressure iterations. The clock for flux return including
endpoint checks fell from 122.97 to 59.73 s per step.
Enthalpy and EOS updates fell from 58.86 to 46.30 s.
Frozen PDF transport took 28.46 s. These phase counters
overlap the outer loop and should not be added to the step time.

The remaining cost is concentrated in the coupled iteration. The outer
loop averaged 184.39 s per step, including a full flux return on
each pass. The first endpoint energy defects in steps 32002 and 32003
exceeded 1e-6. Reaching accepted states took 8 and 11 additional passes.
The frozen transport stage also repeated solves to enforce bounds.
Of 597 scalar solves, 387 came from attempts repeated before acceptance.

- Each of three advances and two separate native resumes took one attempt.
  The largest relative species or element defect among 55 checks was
  1.164e-14. Peak relative total mass and energy defects were
  1.018e-15 and 6.380e-07, both below 1e-6.
- Each native resume reproduced 1,022,312,648 compared values with zero
  field and flux differences. This includes the transport cache.
- Verification focuses on numerical closure, native recovery and timing.
  The short window gives no long-run speed guarantee. The full regression
  suite and repeated alternating timings were omitted for this snapshot.

The two archived Fortran runs differ in precision, work and terminal
evidence. This study establishes an internal performance comparison.
The full-program speed ratio against Fortran, long-time statistics and
physical equivalence remain open. The reference sources, private restart
data and large numerical arrays are excluded from this release.
