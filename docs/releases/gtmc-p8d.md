# GTMC P8d development snapshot

This profile matches the full-step pressure-gradient response of the
archived GTMC method on a frozen predictor. It also adds a safeguarded
outer iteration for the coupled pressure, energy and random-field
update. The default pressure projection stays at the midpoint.

## Running the profile

Use the [P8c settings](gtmc-p8c.md), including all the [P6
switches](gtmc-p6.md), on every rank. Keep the additional switch set
from import through recovery and all native continuations.

```sh
export HF_P8_PDF_START_STEP=32000
export HF_P8_MATCH=1
export HF_P8_DONOR=1
export HF_P8_PROJECTION=1
mpiexec -np 128 --bind-to core v04_pdf_import CASE TRANSFER SEED --rebuild-patch-flux
mpiexec -np 128 --bind-to core hundun run CASE --restart SEED --restart-method-recovery \
    --output FULL --steps 3 --monitor-interval 1 --diagnostics-interval 1 \
    --restart-interval 1 --output-interval 32003
```

Use fresh output directories. See [P8](gtmc-p8.md) for checkpoint
retention. Recover method history only on the imported physical seed.
Omit the recovery flag for a native checkpoint. The projection switch
accepts only `1` and requires the donor profile. The plan signature and
history mode change with it. Switching profiles requires a new import.
This path excludes NSCBC outlets and static or total state inlets.

## Operator and nonlinear iteration

The gradient coefficient uses the full time step. Density advection
retains its midpoint weighting. The pressure outlet prescribes zero
increment in the exterior cell. Assembly, ghost values, corrected mass
flux and the velocity update use the same convention. The velocity
response uses the new density. The profile disables the additional
pressure smoothing term.

The outer method stores up to six input states within each attempt.
It compares regularized Anderson fits over the available history,
bounds the sum of absolute weights by four and checks candidate states
collectively. One set of weights applies to density, the enthalpy
offset, velocity and both copies of each interface flux. An unsafe
extrapolation leaves the previous iterate intact. Every proposal goes
through the equations before acceptance. The history starts empty on
each step. The energy predictor can delay a terminal check. Equation,
EOS, mass, species, element and energy gates are unchanged.

## Two pressure comparisons

**Frozen predictor.** Starting from zero, independent FP64 solves
reassembled the first pressure problem on the same input fields.
The reference-form replay covered all 5,453,233 fluid cells, including
567,934 rows needing boundary treatment. The face comparison used
15,823,892 eligible stencils. The denominators are the P8d field norms.
Cell norms use volume weights and face norms use area weights.

| Replay | Pressure increment | Mass-flux correction |
| --- | ---: | ---: |
| Previous midpoint | 3.412e-1 | 1.062 |
| Full step including boundary closures | 3.461e-15 | 6.880e-15 |

**Independent predictors.** A separate run reads the pressure rows
directly from the archived FP32 Fortran solver with controlled inlet
data and random increments. The table pairs 298,077 boundary owners
by global index. These volume-weighted relative L2 differences use the
Fortran norms. This choice differs from the denominator in [P8c](gtmc-p8c.md).

| All matched boundary owners | P8c | P8d |
| --- | ---: | ---: |
| Neighbour coefficients | 49.69% | 0.268% |
| Diagonal | 30.68% | 0.466% |
| Right-hand side | 87.85% | 41.06% |
| Pressure increment | 58.44% | 36.74% |

The right-hand side still differs by 47.96% on 6,199 pressure-outlet
owners and 50.40% on 168,908 immersed-wall owners. The 250 fuel-inlet
owners show a 91.49% difference despite nearly identical imposed mass
flows. The reference assigns inlet state to fluid owners. Hundun-Flow
prescribes the boundary face and evolves the volume conservatively.
The density time term projects onto 81.62% of the fuel-owner
right-hand-side difference. Replacing the predicted density by the
pure-fuel EOS value in a frozen diagnostic leaves a 23.26% difference.
This diagnostic changes no solution and supplies no external mass or
energy source to the conservative solver.

## Numerical and regression checks

Tested solver commit `00f69e15b48ad896f8c7577ba3243f8114cfa6ef` on a
single 128-rank node. The input is the historical four-field GTMC
IEM case with a fixed time step of 9.918570412992266e-7 s.

| Step | Outer iterations | Directional CFL | Relative energy defect | Advance (s) |
| ---: | ---: | ---: | ---: | ---: |
| 32001 | 25 | 0.285864 | 6.380e-07 | 274.81 |
| 32002 | 31 | 0.284162 | 2.735e-08 | 334.27 |
| 32003 | 35 | 0.279881 | 9.780e-08 | 360.43 |

Every continuous step completed on its first attempt. Two intermediate
candidates failed the global energy check. Iteration continued before
either step was accepted. Over the three continuous and two resumed
steps, the maximum relative mass and energy defects were
8.726e-16 and 6.380e-07. All 55 species and element
checks passed. Both restarts matched the following continuous checkpoint
exactly over 1,022,312,648 values each, including transport cache and
face fluxes. Twelve incompatible starts failed before the first attempt.
All 752 tests in the configured suite passed.

The mean of the three maximum-rank advance times increased from
161.39 s in P8c to 323.17 s. The new projection required more outer work.
Repeated field remaps and enthalpy updates are the largest measured
costs. The timings exclude checkpoint and visualization I/O.

Regression work also covers chemistry result ownership in distributed
batches, PaSR history compatibility, conservative and split transport
profiles, and readers for the current binary VisIt pieces. The
deterministic conservative transport solve uses a tighter tolerance
to resolve near-uniform face values reproducibly. A low-residual
kerosene case retains its original roundoff rejection as a negative
test. Its positive run uses the time step as reference time and rescales
the momentum and energy limits to preserve dimensional accuracy.

The initial full regression exposed two 120 s timeouts when independent
MPI jobs shared their pinned cores. A separate 16-field dyn711 failure
reproduced in isolation. At the ninth statistics call, the relative field
difference was 2.16e-14, yet the selected root changed by 0.629. Local
DILU sweeps across different rank layouts perturbed the transverse
velocity gradient enough to change the resolved SGS clock.

For dyn711 only, pressure and PDF scalar solves select point diagonal
scaling if the global maximum of the absolute off-diagonal row sum
divided by the diagonal is at most 0.5. Other matrices retain their
previous preconditioner. This leaves the assembled equations, SGS clock,
branch rules and true residual limits unchanged. The dyn711 method
fingerprint changes. Start a fresh dyn711 history. In the 16-field
fixture, replaying step nine on two, four and eight ranks from the same
step-eight checkpoint gave identical branch and rate histories.
Two tests then reached their original limits under concurrent MPI
startup. Isolated runs took 15.98 s for reaction selection (90 s limit)
and 383.15 s for all 51 + 88 VisIt allocation fault sites (480 s limit).
With 16 simultaneous launchers, repeated hardware discovery took
2.64 to 3.46 s per launch including process startup. Reusing a verified
snapshot of this host's CPU topology reduced that to 0.03 to 0.07 s.
The final regression used that snapshot and OS scheduling for MPI tasks.
The tests, timeouts and solver binaries stayed fixed. The 128-rank GTMC
runs used physical core binding without this change. One in-step memory
sample summed to 101.22 GiB proportional set size across the 128 ranks.

The two archived Fortran timings have different precision, outer
stopping rules and endpoint evidence. The cross-program step-time
ratio remains undefined. Full-case equivalence, long-time statistics
and a physical accuracy claim remain open. Private inputs, original
Fortran sources and field data are excluded from the release.
