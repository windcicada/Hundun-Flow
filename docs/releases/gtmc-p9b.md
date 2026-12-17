# GTMC P9b development snapshot

P9a and P9b update the coupled solver in the existing opt-in [P9 profile](gtmc-p9.md).
The changes apply to conservative, reacting PDF transport with reference
stopping, full pressure projection and local ESF sweeps. They leave the
default profile, physical models, time step and native history layout unchanged.

## Coupled energy predictor (P9a)

- Keep the enthalpy correction on the first eligible pressure iterate.
  After an energy balance failure, use the signed integral of the current
  conservative row and the scale from the last endpoint to decide whether
  the enthalpy solve can be skipped. Keep the roundoff safeguard.
- Use the observed ratio of the energy defect to its limit to schedule
  the next expensive check. The scheduling tolerance is internal. Each
  accepted state must meet the configured equation tolerances and an
  independently evaluated relative total energy defect below 1e-6.
- Reuse the pressure and enthalpy derivatives computed in the same
  scalar-state refresh. The energy assembly reads the same state.
  Keep the derivative probe and evaluate the updated state after solving.

## Provisional flux correction (P9b)

Each physical field keeps its own fixed post-reaction seed and all four
fields are updated. During the pressure iteration a small absolute update
can end the provisional linear solve. The maximum over cells and components
must be at most 1e-12 for mass fractions and 1e-6 J/kg for enthalpy.
The original relative test also remains available. Both paths check
composition closure and mass pairing. A sparse indication triggers a wide
halo refresh and a dense sweep. The extra maximum shares the existing
reduction. During the provisional sweeps the solver restores mean
boundary targets once after the fields, while keeping every physical
boundary closure. It defers pressure sums for the species balance until
the endpoint and carries the preflight status in the mode reduction.
The energy ledger remains active throughout.

The provisional state is never committed. Endpoint correction from the
original seed and the subsequent independent audit use the original
componentwise residual criterion of 32 double-precision epsilons. Every
candidate rebuilds the pressure contribution to the composition and energy
balances using the current fluxes. Logs distinguish the intermediate
scaled update from the componentwise endpoint residual.

## Reproduction

Build v0.4 with Cantera, use the [P6 switches](gtmc-p6.md) and export
the [P9 profile](gtmc-p9.md) on all ranks. Use fresh output directories.
Keep the physical-transfer files and native checkpoint histories separate.

```sh
export HF_P8_PDF_START_STEP=32000 HF_P8_MATCH=1 HF_P8_DONOR=1 HF_P8_PROJECTION=1
export HF_P9_LOCAL=1
mpiexec -np 128 --bind-to core v04_pdf_import CASE TRANSFER SEED --rebuild-patch-flux
mpiexec -np 128 --bind-to core hundun run CASE --restart SEED --restart-method-recovery \
  --output FULL --steps 3 --monitor-interval 1 --diagnostics-interval 1 \
  --restart-interval 2 --output-interval 0
mpiexec -np 128 --bind-to core hundun run CASE --restart SAVED_32002 \
  --output RESUMED --steps 1 --monitor-interval 1 --diagnostics-interval 1 \
  --restart-interval 1 --output-interval 0
```

Retain the completed native generation for step 32002 and its matching
current pointer before the last step replaces the active generation.
The independent resume uses the same build, profile and decomposition.

## Observations

Solver commit `090c4eab201c04c8ace2e67003f64aad7014c017`. Development builds first advanced step
32003 from the same P9 native checkpoint used for the single-step baseline.
The P9a trial changed the energy predictor and reused EOS derivatives.
The P9b trial also enabled provisional ESF updates.

| Single step | Time (s) | Outer | Pressure iters | ESF iters | Flux return (s) | h/EOS (s) | Energy defect |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| P9 | 263.77 | 35 | 748 | 1508 | 66.54 | 53.36 | 9.779e-08 |
| P9a | 203.44 | 26 | 602 | 1112 | 49.09 | 36.86 | 6.786e-07 |
| P9b update only | 202.85 | 26 | 602 | 486 | 43.76 | 39.94 | 6.786e-07 |
| P9b combined | 197.24 | 26 | 602 | 486 | 38.03 | 37.33 | 6.786e-07 |

The joint build then advanced three steps from a fresh physical import.
Timings for this separate trajectory follow.

| Step | P9 outer | P9b outer | P9 (s) | P9b (s) | P9b relative energy defect |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 32001 | 25 | 25 | 200.73 | 182.29 | 2.465e-07 |
| 32002 | 31 | 23 | 241.57 | 172.86 | 7.215e-07 |
| 32003 | 35 | 25 | 262.82 | 182.52 | 1.268e-07 |

Mean step time fell from 235.04 to 179.22 s (23.75% less).
Mean ESF flux return time including endpoint work fell from
59.73 to 32.45 s per step. This count combines the effects of
the outer loop and the cost per return.

Three advances and one independent native resume passed 44 species
and element balances. The largest relative mass and energy defects
were 5.684e-16 and 7.215e-07. The maximum endpoint flux
residual was 1.468e-15. The native resume from step 32002 reproduced
1,022,312,648 checked values including the transport cache.
The maximum field difference was 0.000e+00 and the maximum absolute
mass-flux difference was 0.000e+00 kg/s. The two diagnostic
streams start at different steps. Cumulative mass and energy defects
have identical increments over the common step.

These short runs measure the FP64 GTMC four-field IEM case with 5,453,233
fluid cells, seven species and Cφ = 2. Each step was 9.918570412992266e-7 s.
Times are the maximum rank advance clock from CFL selection through all
attempts, excluding startup, checkpoint and visualization I/O. Output
schedules differed to avoid unnecessary I/O. The scope is numerical
closure, native recovery and measured work. These data do not establish
a matched full-step speed ratio against Fortran, long-time statistics,
624CF behavior or a full regression result.
