# GTMC P6 development snapshot

Use tag `gtmc-p6` and the commit ID to identify this build. It collects the P1–P6
development changes on top of `33b1813`. The stable package version is unchanged.
The validation below applies to a specific opt-in configuration and an existing
four-field IEM case. Production inputs and the reference solver are external.

## What changed

- Added a paired hot-window report and an explicit inlet history reconstruction
  option for the development import bridge. See [import and timing limits](../paired-hot.md).
- Added stricter transport and terminal checks for the development run, preserved
  carrier histories across native restarts and reduced repeated work in frozen
  PDF transport, pressure correction, halo exchanges and thermodynamic updates.
- Reduced momentum setup and solve overhead and residual reduction time in the
  stochastic-field flux correction. Regression tests exercise failure handling,
  workspace reuse, import and reporting.

## Replay settings

Use the same configuration for all MPI ranks, the initial preparation and every
restart. The tested build used Cantera, with HYPRE disabled. The shell settings
below enable the entire experimental path for a compatible case.

```sh
export HF_P1_TEST=1 HF_P1_SPARSE=1 HF_P2_COMPONENTS=1 HF_P2_CARRIER=1
export HF_P3_LINEAR=1 HF_P3_PDF=1 HF_P3_REMAP=1
export HF_P4_LINES=1 HF_P4_FACE=1 HF_P4_STENCIL=1
export HF_P5_EXCHANGE=1 HF_P5_FLOW=1 HF_P5_THERMO=1
export HF_P6_MOMENTUM=1 HF_P6_NORM=1 HF_P6_FLUX=1
```

Use a fresh environment or `unset` the variables to disable the path. Some early
switches check presence, so assigning `0` can still enable them. `HF_P1_TEST`
affects the numerical method and acceptance checks. Carrier history affects
restart semantics. The method fingerprint and cross-rank checks do not cover
every switch in this snapshot. Mixed settings can cause inconsistent MPI calls.
Keep the environment manifest with each checkpoint and avoid mixing histories.

## Measured scope

The historical GTMC replay used 5,453,233 active cells, 128 MPI ranks bound to
individual physical cores, Vreman, JL4, four stochastic fields, IEM with Cφ = 2
and a fixed step of 9.918570412992266e-7 s. The continuous run advanced from
32000 to 32003. A separate run resumed from the native checkpoint at 32002.
Each advance took one attempt. The continuous outer counts were 13, 15 and 15.

| Acceptance check | Observed | Limit |
|---|---:|---:|
| Terminal momentum, energy and species norms, maxima | 3.506e-8, 1.285e-7, 5.501e-15 | each < 1e-4 |
| Relative species and element budget errors, 44 checks | ≤ 6.488e-14 | each < 1e-6 |
| Relative mass and energy errors | ≤ 9.642e-16, ≤ 2.913e-8 | each < 1e-6 |
| Same-partition restart field and face-flux differences | 0, 0 | each < 1e-11 |

The native checks covered 1,022,312,648 values and four transport cache checks.
The statistics start step and two interval accumulators differ across the
restart because the integration windows differ. P5 and P6 continuous checkpoint
files at both saved steps matched byte for byte. Targeted checks included 29
regression tests, 12 fallback tests, a mixed exchange configuration check and
the hot-report and PDF pressure import CLI tests. These are selected tests.

| Mean seconds per step over the three continuous steps | P5 | P6 |
|---|---:|---:|
| Slowest-rank advance, excluding checkpoint and visualization writes | 164.83 | 159.56 |
| Stochastic-field flux correction and endpoint check | 60.57 | 54.25 |
| Momentum linear setup and solve | 1.825 | 1.750 |
| Total momentum | 8.022 | 8.056 |
| Enthalpy and equation of state | 25.97 | 27.07 |

The observed advance time fell by 3.20% in this short comparison. Total
momentum and thermodynamic timings increased. Counters can overlap. This
window establishes neither a sustained speedup nor an equal-accuracy comparison
with another solver. The native restart result covers this partition only.
The development pressure trace includes a maximum residual under a historical
L2 label. Check the implemented norm before comparing pressure histories.

## Next acceptance milestones

1. Freeze configuration and state provenance, reject incompatible rank and
   restart settings, and report the original-equation norms and matching clocks.
2. Compare face fluxes, pressure and carrier histories, chemistry increments
   and stochastic updates from identical inputs. Measure work per accepted step.
3. Optimize the verified full step, then validate longer reacting-flow windows,
   dynamic mixing branches and conservative liquid coupling separately.
4. Apply the [general acceptance gates](../alg.md) to the relevant cold-flow,
   reacting, distributed restart and performance cases. Keep functional,
   numerical, experimental and efficiency conclusions separate.

Publish each verified development milestone with a signed-off commit, a unique
annotated tag and a GitHub prerelease giving the tested configuration, scope
and open gaps. Retain failed experiments privately. Stable promotion requires
the wider gates and an explicit release decision. Keep private reference
sources, restarts, raw cases and machine details out of public artifacts.
