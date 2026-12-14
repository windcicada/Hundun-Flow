# GTMC P7 development snapshot

P7 makes the numerical settings and the evidence for a paired run explicit.
The development tag identifies the snapshot. The stable package version is unchanged.
The [P6 case and switch list](gtmc-p6.md) still describe the four-field IEM replay.
For P6 and P7 the terminal M norm measures momentum. Total mass has its own budget.

## Before starting a case

- Set each of the 16 development switches to exactly `1` or remove it from the
  environment. Values such as `0` and the empty string are rejected. Use the
  same settings on every rank throughout compilation of the case plan, driver
  creation, initialization, and advancement. A collective check rejects drift.
- Native CN/BE stochastic ESF histories now distinguish standard, strict, and
  strict-with-carrier transport. Performance-only options do not identify a
  new physical history. The same-rank consistency check covers them as well.
- Earlier untagged stochastic histories cannot establish exact compatibility.
  Preserve the old checkpoint and executable. Use explicit method recovery
  only for supported transfers and record this as history reconstruction.
  Use a fresh P7 native checkpoint and the identical method for the exact
  restart test. Never relabel an old checkpoint to bypass validation.

## Reading the monitor

The CN/BE pressure audit reuses the original fluid rows after the pressure
increment halo exchange. The signed residual is `A dp - b` in the original
per-volume equation. The maximum and Euclidean norms use the owned fluid cells
only. The Euclidean norm uses sums of squares rescaled to the global maximum.
It has no additional volume weighting or cell-count division.

| Monitor key | Meaning |
|---|---|
| `pressure_residual_cells`, `pressure_residual_linf`, `pressure_residual_l2` | Count and norms of the last recomputed original pressure system |
| `pressure_algorithm_used` | Actual algorithm, including the dual-ESF override |
| `pressure_stop_norm`, `pressure_stop_value`, `pressure_stop_limit` | Existing solver acceptance metric and threshold |
| `pressure_recursive_residual` | Solver recurrence diagnostic, kept separate from the original equation |
| `advance_ranks`, `advance_rank0_s`, `advance_mean_s`, `seconds` | Rank count, rank-zero, mean and maximum advance wall times in seconds |
| `field_bits` | Width of the Hundun field scalar. Check mesh coordinate and input precision separately |

With no measured pressure rows, the norm and backend labels are `unavailable`.
Do not treat empty coverage as a zero residual. The legacy `pressure_original_l2`
and `pressure_original_l2_limit` keys retain their historical stop-metric meaning
for compatibility. In the replay this is the maximum norm. The stop rule is
unchanged.

The clock `cfl_through_attempts_v1` starts before the convective time limit and
ends after the advance, attempt status updates, observer consensus and commit
bookkeeping. Step-end monitor, plots and checkpoint writes fall outside this
interval. See [paired hot windows](../paired-hot.md) for the evidence format.
The report keeps the raw clocks, returning a null ratio if it cannot match
the initialized states, precision, method, timestamps, rank timings, residuals,
raw budgets and native restart checks. A submitted digest identifies data.
The producer still has to verify how the data were generated.

## Historical replay

The release build used the P6 opt-in settings, 128 MPI ranks and the same
step-32000 current-state transfer. Steps 32001 through 32003 took one attempt
each at 9.918570412992266e-7 s per step. A separate run resumed from the P7
native checkpoint at 32002 with exact compatibility required.

| Check | Result |
|---|---|
| Maximum terminal momentum, energy and species norms | 3.506e-8, 1.285e-7, 5.501e-15 or less, each below 1e-4 |
| Individual species and element budgets | 44/44 below 1e-6, maximum 6.488e-14 or less |
| Relative total mass and energy errors | Below 9.642e-16 and 2.913e-8 |
| Same-partition restart | Exact metadata, zero field and face-flux differences, four matching transport cache components, 1,022,312,648 compared values |
| Continuous diagnostics and work | Same as P6, including 13/15/15 outer sweeps and 211/233/236 pressure iterations |
| Mean maximum-rank advance | 160.16 s/step versus 159.56 for P6, a 0.38% increase in a three-step window |

The interval start and the two integrated budget counters differ across the
restart because their integration windows differ. The three-step sample
supports no sustained performance claim. The historical reference records
lack matching per-rank clocks and complete numerical audits. Both paired
reports withhold the full-step ratio.

## Operator checks and limits

The initial-state audit checked 5,453,233 fluid cells. The transfer's 37
current physical components were recovered bit for bit. Reproducing runtime
volumes required rounding each imported face coordinate to single precision
before computing spacings in double precision. The startup density, reconstructed
auxiliary state, prescribed inlet flux and missing time layers still prevent
an exact restart of the external solver. The previously measured transfer
offsets in mass and energy remain visible.

Two independent controls used real inputs and private reference expressions.

- Both IEM source outputs matched bit for bit with FP64 inputs at step 32000.
  Over 24 alternated pairs the median C++/Fortran elapsed ratio for these two
  outputs was 1.814. This is one local source kernel.
- The 13 frozen pressure systems at step 32001 were evaluated on the same
  rows and correction vectors. The FP64 reference with its original row
  scaling and operation order had a maximum row-relative difference below
  4.48e-16. The scale was the sum of the absolute RHS and absolute matrix
  products, floored at 1e-30. All 13 FP64 maximum norms met the original
  Hundun threshold. Re-evaluating these rows in FP32 met it zero times.
  These are precision controls on an already assembled system. They do not
  test independent reference assembly or convergence of a full reference run.

The pressure replay used a separate diagnostic executable. Its step budget
record matched the uninstrumented run. No instrumented step timing was used
in the three-step table. Private source material and simulation states remain
outside this distribution.

## Regression coverage

The focused test groups passed (6, 29 and 13 CTest invocations). The final
paired report suite passed all 9 tests. In two additional 128-rank checks,
changing the carrier option and supplying an untagged P6 native history each
caused rejection before the first attempt, with no accepted step. These are
targeted checks for this development snapshot. Full release qualification
and cross-solver end-to-end timing remain open.
