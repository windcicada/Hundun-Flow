# GTMC step controls and compatibility baseline

The supported path remains **strict**. The numerical implementation was built
from [7bba2ab](https://github.com/windcicada/Hundun-Flow/commit/7bba2ab68a0a1fcb0f7066d2c0c479db60ec64fe).
The comparison baseline is [gtmc-p10k](gtmc-p10k.md). Later tooling and
release documentation leave the tested product sources unchanged.

## Run controls and ownership

The [driver extraction](https://github.com/windcicada/Hundun-Flow/commit/6f179d8b2e520fc2dc272642cd7072c5a3bcb7b4)
shares the transaction review among five exit sites. It isolates work
accounting, clock review, commit and rollback while retaining the existing
equation order. The application resolves the plan outside the solver loop.
The public service signature, case keys and restart layout are unchanged.

* `--solver-mode strict` is the default. Optional `--trace-stages` prints
  rank-zero restart metadata, plan, proposals, decision, coupling and local
  timings. These records are for diagnosis. Disable them for measurements.
* `--solver-mode coast` is a reserved, unavailable choice. The two-rank
  check stopped before output creation or a trial. The reference algorithm
  still needs a matched state and per-equation replay.
* See the [CLI](../api/cli.md), [state dictionary](../development/VARIABLES.md),
  [migration ledger](../development/migration.md) and
  [extension checks](../development/contributing.md).

## Strict regression

Release build, Clang 15, FP64 fields, 128 MPI ranks bound to cores, unchanged
partition, four physical stochastic fields and one pressure auxiliary.
The traced step from the baseline native checkpoint produced the same
diagnostics. The untraced candidate then imported the current state, advanced
three steps and independently resumed from its own second checkpoint.

| Step | Baseline s | Candidate s | PDF solves / iterations | Pressure solves / iterations |
| --- | ---: | ---: | ---: | ---: |
| 32001 | 90.500 | 90.609 | 201 / 741 | 16 / 406 |
| 32002 | 90.949 | 90.793 | 201 / 692 | 16 / 410 |
| 32003 | 90.310 | 90.451 | 201 / 688 | 16 / 406 |

The maximum-rank interval from CFL through the step averaged
90.618 s (population standard deviation 0.140 s),
versus 90.586 s previously. Checkpoint writing is outside this
interval. One short window cannot resolve a speed change.

* Terminal M, E and Y maxima were 6.8730e-5, 1.2216e-8 and
  5.1049e-15 respectively, all below 1e-4. Directional CFL reached
  0.285864. Original pressure limits, PDF convergence and bounds passed.
* Maximum relative mass and energy defects were 1.4622e-15 and
  4.7989e-10. All 44 species and element checks passed at 1e-6.
* Exact native recovery matched metadata and 1,022,312,648 values.
  Maximum field and face mass flow differences were zero at limits of
  1e-11 and 1e-11 kg/s. All four transport cache components agreed.
  Cumulative diagnostics use their respective epoch anchors.
* Continuous and resumed diagnostic files each match their baseline
  counterpart byte for byte. The two continuous checkpoints at 32002 and
  32003 also match the baseline byte for byte.
* The two-rank retry test matched the control through the following step.
  Six focused examples passed for IEM, TAB, thick exchange, Vreman, TVD2
  and BiCGStab. The [example guide](../development/extension-guide.md)
  describes what each checks. Unified model registration remains pending.

## Comparison scope

A shared transferred current layer does not establish shared histories.
The reference run lacks a complete paired state immediately before step
32003. Initial carrier reconstruction, auxiliary state, inlets, stochastic
increments, equation sequence, precision, chemistry and timing scope still
need independent checks. The existing strict path retains its 70 base PDF
solves and 131 repeat solves on that step. This release makes no claim of
COAST equivalence, cross-program speedup or physical validation.
