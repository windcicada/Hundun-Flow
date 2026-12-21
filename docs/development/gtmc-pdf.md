# GTMC PDF recovery and independent transport

The [independent transport stage](#independent-assembly-at-step-32003) follows the
earlier supplied-system validation. Both are stage comparisons.

## Supplied-system baseline

The initial development milestone adds reference PDF kernels and registers IEM on the strict
transport path. The tested source (`a810a9b`)
uses the same strict defaults as [the previous release](../releases/gtmc-m1.md).
The complete COAST run mode still stops before starting a trial. The
[transition criteria](../development/migration.md) apply to supported new
cases once their complete trajectories have been verified.

## What was compared

The paired calculations used a four-field reacting GTMC case with seven
species, a separate auxiliary field, 128 ranks and a controlled reference
configuration. The reference run used 13 outer iterations. The original
case uses two. The numerical results below apply to the controlled run.

* At first restoration, the C++ enthalpy inversion and field reduction
  reproduced density and temperature bit for bit on 5,453,233 fluid cells.
  The inversion uses double precision, then stores each field in single
  precision before accumulating specific volumes. The mechanism constants
  belong to the selected reference case.
* At steps 32001 and 32003, the incoming field zero sets its own residual
  scales before the saved pre-inlet moment replaces both the current and
  history values. The eight components of each copy matched on every
  fluid cell. The later comparison used the observed reference step start.
* For each equation, a private reference adapter supplied the assembled matrix, right
  hand side, starting values with halos, scale and stopping controls.
  The C++ block-local DILU and BiCGStab kernels independently computed
  correction halos, reductions, iterations and the solution. Initial
  residual maxima, iteration counts, normalized exit errors and all
  7,508,475 owned solution values per system matched in both steps.
  This includes rows outside the active fluid mask. The pre-chemistry
  nitrogen closure was checked separately using the second-sweep outputs.
* Each solve started from its own reference inputs. The supplied-system
  test did not assess independent assembly or propagation between systems.
  No end-to-end speed ratio follows from this test.
* Both samples stayed below the iteration cap. The reference comparison
  covers regular single-block solves on each rank. Breakdown branches,
  the optional auxiliary fallback and multiblock behavior remain unverified.
  The historical executable and reference source have different mixing
  call sites. Keep the observed route separate from source-level hypotheses.

## Work at step 32003

| Quantity | COAST reference | Strict |
| --- | ---: | ---: |
| Sweeps per accepted field | 2 | 2 |
| Independent species solves per completed sweep | 6 | 6 |
| Nitrogen solves per completed sweep | 1 | 0 |
| Enthalpy solves per completed sweep | 1 | 1 |
| Solves in the five completed field updates | 80 | 70 |
| Solves in rejected bound rounds | 0 | 131 |
| Total linear solves | 80 | 201 |
| Linear iterations | 160 | 688 |

In strict mode, eleven retries stopped before the first enthalpy solve.
Five more stopped before the second. They account for 11 × 6 + 5 × 13
solves. These trials took 546 iterations. Sixty of the seventy accepted
solves reused an earlier increment. The reference completed both sweeps
before closing the physical compositions. Its first restart step took
217 iterations, including 57 extra iterations on auxiliary species.

## Supplied-system strict regression

The [IEM entry](../development/extension-guide.md) reported a coefficient
of two and 28 source builds per step. The [optional equation trace](../api/cli.md)
identified every solve at step 32003. The exact restart comparison covered
1,022,312,648 values. Both worst field difference and maximum absolute
face flux difference were zero. All 44 species and element balances passed
across three advances and one resumed advance. The two continuous checkpoints
matched the previous release across 258 files.

The three-step mean was 91.868 s per step versus 90.618 s previously,
using the maximum elapsed rank time from CFL evaluation through attempts.
These short windows are regression evidence. No speedup is claimed.

## Independent assembly at step 32003

The [block stage](../../versions/v0.4/src/solver_pdf_transport_detail.hpp)
in `e668093` takes one incoming set of current and history values. Its
inputs include ghost layers, transport properties, mass fluxes, stochastic
forcing, pressure derivatives and inlet geometry. A separate observer
compares intermediate rows and solutions. The solver receives no matrix
or solution from that observer. It updates owned values after each
equation. The second sweep keeps the original time history and sees the
first sweep's results. Four physical fields relax to the solved auxiliary
field.

All 80 systems used their input scales, tolerances and iteration caps.
They took 160 iterations in total. Initial and terminal residuals matched,
with maximum terminal relative error 3.681314e-5. The 7,508,475 owned
positions per system include solid equations. The paired single-precision
CPU backend reproduced the following values bit for bit.

| Comparison | Values |
| --- | ---: |
| Limited face diffusivities including partition interfaces | 237,315,280 |
| Six links and diagonal | 4,204,746,000 |
| Right hand sides | 600,678,000 |
| Incoming owned values and computed solutions | 600,678,000 each |
| Effective IEM additions to diagonal and right hand side | 480,542,400 each |
| Post-closure physical tuples, counted by scalar | 240,271,200 |

The IEM checks subtract the boundary and time contributions from the
stored row on both sides. They measure the rounded changes visible to
the solver. They do not test a separately recorded unrounded coefficient.
The physical composition check used a copy before the reactor.

Three details mattered. Immersed inlet owners discard the spatial row
before time and mixing are added. The paired build guards temporal and
spatial pressure work together at immersed interfaces. Its power function
uses four-wide single-precision groups along each x line and scalar tails.
A fully scalar evaluation gave 113 differing diagonal entries in the first
physical methane system. The backend choice is explicit.

The stage still depends on external forcing and boundary data. Between
stochastic forcing and composition closure, both paths perform 40 diffusion
and 320 correction halo operations. The reference trace contains 1,420
reductions. The C++ call sequence accounts for 960, including diagonal
validation. The reference includes 460 extra diagnostic reductions and
an additional residual reduction per solve. Message schedules differ.
Complete chemistry, coupled advancement and restart remain unverified
for this mode. No step speed ratio is inferred.

For a small executable example see `pdf_transport_test` in
[the ESF unit tests](../../versions/v0.4/tests/unit/models_esf_test.cpp).

### Regression on the assembly revision

The explicit strict run advanced steps 32001–32003 in 91.753, 91.086
and 90.681 seconds. The mean was 91.173 s per step. This short window
does not establish a performance gain. All 44 component and element
checks passed including the advance resumed from step 32002. Maximum
relative mass and energy defects were 1.4622e-15 and 4.7989e-10.
All 1,022,312,648 compared values, including the four transport cache
components, agreed exactly. Face flux differences were zero. Across steps
32002 and 32003, all 258 checkpoint files also matched the prior revision
byte for byte. Restored cumulative diagnostics start a separate accounting
interval. Replaying
each interval reproduced both ledgers. Subtracting the earlier prefix
leaves one extended-precision rounding unit in each ledger.
