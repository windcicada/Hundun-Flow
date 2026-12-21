# GTMC PDF recovery and paired transport solves

This development milestone adds reference PDF kernels and registers IEM on the strict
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
* Each solve started from its own reference inputs. Independent assembly,
  propagation between systems, exceptional states and full COAST restart
  behavior remain open. No end-to-end speed ratio follows from this test.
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

## Strict regression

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
