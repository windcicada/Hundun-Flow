# GTMC chemistry and thermodynamic refresh

This stage continues the [independent PDF transport](gtmc-pdf.md) at step
32003. The comparison used the controlled 13-iteration reference run on
128 ranks. The source for the numerical checks was `f405abe`. The first
change, `2ecd186`, exposed the existing enthalpy inversion for reuse.
No case data, reaction tables or external integrator binaries are included.

## State and algorithm

1. Take the closed composition and signed specific enthalpy from the C++
   transport solve. Read the incoming pressure, field temperatures and field
   densities as shared inputs. The observed reference does not recompute
   them between transport and the reactor. Slot zero is the auxiliary field.
2. For each physical field, require a fluid center and six fluid neighbors.
   The activation interval is 600 K inclusive to 2800 K exclusive. The
   methane threshold uses the promoted single-precision value of 1e-16
   kmol/kg. Negative reactor inputs are clipped to zero.
3. [JL4 rates](../../versions/v0.4/src/chem_rates_detail.hpp) use separate
   transport and kinetics molecular weights. At constant temperature and
   density the C++ implementation computes the rate constants once per
   interval. The reference evaluates them on each call. The paired build
   uses the glibc two-lane exponential on x86-64. Other math libraries have
   no bitwise guarantee from this check.
4. The [DVODE adapter](../../versions/v0.4/src/chem_vode_detail.hpp)
   uses an externally supplied double precision backend, a fresh initial
   state, MF 22, ITOL 2, relative tolerance 1e-8, seven absolute tolerances
   of 1e-14 and a 5000-step limit. Serialize sessions within each process.
   The paired library and reference executable are separate builds.
5. The [reaction update](../../versions/v0.4/src/chem_reactor_detail.hpp)
   evaluates volumetric heat release from the double precision composition
   change. It rounds the integrated species to field storage before
   accumulating the auxiliary increment. Divide that increment by the time
   step for the source, then close nitrogen in the four physical fields.
   Heat release is a diagnostic. Signed enthalpy has no additional chemical
   source.
6. The [thermal update](../../versions/v0.4/src/physics_pdf_state_detail.hpp)
   saves the moments before inversion, recovers the five field states,
   and forms the harmonic density from the four physical fields. Use this
   density for the pressure derivative and the centered density. With noise
   reduction, field zero then supplies the transport density and its time
   derivative. The caller owns exchanges, boundary treatment and zeroing
   heat release in solids. Temperature limiting was exercised in the
   [focused test](../../versions/v0.4/tests/unit/models_esf_test.cpp) only.

## Step 32003

The comparison covered 7,508,475 owned cells, including 5,453,233 fluid
cells. The reactor stencil admitted 5,160,238 cells before the temperature
and fuel tests. Counts matched independently in all 512 rank-field pairs.

| Field | Active reactors in both runs | C++ internal steps | C++ rate evaluations | C++ Jacobians |
| --- | ---: | ---: | ---: | ---: |
| 1 | 1,477,967 | 49,995,836 | 93,934,833 | 2,624,791 |
| 2 | 1,448,416 | 48,743,819 | 91,464,801 | 2,556,560 |
| 3 | 1,411,195 | 45,843,334 | 86,386,232 | 2,437,855 |
| 4 | 1,481,241 | 50,559,073 | 94,626,570 | 2,626,450 |
| All | 5,818,819 | 195,142,062 | 366,412,436 | 10,245,656 |

Stored compositions, heat release, second closure, auxiliary values,
double precision source rates, signed enthalpy, temperatures, densities,
density history and pressure derivatives matched bit for bit on the
owned grid. No cell required a temperature limit. The paired C++ driver
integrated on the owning ranks. The reference can move chemistry work
between ranks. This stage check makes no claim about communication cost,
a complete coupled step or the performance ratio.

A separate observation of the reference's distributed chemistry tasks
covered 925,146 calls (15.8992% of the active set). For these calls
temperature, pressure, density, the seven initial and final specific
mole values and volumetric heat release agreed bit for bit in double
precision. Internal step, rate evaluation and Jacobian counts agreed
per call and summed to 32,257,833, 60,252,005 and 1,664,419 respectively.
The other 4,893,673 calls have field writeback evidence. The full set of
internal double precision trajectories was not observed.

## Strict regression and remaining scope

The explicit strict mode completed steps 32001 through 32003 and a
separate 32003 from the native checkpoint at 32002. All 44 species and
element budgets passed. The largest relative defects were 3.1725e-13
for species or elements, 1.4622e-15 for mass and 4.7989e-10 for energy.
Fields, face fluxes and all four cache components had zero difference
across 1,022,312,648 compared values. The 258 checkpoint files at steps 32002 and 32003 matched the
preceding revision byte for byte. The two cumulative diagnostics use
different starting steps. Replaying each interval reproduced both ledgers.
The legacy import separately reconstructs the auxiliary field and history,
so the native restart result does not establish lossless legacy conversion.

The next pairing starts at momentum, pressure, enthalpy and flux
correction. The upstream source inputs and reaction load distribution also
remain to be integrated. The complete COAST mode stays unavailable before
a trial, and existing strict runs and checkpoints keep their semantics.
The [mode transition gates](migration.md) remain in force.
