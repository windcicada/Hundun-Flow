# Extending the solver

These six examples trace existing paths through the solver and tests.
IEM uses a typed registration. The other five examples retain their
existing selectors, plan builders and dispatch sites. Use focused tests
to check the implementation and runtime records to confirm dispatch.
Physical validation needs separate evidence.

## Before changing a model

1. Start with the closest example below. Trace the case key through
   [case types](../../versions/v0.4/include/hundun/v04_case.hpp),
   [parsing, wire encoding and fingerprinting](../../versions/v0.4/src/app_case.cpp)
   and the caller that selects the kernel. Record its units, defaults,
   prerequisites, supported equations, output, failure status and restart
   identity. Check [field definitions](VARIABLES.md) and
   [compatibility rules](migration.md).
2. Keep stable input names and wire values. Preserve legacy mappings at
   the input boundary. Check each explicit allowlist, enum range check,
   MPI decoder and diagnostic name. An unknown value must fail before
   an attempt. A default branch can silently run another model.
3. Keep selection outside cell loops. Reuse existing field and contribution
   registries. Identify who owns each source and which state is disposable
   on retry. Specify whether a quantity is stateless, restored or rebuilt.
   Update the [build list](../../versions/v0.4/CMakeLists.txt) and
   [test list](../../versions/v0.4/tests/CMakeLists.txt) if adding files.
4. Verify selection and execution separately. Compare parsed and broadcast
   settings with the runtime record. Use a kernel call count or a distinctive
   physical response to confirm dispatch. For changed state, compare a
   continuous step with a checkpoint replay, including any random draws,
   caches and signed face fluxes. Report incomplete coverage.

## Combustion and subgrid mixing

**IEM.** For a four-field example select `reaction.model = esf_tpdf`,
`reaction.ensemble.fields = 4`, `reaction.ensemble.tcr.mode = off`
and `reaction.mixing.c_z = 1`. Include the mixing block's
`turbulent_schmidt` and the ensemble seed. Omitted TCR control selects
`off`. Omitting the whole mixing block gives dimensionless `c_z = 1`.
The legacy `auto` selector and an omitted model use the same ensemble
rules. A single field selects PaSR. The TCR shadow and active modes
keep their existing paths.

[comb::kIem](../../versions/v0.4/src/comb_mixing_detail.hpp) owns the
diagnostic name `iem`, ID 1 and the case selector. Each rank binds it
once during [ESF setup](../../versions/v0.4/src/core_esf_detail.hpp)
using the decoded reaction, paired physical fields and positive `c_z`.
The model stores `cd = 2 / c_z`. It has no history or separate MPI
exchange. Case, wire and restart identity still use the original
reaction, ensemble and mixing parameters. Preserve field order, seed,
step index and transport caches in the caller.

For each physical species or enthalpy equation the
[transport caller](../../versions/v0.4/src/core_product_freeze.cpp)
passes the scalar mean, local cell volume V (m³), and molecular and
turbulent dynamic viscosities (Pa s) to `mixing_source`. The registered
model calls [iem_source](../../versions/v0.4/src/models_esf.cpp) with
unit control. The implicit sink coefficient is
`0.5 cd (mu + mu_t) / V^(2/3)` in kg/(m³ s). The explicit source is
this coefficient times the mean mass fraction or specific enthalpy
(J/kg) of the physical fields. The auxiliary field is excluded.
The caller handles a failed source evaluation through the existing
attempt status. Stochastic and pressure terms remain separate.

[v04_models_esf](../../versions/v0.4/tests/unit/models_esf_test.cpp)
checks the binding, both source coefficients, species sums and means.
For its isolated implicit update the fluctuation halves and the variance
falls to one quarter. For coupled steps also compare pre-chemistry means
and variances with identical increments and review element and energy balances.

Run the following from the repository root with the accepted Git revision,
the input case and the solver's standard output.

```sh
python -B tools/check_model_consistency.py --base BASE --case case.json --solver-log run.log --list
```

The `mixing_model` line reports rank zero's selected name, ID, coefficient,
field count and `source_batches` per transport preparation. One batch
starts a fresh physical field and scalar source loop. Cached reuse,
auxiliary assembly and budget checks are excluded. This count does
not measure linear solves or global cell visits. The checker compares
the input and registration with this summary. Verify acceptance and
restart from the solver records separately.

## Spray

**TAB breakup.** `spray.breakup = tab` maps to `SprayBreakupModel::tab`.
The legacy boolean `spray.tab_breakup` remains an alternative input.
Check [spray validation](../../versions/v0.4/src/app_spray_detail.hpp) and
[parcel dispatch](../../versions/v0.4/src/core_spray_advance.cpp).
The [event providers](../../versions/v0.4/src/models_spray_events.cpp)
use [evaluate_tab_breakup](../../versions/v0.4/src/models_spray.cpp)
and [generate_tab_representative_children](../../versions/v0.4/src/models_spray_breakup.cpp).
Keep parent identity, deformation, deformation rate and breakup ordinal
consistent through [migration](../../versions/v0.4/src/models_spray_migration.cpp)
and [recovery](../../versions/v0.4/src/core_spray_history_detail.hpp).
[v04_models_spray_breakup](../../versions/v0.4/tests/unit/models_spray_breakup_test.cpp)
checks child momentum, surface and deformation energy, and reproducibility
on retry. A change to the event path also needs a parcel replay.

**Thick exchange.** `spray.evaporation = thick_exchange` selects
`spray::EvaporationModel::thick_exchange`. Omission retains
`abramzon_sirignano`. Check the optional evaporation wire record and the
runtime model label. [Spray setup](../../versions/v0.4/src/core_spray.cpp)
requires transport data for the [film bridge](../../versions/v0.4/src/models_spray_film_bridge.cpp).
Parcel dispatch chooses `FixedThickParcelIntervalProvider::advance`,
which samples liquid properties and gas film conditions before calling
[evaluate_thick_exchange](../../versions/v0.4/src/models_spray_transfer.cpp).
The trial parcel owns mass per droplet and temperature. Apply multiplicity
once when accumulating gas exchange. Keep vapor species, momentum and
absolute enthalpy consistent with the liquid loss.
[v04_models_spray_thick](../../versions/v0.4/tests/unit/models_spray_thick_test.cpp)
checks the hot droplet, equal and opposite exchange, multiplicity and the
unchanged input parcel.

## Turbulence, discretization and linear algebra

**Vreman.** `turbulence.model = vreman` selects `TurbulenceKind::vreman`.
The [physics specification](../../versions/v0.4/include/hundun/v04_physics.hpp)
defaults to 0.07. The JSON `turbulence.coefficient` key is reserved
for Smagorinsky. [TurbulencePlan::update](../../versions/v0.4/src/physics_vreman.cpp)
calls `vreman_kinematic_viscosity` with the velocity-major gradient
and three filter widths. The result is kinematic viscosity in m²/s.
Check the density conversion before reusing it in momentum or scalar
transport. Rebuild derived quantities from the correct velocity layer,
including immersed boundaries, and preserve accepted transport caches.
[v04_physics_vreman](../../versions/v0.4/tests/unit/physics_vreman_test.cpp)
checks zero viscosity in rank-one shear and an anisotropic diagonal case.

**TVD2.** `schemes.species = tvd2` selects `ConvectionScheme::tvd2`.
Momentum, enthalpy and passive scalar selections are independent input
keys. Check limiter and common transport requirements when sharing a
stencil. [cartesian_convection](../../versions/v0.4/src/solver_diffusion.cpp)
calls `cartesian_provisional_convection` with signed face mass fluxes.
Invalidate donor choices when the flux or stencil changes. Keep boundary
fallbacks, halo reach and [IBM corrections](../../versions/v0.4/src/solver_ibm_equations.cpp)
consistent. [v04_solver_conservation](../../versions/v0.4/tests/numerical/solver_conservation_test.cpp)
compares point and field divergences and checks donor bounds. If the
boundary path changes, also run
[v04_solver_ibm_equation_interface](../../versions/v0.4/tests/unit/solver_ibm_equation_interface_test.cpp)
for the integrated inlet balance.

**BiCGStab.** `solver.pressure_linear.algorithm = bicgstab` selects
`LinearAlgorithm::bicgstab` for the configurable [pressure path](../../versions/v0.4/src/solver_piso.cpp).
The dual ESF driver also calls `detail::solve_bicgstab_impl` directly.
Read `pressure_algorithm_used` to identify the effective algorithm.
[solve_bicgstab](../../versions/v0.4/src/solver_krylov.cpp) takes the
operator, fixed preconditioner, invocation, workspace and reductions.
Keep preconditioner selection separate. Rebuild factors when their
matrix assumptions change. Retain the original equation norm, iteration
limit and termination reason. [v04_solver_krylov_mpi_1](../../versions/v0.4/tests/mpi/solver_krylov_mpi_test.cpp)
uses a nonsymmetric tridiagonal system and an independent residual.
Use the two-rank variant for changes to distributed reductions.

## Focused checks

From the configured build directory, select the affected test by its
exact name. For example, after building the corresponding targets run

```sh
ctest --output-on-failure -R '^v04_models_esf$'
```

For a change to step order or recovery, follow the
[solver acceptance rules](../alg.md) after the focused check. Keep
structural changes separate from numerical changes.
