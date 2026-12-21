# GTMC first compressible sweep

The numerical revision `2f3758d` continues the [chemistry and property
refresh](gtmc-chemistry.md) into the first outer sweep of step 32003.
The paired run uses 128 ranks and a controlled 13-sweep input. The
production input requests two sweeps. Neither count is a stopping rule
in these kernels. This is a stage comparison with a private mesh adapter.
The application still rejects an unavailable full COAST step before trial.
The existing strict driver, defaults and checkpoint format are unchanged.

## Entry and field ownership

The [coupling entry](../../versions/v0.4/src/solver_coupling_detail.hpp)
operates on trial fields with two halo layers. Callers supply the mesh,
partition exchange, old state, inlet supply, velocity, pressure gradients,
viscosities, controls and reference scales. Every transport callback
assembles and solves using the current trial state. It applies the
component boundary treatment before the next callback. Pressure and
flux correction use the new predictor. Each comparison snapshot stays
outside the solver, including all reference matrices and solutions.

1. The [density history](../../versions/v0.4/src/physics_pdf_state_detail.hpp)
   initially centers the harmonic ensemble density. The pressure derivative
   uses this ensemble state. At sweep entry, recenter with field zero and
   the old density. Form velocity midpoints before limiting the velocity.
2. [Momentum](../../versions/v0.4/src/solver_momentum_detail.hpp)
   uses molecular and turbulent viscosity, pressure gradient, transposed
   stress, external patches and immersed walls, then the centered time
   term. The [velocity boundary operator](../../versions/v0.4/src/solver_velocity_detail.hpp)
   updates all three Cartesian outlet components after W. Exchange the
   predictor before the last pre-projection Mach limit.
3. The fourth transport solve advances [mixture fraction](../../versions/v0.4/src/solver_scalar_detail.hpp).
   The reference disables the bulk enthalpy solve in this PDF branch.
   Carry auxiliary, physical, ensemble and bulk enthalpies through the
   sweep. Preserve the incoming pressure rate until the final outer exit.
4. [Pressure assembly](../../versions/v0.4/src/solver_correction_detail.hpp)
   starts with predicted mass fluxes and face sensitivities. Accumulate
   compression, subtract the density rate and apply external and immersed
   boundaries in order. On the negative x link the paired executable divides
   the convective contribution by volume before adding dissipation.
   Its pressure outlet retains mass flux but clears the sensitivity at a
   nonfluid neighbor. These choices are specific to the observed operator.
5. [Projection](../../versions/v0.4/src/solver_projection_detail.hpp)
   uses a volume-scaled matrix, a local incomplete factorization and CG.
   Keep the original RHS scale for diagnostics. Exchange the solution
   and apply the increment boundary values. Correct mass fluxes, pressure,
   velocity, density and its rate. Limit the corrected velocity again at
   the next entry without recomputing the corrected mass fluxes.

## Checks

| Equation | Reference slot | Solver | Iterations / cap | Reference scale | Final normalized residual | Tolerance |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| U | 1 | BiCGStab | 2 / 50 | 10976111 | 1.734448e-5 | 1e-4 |
| V | 2 | BiCGStab | 2 / 50 | 10976111 | 1.695075e-5 | 1e-4 |
| W | 3 | BiCGStab | 2 / 50 | 10976111 | 2.194261e-5 | 1e-4 |
| Mixture fraction | 5 | BiCGStab | 3 / 20 | 211.493698 | 8.259865e-5 | 1e-3 |
| Pressure increment | 4 | CG | 13 / 500 | 33352.304688 | 5.814926e-5 | 1e-4 |

- All seven coefficients, the RHS and each solution agreed bit for bit on
  7,508,475 owned cells, including 5,453,233 fluid cells. The check includes
  boundary-eliminated rows and the volume scaling at pressure solver entry.
  At walls, the reference provides combined source and boundary effects.
- All 89 solver reductions agreed in single precision with contraction
  disabled and the same rank layout. The four BiCGStab validity checks
  and five reference outer residual reductions are separate work.
- The pressure-entry check covered both halo layers of U, V, W and mixture
  fraction. Corrected face totals count both copies of partition interfaces.
  Owned fields and face fluxes were checked again at the next sweep entry.
  These samples do not cover an independent second sweep or a full step.
- A separate double precision evaluation of the original rows, using the
  final owner values at rank interfaces, gave normalized maxima of
  1.59156e-4, 1.60903e-4 and 1.20968e-4 for velocity. The two programs
  agreed, but 3, 9 and 1 rows respectively exceeded 1e-4. All 13 rows
  touch a methane inlet across a partition, spanning nine distinct cells.
  The entering halo and the owner's initial velocity differ there.
  BiCGStab exchanges increments after forming the initial residual.
  Accounting for this initial interface term in diagnostics alone left
  each peak below 2.17e-5. The accepted fields and stopping rule are
  unchanged. Mixture and pressure peaks were 7.82372e-4 and 5.80811e-5.
- [Focused tests](../../versions/v0.4/tests/unit/models_esf_test.cpp)
  cover sequencing, boundary projection, unequal volume, source signs,
  predictor limiting, a pressure solve and pressure-rate timing.
- Explicit strict mode passed all 44 species and element checks over three
  continuous steps and one resumed step. The maximum relative defects
  were 1.4622e-15 for mass, 4.7989e-10 for energy and 3.1725e-13 for
  species or elements. Native recovery matched 1,022,312,648 values with
  zero field, face flux and cache differences. An independent comparison
  of 258 files from two checkpoints matched the preceding revision byte
  for byte. Legacy import still reconstructs the auxiliary field. The
  cumulative diagnostics cover different epochs, both replayed separately.

The comparison still shares upstream geometry, history, property halos,
pressure gradients and boundary inputs, and uses an external DVODE backend.
The scalar diffusivity, Cartesian outlet and Mach limits were checked only
for this input. Other meshes, cold starts and other active equations need
their own evidence. Timings include instrumentation and cannot support a
speed ratio. Next trace the remaining sweeps, stopping decisions, final
pressure work, history commit and native recovery before changing defaults.
