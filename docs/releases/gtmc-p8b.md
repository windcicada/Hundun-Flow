# GTMC P8b development snapshot

P8b is an opt-in extension of the [P8 four-field replay](gtmc-p8.md).
It selects the first-layer transport temperature, common PDF face
limiter and a symmetry flux condition together. The default scheme
is unchanged. PDF startup also checks that the weighted temperature
is finite and positive.

## Configuration

Set the [P6 development switches](gtmc-p6.md) and both settings below
on every process before **import**, method recovery and native continuation.

```sh
export HF_P8_PDF_START_STEP=32000
export HF_P8_MATCH=1
mpiexec -np 128 --bind-to core v04_pdf_import CASE TRANSFER SEED --rebuild-patch-flux
mpiexec -np 128 --bind-to core hundun run CASE --restart SEED --restart-method-recovery \
    --output FULL --steps 3 --monitor-interval 1 --diagnostics-interval 1 \
    --restart-interval 2 --output-interval 32003
```

Use fresh seed and output directories. Follow the [P8 checkpoint
procedure](gtmc-p8.md) to keep step 32002 and omit method recovery on
native continuation. The new setting requires a valid startup step,
implicit common transport and the existing strict P8 carrier profile.
An unset setting keeps the previous treatment. Values other than the
single character `1` are invalid. The plan and method history distinguish
the two profiles. Re-import the physical transfer to change profiles.

## Changes

On the imported layer use the sum of field temperatures divided by
their respective densities, normalized by the sum of specific volumes.
Evaluate transport properties and the mixture heat capacity at this
temperature and the conserved composition. Store this temperature in the initial
material state and temperature field. Keep transported enthalpy,
the harmonic carrier density and its derivatives intact. Apply the same
rule to that layer when it is the previous state of the first native
checkpoint. Other layers continue to use the existing closure.

For the common implicit PDF flux, limit the transported enthalpy
alongside the species. Use the gradient-ratio denominator regularization
without imposing an extra unit-scale flatness cutoff on trace species.
A truly constant species still imposes upwinding. Complementary-species
closure and the existing bound-triggered reassembly stay active.

In a frozen single-row reconstruction at the former peak, an absolute
hydrogen mass-fraction difference of 4.51e-15 across a face had
triggered full upwinding for all transported variables. The reference
gradient ratio was 4.20. Changing the limiter on that face alone shifted
the computed enthalpy by 78.52 kJ/kg, with neighbour values held fixed.
This local control is distinct from a transient temperature prediction.

On physical symmetry planes, set the imported face-normal mass flux
to zero. Retain the adjacent cell velocities. Check this condition on
the current and available previous face histories at restart. The
former import could pass a global balance while keeping nonzero local
fluxes on symmetry planes. Its four-field replay was rejected as a
development candidate. Imports produced without the new option retain
the old boundary reconstruction.

### First-layer controls

- The two temperature definitions differed by 27.845 K in volume-weighted
  RMS. The independent material control changed the gas constant and
  molecular weights while holding the temperature definition and
  inversion method fixed. The resulting RMS change was 0.01825 K for
  the weighted temperature and 0.01359 J/(kg K) for the heat capacity
  at the average composition. The candidate retains the material data
  used by its chemistry backend.
- The 37 physical inputs in the converted transfer survived readback
  bit for bit. Relative inventory shifts against the original material
  reconstruction remained -1.704e-5 in mass and +8.183e-6 in energy.
  No missing random sequence or inlet history was recovered.

## Independent first-sweep checks

The following numbers are from private FP64 replays of the first
transport pass and first pressure correction at step 32001. The input
was the same converted four-field IEM case as in P8. No case files,
external source code, or restart data are included in the public tree.

### Enthalpy

Keep the stochastic source, pressure work and updated neighbour values
fixed. Reconstructing the second-sweep enthalpy increments with common
face conductances gave a volume-weighted relative L2 difference of
3.83e-14 across four fields on 5,155,156 one-layer interior cells per
field. Rebuilding the reference limiter and physical conductances on
4,885,299 two-layer cells per field gave **1.372%**, down from 6.19%
in P8. The absolute difference at the old peak fell from 80.799 to
2.500 kJ/kg. These are conditional row updates.

The largest remaining absolute difference was **67.450 kJ/kg** at a
different cell. Its first rejected composition had negative CO2 and
H2O mass fractions. The active bound mask accounted for a 67.066 kJ/kg
change when removed in a frozen row calculation. The solver kept the
original positivity and conservation checks. Removing the mask in this
control does not establish that the unconstrained candidate is valid.

### Pressure

The pilot passed the previous balance and restart checks, yet the
absolute fluxes on 119,896 symmetry faces summed to 0.130149 kg/s.
Their signed sum was -0.005375 kg/s. All of these faces had zero flux
in the corrected import and first writeback. The L2 discrepancy in
the independently reconstructed matched pressure increment fell from
24.63% to 3.57e-15.

A separate MPI solver reconstructed the graph for 5,453,233 rows and
341,149 cross-partition faces. Each zero-start, right-Jacobi BiCGStab
solve checked its original, unscaled maximum residual against the
production limit of 3.359e-10. The first row below reuses the production
matrix. The second rebuilds all rows in Fortran with the same
discretization. The last two change the interior equations to the
reference formulation and differ in the treatment of 567,934 rows
without a complete two-layer stencil.

| System | Iterations | Max residual | Pressure increment | Corrected total flux |
|---|---:|---:|---:|---:|
| Production matrix | 51 | 1.091e-10 | 2.05e-15 | 3.01e-17 |
| Matched rebuild | 48 | 1.328e-10 | 3.57e-15 | 5.76e-17 |
| Reference interior with production boundary rows | 64 | 2.747e-10 | 28.020% | 1.780% |
| Reference interior with controlled boundary rebuild | 65 | 2.692e-10 | 30.524% | 1.119% |

The last two columns use relative L2 differences against the production
solution, weighted by volume for pressure and by area on 15,823,892
eligible internal faces for flux. Directly subtracting the last two
solutions gave 12.91% of the production pressure-increment norm. With
the controlled boundary rebuild the **correction alone** differed by
85.46% of the production correction norm. The small total-flux
difference includes the much larger predictor.

The reconstruction uses common prescribed mass fluxes, frozen outlet
properties, common ghost data and a defined fallback for blocked
donors. The interface faces in the reference checks use the reference
projection on both sides. The boundary writeback check separately
uses the production pressure increment. These controls cannot establish
full external-solver parity, physical accuracy or an end-to-end speed
ratio.

## Acceptance

The continuous 32001–32003 window and two one-step restarts passed
all 55 original balance checks. Loading 32001 from the instrumented
run reproduced 32002 in the ordinary solver. Loading 32002 from the
continuous run reproduced 32003. Each comparison covered 1,022,312,648
values with exact metadata and zero maximum differences in fields,
transport caches and mass fluxes. The comparison limits remain 1e-11.
The instrumented and ordinary first-step balance records were
byte-identical.

Eight incompatible restart controls, including the rejected pilot
seed and its native checkpoint, stopped before a time-step attempt.
The focused 6-test, broader 29-test and separate 13-test CTest
selections passed. They overlap and cover only part of the suite.

The three maximum-rank advance times were 162.78, 161.22 and 165.66 s
on 128 ranks. The mean was 163.22 s/step versus 163.77 for P8. Outer
iterations changed from 44 to 43 and frozen PDF calls from 554 to 572.
This short run changed both the method and the workload. It does not
establish a performance gain. The stable release is unchanged.
