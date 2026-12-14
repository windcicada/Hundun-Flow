# GTMC P8 development snapshot

P8 adds an opt-in PDF import for the historical four-field, compressible
GTMC case. The change concerns the first accepted layer and the internal
mass fluxes reconstructed from it. Ordinary imports and native restarts
with the option unset keep their existing treatment. See [P7](gtmc-p7.md)
for the pressure audit and [P6](gtmc-p6.md) for the development switches.

## Reproducing the startup

Use the same four-field IEM case, species order, pressure reference,
partition and timestep controls on import and continuation. Build the
development PDF bridge and solver with the same toolchain. Use a fresh
writable transfer directory, as the bridge writes its audit there.

For the historical case, set the [P6 switches](gtmc-p6.md) and export
`HF_P8_PDF_START_STEP=32000` on **all** ranks. With the corresponding
executables on the search path, a representative run is

```sh
export HF_P8_PDF_START_STEP=32000
mpiexec -np 128 --bind-to core v04_pdf_import CASE TRANSFER SEED --rebuild-patch-flux
mpiexec -np 128 --bind-to core hundun run CASE --restart SEED --restart-method-recovery \
    --output FULL --steps 3 --monitor-interval 1 --diagnostics-interval 1 \
    --restart-interval 2 --output-interval 32003
```

Keep the checkpoint written at step 32002 in a separate restart directory
before the final checkpoint supersedes it. For a one-step continuation use
the same settings, the saved native directory and a new output directory.
Omit `--restart-method-recovery` for exact continuation.

The start step is a canonical positive decimal integer with no leading
zeros. Unset it to disable this profile. The plan binds the absolute
start step and the ESF history signature identifies the new mode. The
profile requires strict CN/BE stochastic transport with a restart carrier,
coupled pressure, no spray and no TCR. Fresh initialization is excluded.
An imported current layer must be V1 at the indicated step. An exact
checkpoint must come from a later step of the same plan. Keep the original
start step even when loading that later checkpoint. Previous releases'
seeds cannot be relabeled as P8 imports.

## Material and history

- Recover a density for each field by inverting its own composition and
  enthalpy at the cell pressure. The initial carrier density is the
  reciprocal of the mean specific volume. Its pressure and enthalpy
  derivatives follow from the same average. The supplied reference density
  is used only for the inventory audit.
- Reconstruct the initial auxiliary tuple from the four physical fields.
  Validate the stored auxiliary mean and carrier against those fields.
  At an internal fluid face, first interpolate density and normal velocity
  separately to the face, then multiply by area. Prescribed inlets keep
  their independent patch checks.
- On V1 recovery, initialize missing old cell values from the current
  layer, rebuild derived transport state and use backward Euler. This
  procedure cannot recover past stochastic increments or source histories.
- Use the harmonic treatment only on that initial layer. This includes
  the previous layer of the **first** native checkpoint. At subsequent
  times the pressure-coupled auxiliary EOS again governs the carrier.
  The original EOS consistency bound remains in force. An EOS discrepancy
  cannot trigger a fallback to a different recovery method.

The P8 profile does not replace native thermochemical data, change
the pressure discretization, alter the scalar limiter or reduce
the convergence requirements.

## Validation window

On the retained GTMC input, 128 MPI ranks handled 5,453,233 fluid cells.
The 37 physical components of the transfer and eight reconstructed
auxiliary components matched on readback. Compared to the external
startup density, the volume-weighted relative L2 error decreased from
9.8893e-4 to 1.6529e-5. The mass offset went from -0.03648% to -0.00170%
and the normalized total energy offset from +0.02913% to +0.00082%.
These transfer offsets are separate from the step balance tests.
An independent same-input calculation of 16,179,659 internal face
fluxes, including 341,149 at rank interfaces, differed by at most
4.07e-20 kg/s.

An independent enthalpy inversion used the same field states. With
the external gas constant and molecular weights, the density differed
from the native carrier by 1.653e-5 in volume-weighted relative L2.
Substituting the native gas constant reduced that difference to
9.038e-6. Matching all seven molecular weights as well reduced it to
9.044e-9. The NASA polynomial coefficients were identical. These
substitutions were confined to the independent check.

The three continuous steps and two separately restarted steps passed
all 55 balance checks under the existing thresholds. The first replay
loaded step 32001 from the instrumented run with the same first-step
balance record and recovered step 32002 in the ordinary solver. The other
loaded step 32002 from the continuous run and recovered step 32003.
Each comparison covered 1,022,312,648 values. The maximum differences
in fields, transport caches and fluxes were zero. Omitting or changing
the configured start step on restart, or using a pre-profile import
with the new setting, was rejected before the first attempt.

The focused six-test run, the broader 29-test run and a separate
13-test run with the profile disabled passed. These selections
overlap and cover only part of the repository test suite.

The three accepted steps took 155.49, 172.08 and 163.75 seconds of
maximum-rank advance time. The mean of 163.77 seconds is 2.25% higher
than P7 on this short window. The initial state changed. Outer sweeps
increased from 43 to 44 and pressure iterations from 680 to 693.
These timings reflect different workloads. The earlier external clocks
remain unsuitable for an end-to-end ratio.

## Independent first-sweep controls

These diagnostic runs use four fields, FP64 and a separate executable.
The public repository contains no private solver source, checkpoints or
simulation inputs.

- The pressure check reconstructed 4,885,299 complete interior rows and
  15,823,892 eligible internal faces from shared primitive inputs.
  The two formulations use different projection factors, dissipation,
  smoothing and density responses. Using the same pressure increment,
  the area-weighted relative L2 difference in corrected total mass flux
  was 2.98% relative to Hundun. With the same discretization it was below
  1.1e-17. These values compare assembly and update, without a second
  global pressure solve.
- For the enthalpy check, both formulations used the same pressure work,
  frozen stochastic forcing and updated neighbour values. On 5,155,156
  one-layer interior rows with common face conductances, the four fields'
  second-sweep enthalpy increments agreed to a relative L2 difference
  below 8.5e-14. Rebuilding the limiter and physical conductances on
  4,885,299 two-layer interior rows gave 6.19%. The largest local
  difference was about 80.8 kJ/kg. These are single-row updates with
  frozen neighbours.
- The two temperature definitions at startup still differed by 27.84 K
  volume-weighted RMS on the shared field thermodynamics. The native
  material temperature comes from the mean state. The independent
  control takes the specific-volume-weighted mean of field temperatures.
  Boundary and immersed-interface stencils, historical random sequences,
  independent global solves and physical validation remain separate work.
