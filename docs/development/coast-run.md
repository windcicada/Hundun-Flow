# Running the structured COAST case

The verified profile uses a Cartesian brick per MPI rank, decomposition
in x and z, JL4 (seven gas species), four stochastic fields, the auxiliary
field and IEM. External air inlets use static face tables. The immersed
methane inlet is normal to positive y. Do not use this profile for other
mechanisms, wall models or boundary layouts without validating them.

Build the normal `hundun` target with the CMake file paths
`HUNDUN_DVODE_LIBRARY` (double precision DVODE with its dense solver and
32-bit integers) and `HUNDUN_GFORTRAN_LIBRARY` (GNU runtime ABI 5, eight
32-bit seed words). The matched CPU math uses x86 glibc vector powers.
The application does not link the reference flow solver. MPI rank order,
floating point contraction and the chemistry backend matter for replay.

## Internal speed and physical boundaries

The current driver preserves transported fluid velocities, including after
projection. The immersed solid mask and the external inlet and outlet
laws still apply. An imported `ma_max` value is inactive metadata. The
local Mach threshold of 0.60 selects a TVD scheme. It does not modify
velocities. Density correction uses a relaxation factor of 0.5.
Temperature recovery, species closure and the CFL check remain active.
The matched reference at `5788997`
retains the original internal clipping for reproducibility.

## Imported partition input

For an original Fortran working directory, follow the [physical input and direct restart path](../coast.md).

Use a separate case directory. Its `coast.in` contains one whitespace
separated record in this order.

```text
coast-jl4-iem blocks_x blocks_z step time_s sweeps fuel_kg_s fuel_K reference_Pa
```

For CPU calculations the default reaction interval is 800 K ≤ T < 3200 K.
Optionally append one or both records to `coast.in`. Each endpoint is in kelvin.

```text
chemistry.temperature_min_k 500
chemistry.temperature_max_k 3000
```

The input adapter supplies the following files.

* `grid.RRR.bin` holds the metric and vertex arrays, masks, boundary
  planes, model constants and solver controls. Ranks increase in x first.
  `inlet.R` lists zero-based, owned methane cell offsets, one per line.
  An empty rank has an empty file. RRR pads to three digits. R has no padding.
* `stateSTEP.RRR.bin` contains the accepted state, including the incoming
  face fluxes, density and pressure derivatives, PDF and thermal histories,
  time increment and the root random stream. Each named block is a
  zero-padded 48-byte key, eight native int32 values (element width, array
  rank and three inclusive bound pairs), then contiguous Fortran-order data.
  See [array roles and dimensions](../../src/io_coast_detail.hpp).
  The states use float32 storage and float64 rates. Geometry and state keys
  must be disjoint. The two halo layers participate in the next step.
* `rates.txt` has seven rows of transport weight, kinetic weight, split
  temperature, low and high NASA coefficients, followed by kinetic
  triplets A, b and activation temperature. `tables` supplies the gas
  constant, then split temperature, molecular weight and the high and low
  thermal coefficient sets, each with its extra coefficient. Species order
  is CH4, O2, CO2, CO, H2O, H2 and N2. Do not interchange the weight sets.

The public repository does not distribute the private mesh, initial
state or mechanism files. This profile consumes a converted initial
checkpoint. It cannot read arbitrary Fortran restart directories.

## IEM transport and partition exchange

The structured GTMC driver prints `PDF matrix=per_sweep rhs=8
factor=shared halo=batched` and the numbers of moment and thermal
channels. The auxiliary field completes both sweeps before the four
physical fields use its final values. Within one field and sweep the
seven species and enthalpy share the same implicit coefficients. Each
equation keeps its own right hand side, incoming halo, initial guess,
residual scale, stopping test and solution. The driver rebuilds the TVD
faces and resets the block DILU factor at every sweep. The 80 solves
therefore use ten matrix assemblies. The actual iteration count depends
on the input state.

The [block exchange](../../src/mpi_block_detail.hpp)
packs ready channels at the same halo depth. It preserves face and edge
order. The three TVD face arrays travel together. After chemistry the
driver exchanges the field components, then the moments and thermal
arrays at their respective update points. BiCGStab still exchanges each
equation's vectors independently. Optional `fsc2` and `heat_fg` arrays
must have sufficient storage and be present on the same set of ranks
as the other channels if enabled.

## Advance and resume

```sh
mpiexec -n "$ranks" hundun run "$case" --steps 3 --output "$run" --trace-stages
mpiexec -n "$ranks" hundun run "$case" --steps 1 --output "$resume" \
    --restart "$run/coast.32002" --solver-mode coast
```

Use fresh output directories. The example starts at step 32000.
A manifest named `coast.STEP` commits a native state after every
partition has closed its file. The directory itself selects the latest
`coast.restart`. Use the same case, grid, physical controls, binary and
partitioning. No automatic mesh or model migration is supported.
`--restart-interval 0` suppresses all checkpoints for timing. Block
output comprises state files and the run log. JSON-driver visualization,
transfer, stop-time and prescribed startup options do not apply.

The step starts in [app_coast.cpp](../../src/app_coast.cpp).
The [TVD face scheme](../../src/discrete_tvd_detail.hpp)
and [BiCGStab with DILU](../../src/linsys_bicgstab_detail.hpp)
handle transport. Pressure uses a volume-scaled CG iteration. Global
residuals and iteration caps belong to each equation. The outer count
comes from the case. The trace reports the actual sweeps in order U, V,
W, mixture fraction and pressure correction. The pressure exit diagnostic
is normalized and differs from the initial residual. The per-step timer
includes the input boundary refresh through the end barrier. The maximum
of each segment may belong to a different rank. Never add those maxima
to reconstruct the total.
