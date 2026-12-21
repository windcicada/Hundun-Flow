# GTMC structured COAST baseline

This record fixes the matched algorithm **before** removing the internal
speed limiter. See the [block driver](../development/coast-run.md) and
[first coupling sweep](../development/gtmc-coupling.md).

The MPI application advanced the seven-species JL4 case from 32000 to
32003 using its own assembly, GNU random stream, four stochastic fields,
IEM and the matched DVODE routine. The two-sweep input and the controlled
13-sweep input share the initial state. In each case all 140 comparison
rows at each step had zero bit differences and no invalid samples. Coverage
includes owned fields, face fluxes with their low faces, random state,
control data and fluid inventories. This does not cover every halo byte in
the reference. The CLI read the C++ checkpoint at 32002. All 128 resulting
partitions at 32003 matched uninterrupted C++ output byte for byte.

| Input | PDF iterations | Flow iterations | Fortran s/step | C++ s/step | Ratio of sums |
| --- | --- | --- | --- | --- | --- |
| Two sweeps | 217, 160, 160 | 44, 42, 42 | 22.374 | 6.989 | 3.20 |
| Thirteen sweeps | 217, 160, 160 | 229, 218, 218 | 26.600 | 9.834 | 2.70 |

Each step solves 80 PDF systems and five flow systems per sweep.
All 225 flow solve iteration counts and reported exit diagnostics matched
in single precision. The integrated continuity residual at 32003 was
−0.00628136 kg/s with two sweeps and −0.00000846351 kg/s with thirteen
in both implementations. Equality does not imply zero residual.

The timer covers step-entry preparation through the final barrier on the
same 128 CPU bindings, with no checkpoint writes in the timed runs.
Maximum elapsed time across ranks is used for each step. The reference
executable retains its internal diagnostics. The C++ implementation uses
the effective immersed gradient directly, avoiding overwritten gradients
and exchanges. Chemistry evaluation, compiler settings and diagnostic
work differ. These short-window ratios describe the measured builds only.
No language-level or long-window speedup is implied.
